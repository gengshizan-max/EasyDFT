"""Top-level workflow dispatcher.

SMILES → 3D (RDKit) → [optional xTB pre-opt] → render templates → write job folder.
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from easydft.atom_mapper import MappedReaction, ensure_atom_mapped
from easydft.input_generator import write_job_folder
from easydft.os_utils import normalize_os_target
from easydft.rdkit_module import Molecule3D, smiles_to_3d
from easydft.reaction_module import linear_interpolate, parse_reaction
from easydft.solvent import get_solvent
from easydft.task_router import get_task
from easydft.ts_module import TSGuess, locate_ts_guess
from easydft.validation import validate_charge_mult
from easydft.xtb_module import XTB_INSTALL_HINT, optimize_geometry, xtb_available


PreoptMethod = Literal["auto", "xtb", "rdkit", "none"]


@dataclass
class JobResult:
    out_dir: Path
    task_id: str
    software: str
    os_target: str
    files: dict[str, Path]
    preopt_method: str
    xtb_energy: float | None = None
    # TS-specific extras
    ts_guess: TSGuess | None = None
    mapped_reaction: MappedReaction | None = None


def prepare_scan_params(molecule: Molecule3D, raw_params: dict[str, Any]) -> dict[str, Any]:
    """Validate scan inputs and compute per-software atom indices + bond range."""
    i = raw_params.get("scan_atom_i")
    j = raw_params.get("scan_atom_j")
    if i is None or j is None:
        raise ValueError(
            "scan task requires --scan-bond 'i j step nsteps' "
            "(1-indexed atom numbers, step in Å, integer nsteps)."
        )
    i, j = int(i), int(j)
    n = molecule.n_atoms
    if not (1 <= i <= n) or not (1 <= j <= n):
        raise ValueError(
            f"scan atoms {i}/{j} out of range — molecule has {n} atoms (use 1..{n})."
        )
    if i == j:
        raise ValueError("scan atoms must be different.")

    step = float(raw_params.get("scan_step", 0.1))
    nsteps = int(raw_params.get("scan_nsteps", 20))
    if nsteps < 1:
        raise ValueError("scan nsteps must be >= 1.")

    pi = molecule.coords[i - 1]
    pj = molecule.coords[j - 1]
    current = math.sqrt(sum((a - b) ** 2 for a, b in zip(pi, pj)))

    return {
        "scan_atom_i_1": i,
        "scan_atom_j_1": j,
        "scan_atom_i_0": i - 1,
        "scan_atom_j_0": j - 1,
        "scan_step": step,
        "scan_nsteps": nsteps,
        "scan_start": current,
        "scan_end": current + step * nsteps,
    }


def _do_xtb_preopt(
    molecule: Molecule3D,
    out_dir: Path,
    *,
    charge: int,
    mult: int,
    solvent_name: str | None,
) -> tuple[Molecule3D, float | None]:
    solvent_entry = get_solvent(solvent_name)
    solvent_xtb = solvent_entry.xtb if solvent_entry else None

    xtb_work = out_dir / "xtb_preopt"
    result = optimize_geometry(
        molecule=molecule,
        work_dir=xtb_work,
        gfn=2,
        charge=charge,
        mult=mult,
        solvent_xtb=solvent_xtb,
    )
    if not result.converged:
        print(
            "  [warn] xtb finished but did not report convergence. "
            "Using last geometry anyway. See "
            f"{result.log_path}",
            file=sys.stderr,
        )
    return result.optimized, result.final_energy_hartree


def run_job(
    task_id: str,
    smiles: str | None,
    out_dir: Path | str,
    software: str = "gaussian",
    os_target: str | None = None,
    params: dict[str, Any] | None = None,
    preopt: PreoptMethod = "auto",
    reaction_smiles: str | None = None,
    n_frames: int = 11,
    auto_map: bool = True,
    molecule: Molecule3D | None = None,
) -> JobResult:
    """Run the full pipeline for one task.

    Input source priority (most tasks except 'ts'):
      1. `molecule` (pre-built Molecule3D, e.g., loaded from a .log/.xyz file)
      2. `smiles` (string SMILES → RDKit 3D)
    Exactly one must be provided.

    For task='ts', pass `reaction_smiles` (atom-mapped or auto-mapped via
    RXNMapper). Both `smiles` and `molecule` are ignored for TS.
    """
    task = get_task(task_id)
    os_target = normalize_os_target(os_target)
    params = dict(params or {})

    merged_params = {**task.default_params, **params}
    charge = merged_params["charge"]
    mult = merged_params["mult"]
    solvent_name = params.get("solvent")

    get_solvent(solvent_name)

    out_path = Path(out_dir)

    ts_guess: TSGuess | None = None
    mapped_reaction: MappedReaction | None = None

    if task_id == "ts":
        if not reaction_smiles:
            raise ValueError(
                "task='ts' requires a reaction SMILES (--reaction). "
                "Example: '[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]'"
            )
        print(f"  [ts] parsing reaction: {reaction_smiles}")
        mapped_reaction = ensure_atom_mapped(reaction_smiles, auto=auto_map)
        if mapped_reaction.was_auto_mapped:
            print(f"  [ts] auto-mapped via RXNMapper "
                  f"(confidence={mapped_reaction.confidence}): "
                  f"{mapped_reaction.rxn_smiles}")

        rs = parse_reaction(mapped_reaction.rxn_smiles)
        print(f"  [ts] reactant + product built; {rs.n_atoms} atoms each. "
              f"Interpolating over {n_frames} frames...")
        frames = linear_interpolate(rs.reactant, rs.product, n_frames=n_frames)

        ts_work_dir = out_path / "ts_path"
        ts_guess = locate_ts_guess(
            frames, ts_work_dir,
            charge=charge, mult=mult,
            solvent_xtb=(get_solvent(solvent_name).xtb if solvent_name else None),
        )
        molecule = ts_guess.structure
        preopt = "none"
        validate_charge_mult(molecule, charge=int(charge), mult=int(mult))
        preopt_method_label = f"TS guess via {ts_guess.method} (frame {ts_guess.frame_index}/{ts_guess.n_frames - 1})"
        xtb_energy = (
            ts_guess.energies_hartree[ts_guess.frame_index]
            if ts_guess.energies_hartree[0] is not None else None
        )
        files = write_job_folder(
            out_dir=out_path,
            task=task,
            software=software,
            os_target=os_target,
            molecule=molecule,
            params=params,
            preopt_method=preopt_method_label,
        )
        return JobResult(
            out_dir=out_path,
            task_id=task_id,
            software=software,
            os_target=os_target,
            files=files,
            preopt_method=preopt_method_label,
            xtb_energy=xtb_energy,
            ts_guess=ts_guess,
            mapped_reaction=mapped_reaction,
        )

    structure_was_preloaded = molecule is not None
    if molecule is None:
        if smiles is None:
            raise ValueError(
                f"task='{task_id}' requires an input structure: pass --smiles, "
                "--xyz, --from-output, or --mol-file."
            )
        molecule = smiles_to_3d(smiles)
    elif preopt in ("auto", "xtb"):
        if preopt == "xtb":
            print(
                "  [info] --preopt xtb overrides preloaded structure: re-running xTB. "
                "Pass --preopt none to keep the input geometry exactly as-is.",
                file=sys.stderr,
            )
        else:
            print(
                "  [info] Using preloaded geometry as-is "
                "(structure_io input → preopt forced to 'none').",
                file=sys.stderr,
            )
            preopt = "none"

    # Sanity check: catches "radical with mult=1" type errors before users
    # waste hours on a Gaussian run that converges to the wrong state.
    validate_charge_mult(molecule, charge=int(charge), mult=int(mult))

    preopt_method_label = "rdkit (MMFF/UFF force field)"
    xtb_energy: float | None = None

    if preopt == "none":
        preopt_method_label = "none (raw RDKit embed, no force-field optimization)"
    elif preopt == "rdkit":
        pass  # already done inside smiles_to_3d
    elif preopt in ("auto", "xtb"):
        if xtb_available():
            print("  [info] running xTB pre-optimization (GFN2)...")
            molecule, xtb_energy = _do_xtb_preopt(
                molecule,
                Path(out_dir),
                charge=charge,
                mult=mult,
                solvent_name=solvent_name,
            )
            suffix = f" + ALPB({solvent_name})" if solvent_name and solvent_name != "gas" else ""
            preopt_method_label = f"xtb GFN2{suffix}"
            print(f"  [info] xTB pre-opt done. Final energy: {xtb_energy} Eh")
        elif preopt == "xtb":
            raise RuntimeError(XTB_INSTALL_HINT)
        else:
            print(
                "  [info] xtb not found on PATH; falling back to RDKit force-field "
                "structure. Install xtb to get higher-quality initial geometry.",
                file=sys.stderr,
            )

    if task_id == "scan":
        scan_resolved = prepare_scan_params(molecule, params)
        params.update(scan_resolved)

    out_path = Path(out_dir)
    files = write_job_folder(
        out_dir=out_path,
        task=task,
        software=software,
        os_target=os_target,
        molecule=molecule,
        params=params,
        preopt_method=preopt_method_label,
    )

    return JobResult(
        out_dir=out_path,
        task_id=task_id,
        software=software,
        os_target=os_target,
        files=files,
        preopt_method=preopt_method_label,
        xtb_energy=xtb_energy,
    )
