"""Locate a crude TS guess along an interpolated reaction path.

Two modes:
  - **With xTB**: scan single-point energies along the path, pick the
    highest-energy frame. This is the standard "PES scan → max" approach.
  - **Without xTB**: fall back to the middle frame. This is crude — the
    middle of the linear interpolation is not generally where the TS lies —
    but it gives a starting structure the user can refine with Gaussian/ORCA's
    OptTS, which is the only thing that really matters for a saddle point.

Either way, the output of this module is a *guess*, never a converged TS.
The user must run a proper OptTS in their DFT code afterwards.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from easydft.rdkit_module import Molecule3D
from easydft.xtb_module import single_point_energy, xtb_available


@dataclass
class TSGuess:
    structure: Molecule3D
    frame_index: int            # which frame along the path (0-indexed)
    n_frames: int
    energies_hartree: list[Optional[float]]  # None entries if scan was skipped
    method: str                 # "xtb-scan" or "middle-frame-fallback"


def _scan_energies(
    frames: list[Molecule3D],
    work_dir: Path,
    *,
    charge: int,
    mult: int,
    solvent_xtb: Optional[str],
) -> list[float]:
    energies: list[float] = []
    for i, frame in enumerate(frames):
        frame_dir = work_dir / f"frame_{i:02d}"
        e = single_point_energy(
            frame, frame_dir,
            charge=charge, mult=mult, solvent_xtb=solvent_xtb,
        )
        print(f"  [path] frame {i}/{len(frames) - 1}: E = {e:.6f} Eh", file=sys.stderr)
        energies.append(e)
    return energies


def locate_ts_guess(
    frames: list[Molecule3D],
    work_dir: Path,
    *,
    charge: int = 0,
    mult: int = 1,
    solvent_xtb: Optional[str] = None,
) -> TSGuess:
    """Pick the crude TS guess from a list of interpolated frames.

    If xTB is available, scan all frames and pick the max-energy one. Otherwise
    return the middle frame with a warning.
    """
    if len(frames) < 3:
        raise ValueError("Need at least 3 frames (reactant + middle + product).")

    if xtb_available():
        print(
            f"  [ts] xTB available — scanning {len(frames)} frames "
            f"for path energies (~{len(frames) * 1}-{len(frames) * 5}s)...",
            file=sys.stderr,
        )
        energies = _scan_energies(
            frames, work_dir,
            charge=charge, mult=mult, solvent_xtb=solvent_xtb,
        )
        idx = max(range(len(energies)), key=lambda i: energies[i])

        if idx == 0 or idx == len(frames) - 1:
            print(
                "  [warn] Maximum energy is at the path endpoint — your reactant "
                "or product may already be higher in energy than any interior "
                "frame. The linear interpolation might not span an actual barrier. "
                "Using interior midpoint instead.",
                file=sys.stderr,
            )
            idx = len(frames) // 2

        return TSGuess(
            structure=frames[idx],
            frame_index=idx,
            n_frames=len(frames),
            energies_hartree=[float(e) for e in energies],
            method="xtb-scan",
        )

    print(
        "  [warn] xTB not on PATH; cannot scan path energies. Falling back to "
        "middle frame as crude TS guess. This is a *very* rough starting "
        "structure — your OptTS in Gaussian/ORCA will do the real work.",
        file=sys.stderr,
    )
    mid = len(frames) // 2
    return TSGuess(
        structure=frames[mid],
        frame_index=mid,
        n_frames=len(frames),
        energies_hartree=[None] * len(frames),
        method="middle-frame-fallback",
    )
