"""xTB command-line wrapper.

xTB is a Fortran/C++ binary, not a Python package. We assume the user has
the `xtb` executable on PATH. Use `xtb_available()` to check before calling.

Install on Windows:
    1. Download xtb-X.X.X-windows-x86_64.zip from
       https://github.com/grimme-lab/xtb/releases
    2. Extract to e.g. C:\\xtb
    3. Add C:\\xtb\\bin to PATH (System Properties → Environment Variables)
    4. Restart shell, run `xtb --version` to verify
"""

from __future__ import annotations

import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from easydft.os_utils import write_text
from easydft.rdkit_module import Molecule3D


XTB_INSTALL_HINT = (
    "xtb command not found on PATH.\n"
    "Install: https://github.com/grimme-lab/xtb/releases  "
    "(Windows users: download xtb-*-windows-x86_64.zip, extract, "
    "add the bin/ folder to PATH, restart shell.)"
)


def xtb_available() -> bool:
    return shutil.which("xtb") is not None


def get_xtb_version() -> Optional[str]:
    if not xtb_available():
        return None
    try:
        result = subprocess.run(
            ["xtb", "--version"],
            capture_output=True,
            text=True,
            timeout=15,
        )
    except (subprocess.TimeoutExpired, OSError):
        return None
    text = (result.stdout or "") + (result.stderr or "")
    m = re.search(r"version\s+(\S+)", text, re.IGNORECASE)
    if m:
        return m.group(1)
    for line in text.splitlines():
        if "xtb" in line.lower() and any(ch.isdigit() for ch in line):
            return line.strip()
    return None


def _read_xyz_file(path: Path) -> tuple[list[str], list[tuple[float, float, float]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        raise RuntimeError(f"xyz file {path} is too short to parse.")
    n = int(lines[0].strip())
    elements: list[str] = []
    coords: list[tuple[float, float, float]] = []
    for line in lines[2 : 2 + n]:
        parts = line.split()
        if len(parts) < 4:
            continue
        elements.append(parts[0])
        coords.append((float(parts[1]), float(parts[2]), float(parts[3])))
    if len(elements) != n:
        raise RuntimeError(
            f"xyz file {path}: header says {n} atoms, found {len(elements)}."
        )
    return elements, coords


@dataclass
class XtbOptResult:
    optimized: Molecule3D
    final_energy_hartree: Optional[float]
    converged: bool
    log_path: Path


def _parse_total_energy(log_text: str) -> Optional[float]:
    m = re.search(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh", log_text)
    if m:
        return float(m.group(1))
    return None


def optimize_geometry(
    molecule: Molecule3D,
    work_dir: Path,
    *,
    gfn: int = 2,
    charge: int = 0,
    mult: int = 1,
    solvent_xtb: Optional[str] = None,
    timeout_sec: int = 600,
) -> XtbOptResult:
    """Run `xtb input.xyz --opt` inside work_dir, return the optimised structure.

    `solvent_xtb` should be an xtb-recognised solvent name (e.g. 'water', 'thf').
    Pass None for gas phase.
    """
    if not xtb_available():
        raise RuntimeError(XTB_INSTALL_HINT)

    work_dir.mkdir(parents=True, exist_ok=True)
    input_xyz = work_dir / "xtb_input.xyz"
    write_text(input_xyz, molecule.xyz_block(comment="EasyDFT xTB input"), os_target="linux")

    uhf = max(0, mult - 1)
    cmd = [
        "xtb",
        input_xyz.name,
        "--opt",
        "--gfn", str(gfn),
        "--chrg", str(charge),
        "--uhf", str(uhf),
    ]
    if solvent_xtb:
        cmd.extend(["--alpb", solvent_xtb])

    log_path = work_dir / "xtb.log"
    try:
        result = subprocess.run(
            cmd,
            cwd=work_dir,
            capture_output=True,
            text=True,
            timeout=timeout_sec,
        )
    except subprocess.TimeoutExpired as e:
        log_path.write_text(
            (e.stdout or "") + "\n--- STDERR ---\n" + (e.stderr or ""),
            encoding="utf-8",
        )
        raise RuntimeError(
            f"xtb timed out after {timeout_sec}s. Log saved to {log_path}."
        ) from None

    log_path.write_text(
        (result.stdout or "") + "\n--- STDERR ---\n" + (result.stderr or ""),
        encoding="utf-8",
    )

    if result.returncode != 0:
        raise RuntimeError(
            f"xtb returned non-zero exit code {result.returncode}.\n"
            f"See {log_path} for full output.\n"
            f"Last lines of stderr:\n{(result.stderr or '')[-500:]}"
        )

    opt_xyz = work_dir / "xtbopt.xyz"
    if not opt_xyz.exists():
        raise RuntimeError(
            f"xtb finished without error but xtbopt.xyz is missing in {work_dir}."
        )

    elements, coords = _read_xyz_file(opt_xyz)
    optimised = Molecule3D(
        elements=elements,
        coords=coords,
        smiles_input=molecule.smiles_input,
        n_atoms=len(elements),
    )
    energy = _parse_total_energy(result.stdout or "")
    converged = "GEOMETRY OPTIMIZATION CONVERGED" in (result.stdout or "")

    return XtbOptResult(
        optimized=optimised,
        final_energy_hartree=energy,
        converged=converged,
        log_path=log_path,
    )


def single_point_energy(
    molecule: Molecule3D,
    work_dir: Path,
    *,
    gfn: int = 2,
    charge: int = 0,
    mult: int = 1,
    solvent_xtb: Optional[str] = None,
    timeout_sec: int = 300,
) -> float:
    """Run a single-point xTB energy on `molecule`, return total energy in Hartree.

    Used by Stage 5 reaction-path scans where we evaluate ~10 frames quickly.
    """
    if not xtb_available():
        raise RuntimeError(XTB_INSTALL_HINT)

    work_dir.mkdir(parents=True, exist_ok=True)
    input_xyz = work_dir / "sp_input.xyz"
    write_text(input_xyz, molecule.xyz_block(comment="EasyDFT xTB SP"), os_target="linux")

    uhf = max(0, mult - 1)
    cmd = ["xtb", input_xyz.name, "--sp", "--gfn", str(gfn),
           "--chrg", str(charge), "--uhf", str(uhf)]
    if solvent_xtb:
        cmd.extend(["--alpb", solvent_xtb])

    try:
        result = subprocess.run(
            cmd, cwd=work_dir, capture_output=True, text=True, timeout=timeout_sec,
        )
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"xtb single-point timed out after {timeout_sec}s.") from None

    if result.returncode != 0:
        raise RuntimeError(
            f"xtb SP failed (exit {result.returncode}). stderr tail:\n"
            f"{(result.stderr or '')[-400:]}"
        )

    energy = _parse_total_energy(result.stdout or "")
    if energy is None:
        raise RuntimeError("xtb SP finished but TOTAL ENERGY line not found in output.")
    return energy
