"""Load 3D structures from many file formats.

Closes the "chain" gap in EasyDFT — after a user runs Gaussian / ORCA on
one job, they can feed the optimized geometry straight back in to set up
the next calculation (NMR, TD-DFT, IRC, …) without manually copying
coordinates out of the output file.

Supported sources:
  - .xyz                       — standard XYZ (any source, ASE, OpenBabel, etc.)
  - .mol / .sdf                — RDKit / ChemDraw, must contain 3D coords
  - .log / .out                — Gaussian or ORCA output (parsed via cclib).
                                  Takes the **final** geometry block (the
                                  converged optimisation, or the last frame
                                  if multi-step). Works on Gaussian, ORCA,
                                  and any other cclib-supported program.

`load_smart()` dispatches based on file extension; for paths whose
extensions don't match, falls back to cclib.
"""

from __future__ import annotations

from pathlib import Path
from typing import Union

import cclib
from rdkit import Chem
from rdkit.Chem import GetPeriodicTable

from easydft.rdkit_module import Molecule3D


_PT = GetPeriodicTable()


def _atomicnum_to_symbol(z: int) -> str:
    return _PT.GetElementSymbol(int(z))


# ----------------------------------------------------------------------------
# XYZ
# ----------------------------------------------------------------------------


def load_xyz(path: Union[str, Path]) -> Molecule3D:
    """Parse a standard XYZ file. First line: atom count. Second line: comment."""
    p = Path(path)
    text = p.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    if len(lines) < 3:
        raise ValueError(f"XYZ file {p} too short (need at least 3 lines).")
    try:
        n = int(lines[0].strip())
    except ValueError:
        raise ValueError(
            f"First line of XYZ must be an integer atom count; got: {lines[0]!r}"
        ) from None

    elements: list[str] = []
    coords: list[tuple[float, float, float]] = []
    for line in lines[2 : 2 + n]:
        parts = line.split()
        if len(parts) < 4:
            continue
        symbol = parts[0]
        if symbol.isdigit():
            symbol = _atomicnum_to_symbol(int(symbol))
        elements.append(symbol)
        coords.append((float(parts[1]), float(parts[2]), float(parts[3])))

    if len(elements) != n:
        raise ValueError(
            f"XYZ header says {n} atoms but found {len(elements)} valid atom lines."
        )

    return Molecule3D(
        elements=elements,
        coords=coords,
        smiles_input=f"loaded from {p.name}",
        n_atoms=n,
    )


# ----------------------------------------------------------------------------
# MOL / SDF
# ----------------------------------------------------------------------------


def load_mol_sdf(path: Union[str, Path]) -> Molecule3D:
    """Parse a MOL (V2000/V3000) or SDF file. Must contain 3D coordinates."""
    p = Path(path)
    mol = Chem.MolFromMolFile(str(p), removeHs=False, sanitize=True)
    if mol is None:
        # try as SDF (multi-record), take first
        suppl = Chem.SDMolSupplier(str(p), removeHs=False, sanitize=True)
        mol = next((m for m in suppl if m is not None), None)
    if mol is None:
        raise ValueError(f"RDKit could not parse {p} as MOL/SDF.")

    if mol.GetNumConformers() == 0:
        raise ValueError(
            f"{p} has no 3D coordinates. EasyDFT needs an actual geometry, "
            "not just a 2D structure."
        )

    mol = Chem.AddHs(mol, addCoords=True)

    conf = mol.GetConformer()
    elements = [a.GetSymbol() for a in mol.GetAtoms()]
    coords: list[tuple[float, float, float]] = []
    for i in range(mol.GetNumAtoms()):
        pos = conf.GetAtomPosition(i)
        coords.append((pos.x, pos.y, pos.z))

    return Molecule3D(
        elements=elements,
        coords=coords,
        smiles_input=f"loaded from {p.name}",
        n_atoms=mol.GetNumAtoms(),
    )


# ----------------------------------------------------------------------------
# Gaussian / ORCA output files (via cclib)
# ----------------------------------------------------------------------------


def load_from_dft_output(path: Union[str, Path]) -> Molecule3D:
    """Extract the final (last) geometry from a Gaussian / ORCA output file.

    Uses cclib, which auto-detects the program. For multi-step jobs the last
    frame is taken — that's the converged optimisation for `opt` jobs,
    or the last freq geometry for `opt+freq` combos.
    """
    p = Path(path)
    try:
        data = cclib.io.ccread(str(p))
    except Exception as e:
        raise ValueError(f"cclib could not parse {p}: {e}") from None

    if data is None:
        raise ValueError(
            f"cclib returned no data from {p}. Is this a recognised "
            "computational-chemistry output file?"
        )

    if not getattr(data, "atomcoords", None) is not None or len(data.atomcoords) == 0:
        raise ValueError(f"No geometry blocks found in {p}.")
    if not getattr(data, "atomnos", None) is not None:
        raise ValueError(f"Atom number list not found in {p}.")

    final = data.atomcoords[-1]
    coords = [tuple(float(x) for x in row) for row in final]
    elements = [_atomicnum_to_symbol(int(z)) for z in data.atomnos]

    return Molecule3D(
        elements=elements,
        coords=coords,
        smiles_input=f"loaded from {p.name} (final geometry of {len(data.atomcoords)} step(s))",
        n_atoms=len(elements),
    )


# ----------------------------------------------------------------------------
# Smart dispatcher
# ----------------------------------------------------------------------------


_XYZ_EXTS = {".xyz"}
_MOL_EXTS = {".mol", ".sdf"}
_DFT_EXTS = {".log", ".out", ".gout"}


def load_smart(path: Union[str, Path]) -> Molecule3D:
    """Sniff the file extension and load. Falls back to cclib on unknown extensions."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Structure file not found: {p}")
    ext = p.suffix.lower()
    if ext in _XYZ_EXTS:
        return load_xyz(p)
    if ext in _MOL_EXTS:
        return load_mol_sdf(p)
    if ext in _DFT_EXTS:
        return load_from_dft_output(p)
    return load_from_dft_output(p)
