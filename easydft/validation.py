"""Sanity checks on user-supplied charge / multiplicity.

The classic beginner trap: a methyl radical (CH₃) has 9 electrons total.
After charge=0, that's 9 unpaired-able electrons → can't form a singlet.
Users who type `--mult 1` for a radical produce nonsense calculations that
DFT will happily run to convergence on the wrong electronic state.

We catch this with a simple parity check: (n_electrons - charge) and mult
must have matching parity.
"""

from __future__ import annotations

from rdkit.Chem import GetPeriodicTable

from easydft.rdkit_module import Molecule3D


_PT = GetPeriodicTable()


def total_electrons(molecule: Molecule3D, charge: int = 0) -> int:
    """Sum of atomic numbers minus net charge."""
    z_total = sum(_PT.GetAtomicNumber(el) for el in molecule.elements)
    return z_total - charge


def validate_charge_mult(
    molecule: Molecule3D,
    charge: int,
    mult: int,
) -> None:
    """Raise ValueError if (n_electrons, charge, mult) is inconsistent.

    Rules:
      - mult must be >= 1
      - mult - 1 = number of unpaired electrons
      - parity check: an odd number of electrons CAN'T be a singlet (mult=1).
        An even number can't be a doublet (mult=2). Etc.
    """
    if mult < 1:
        raise ValueError(f"Spin multiplicity must be >= 1, got {mult}.")

    n_e = total_electrons(molecule, charge)
    if n_e < 0:
        raise ValueError(
            f"With charge={charge}, this molecule would have {n_e} electrons "
            "(negative). Check the charge sign."
        )

    n_unpaired = mult - 1
    # Parity must match
    if (n_e % 2) != (n_unpaired % 2):
        # Find some valid mults nearby for a helpful hint
        if n_e % 2 == 0:
            suggestion = "1 (singlet) or 3 (triplet)"
        else:
            suggestion = "2 (doublet) or 4 (quartet)"
        raise ValueError(
            f"Inconsistent charge / spin: this molecule has {n_e} electrons "
            f"(after charge {charge:+d}), so multiplicity {mult} is impossible "
            f"(parity mismatch). For {n_e} electrons, valid multiplicities are "
            f"odd-only if electrons are even, even-only if odd → try {suggestion}."
        )
