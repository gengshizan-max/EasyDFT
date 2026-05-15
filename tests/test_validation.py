from pathlib import Path

import pytest

from easydft.rdkit_module import smiles_to_3d
from easydft.validation import total_electrons, validate_charge_mult
from easydft.workflow_engine import run_job


def test_total_electrons_water():
    mol = smiles_to_3d("O")
    # 8 + 1 + 1 = 10 electrons
    assert total_electrons(mol, charge=0) == 10


def test_total_electrons_with_negative_charge():
    mol = smiles_to_3d("[OH-]")
    # OH has 8+1=9 protons; anion → 10 electrons.
    assert total_electrons(mol, charge=-1) == 10


def test_validate_closed_shell_water_singlet_OK():
    mol = smiles_to_3d("O")
    # Should not raise
    validate_charge_mult(mol, charge=0, mult=1)


def test_validate_methyl_radical_doublet_OK():
    mol = smiles_to_3d("[CH3]")
    # CH3 has 6+1+1+1 = 9 electrons; doublet is correct.
    validate_charge_mult(mol, charge=0, mult=2)


def test_validate_methyl_radical_as_singlet_RAISES():
    """The textbook error: setting mult=1 for an odd-electron molecule."""
    mol = smiles_to_3d("[CH3]")
    with pytest.raises(ValueError, match="multiplicity"):
        validate_charge_mult(mol, charge=0, mult=1)


def test_validate_water_as_doublet_RAISES():
    """The other direction: mult=2 for an even-electron molecule."""
    mol = smiles_to_3d("O")  # 10 electrons
    with pytest.raises(ValueError, match="multiplicity"):
        validate_charge_mult(mol, charge=0, mult=2)


def test_validate_negative_mult_RAISES():
    mol = smiles_to_3d("O")
    with pytest.raises(ValueError, match="multiplicity"):
        validate_charge_mult(mol, charge=0, mult=0)


def test_validate_oxygen_triplet_OK():
    """O2 ground state is triplet (2 unpaired electrons)."""
    mol = smiles_to_3d("O=O")
    # O2 has 16 electrons; triplet (mult=3) means 2 unpaired → 2 is even, OK
    validate_charge_mult(mol, charge=0, mult=3)


def test_run_job_rejects_radical_as_singlet(tmp_path: Path):
    """End-to-end: workflow_engine should refuse to write input for invalid spin."""
    with pytest.raises(ValueError, match="multiplicity"):
        run_job(
            task_id="opt",
            smiles="[CH3]",
            out_dir=tmp_path / "bad_radical",
            params={"charge": 0, "mult": 1},
            preopt="rdkit",
        )
