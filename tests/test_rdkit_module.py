from pathlib import Path

import pytest

from easydft.rdkit_module import Molecule3D, smiles_to_3d, write_xyz


def test_water_has_three_atoms():
    mol = smiles_to_3d("O")
    assert mol.n_atoms == 3
    elements = sorted(mol.elements)
    assert elements == ["H", "H", "O"]


def test_ethanol_has_nine_atoms():
    mol = smiles_to_3d("CCO")
    assert mol.n_atoms == 9
    assert mol.elements.count("C") == 2
    assert mol.elements.count("O") == 1
    assert mol.elements.count("H") == 6


def test_invalid_smiles_raises():
    with pytest.raises(ValueError, match="parse SMILES"):
        smiles_to_3d("not_a_valid_smiles_!!!")


def test_empty_smiles_raises():
    with pytest.raises(ValueError, match="empty"):
        smiles_to_3d("")


def test_xyz_block_has_correct_shape():
    mol = smiles_to_3d("O")
    block = mol.xyz_block(comment="water")
    lines = block.strip().split("\n")
    assert lines[0] == "3"
    assert lines[1] == "water"
    assert len(lines) == 5
    for atom_line in lines[2:]:
        parts = atom_line.split()
        assert parts[0] in {"O", "H"}
        assert len(parts) == 4
        float(parts[1]); float(parts[2]); float(parts[3])


def test_write_xyz_linux_uses_lf(tmp_path: Path):
    mol = smiles_to_3d("O")
    out = tmp_path / "water.xyz"
    write_xyz(mol, out, os_target="linux")
    raw = out.read_bytes()
    assert b"\r\n" not in raw
    assert raw.count(b"\n") >= 4


def test_write_xyz_windows_uses_crlf(tmp_path: Path):
    mol = smiles_to_3d("O")
    out = tmp_path / "water.xyz"
    write_xyz(mol, out, os_target="windows")
    raw = out.read_bytes()
    assert raw.count(b"\r\n") >= 4
