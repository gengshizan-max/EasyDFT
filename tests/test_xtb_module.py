"""Tests for xtb_module.

Most runtime tests are skipped automatically if xtb is not on PATH.
We always test the availability-check and the install-hint error message.
"""

from pathlib import Path

import pytest

from easydft.rdkit_module import smiles_to_3d
from easydft.xtb_module import (
    XTB_INSTALL_HINT,
    get_xtb_version,
    optimize_geometry,
    xtb_available,
)


def test_xtb_available_returns_bool():
    assert isinstance(xtb_available(), bool)


def test_install_hint_mentions_path_and_url():
    assert "PATH" in XTB_INSTALL_HINT
    assert "github.com/grimme-lab/xtb" in XTB_INSTALL_HINT


def test_optimize_geometry_without_xtb_raises_with_install_hint(tmp_path: Path):
    if xtb_available():
        pytest.skip("xtb is installed; this test only verifies the missing-xtb path.")
    mol = smiles_to_3d("O")
    with pytest.raises(RuntimeError, match="xtb command not found"):
        optimize_geometry(mol, work_dir=tmp_path / "xtb_work")


def test_version_returns_string_or_none():
    v = get_xtb_version()
    assert v is None or isinstance(v, str)


@pytest.mark.skipif(not xtb_available(), reason="xtb not on PATH")
def test_water_xtb_optimization(tmp_path: Path):
    """Integration test: actually run xtb on water and read the result back."""
    mol = smiles_to_3d("O")
    result = optimize_geometry(mol, work_dir=tmp_path / "xtb_water")
    assert result.optimized.n_atoms == 3
    assert sorted(result.optimized.elements) == ["H", "H", "O"]
    assert result.converged
    assert result.final_energy_hartree is not None
    assert -10.0 < result.final_energy_hartree < 0.0


@pytest.mark.skipif(not xtb_available(), reason="xtb not on PATH")
def test_ethanol_xtb_with_solvent(tmp_path: Path):
    mol = smiles_to_3d("CCO")
    result = optimize_geometry(
        mol, work_dir=tmp_path / "xtb_etoh", solvent_xtb="water"
    )
    assert result.optimized.n_atoms == 9
    assert result.converged
