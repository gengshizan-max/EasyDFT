"""Tests for the three Stage 3 tasks: td, nmr, scan."""

from pathlib import Path

import pytest

from easydft.input_generator import render_input
from easydft.rdkit_module import smiles_to_3d
from easydft.task_router import get_task
from easydft.workflow_engine import run_job


# ---------- TD-DFT ----------

def test_td_task_registered():
    spec = get_task("td")
    assert spec.headline is True
    assert spec.default_params["n_states"] == 10


def test_gaussian_td_renders_keyword():
    mol = smiles_to_3d("c1ccccc1")
    text = render_input(get_task("td"), "gaussian", mol, {})
    assert "td=(nstates=10)" in text
    assert "B3LYP/def2-SVP" in text


def test_orca_td_renders_tddft_block():
    mol = smiles_to_3d("c1ccccc1")
    text = render_input(get_task("td"), "orca", mol, {})
    assert "%tddft" in text
    assert "nroots 10" in text
    assert "end" in text


def test_td_custom_nstates():
    mol = smiles_to_3d("c1ccccc1")
    g_text = render_input(get_task("td"), "gaussian", mol, {"n_states": 20})
    o_text = render_input(get_task("td"), "orca", mol, {"n_states": 20})
    assert "td=(nstates=20)" in g_text
    assert "nroots 20" in o_text


def test_td_with_solvent():
    mol = smiles_to_3d("c1ccccc1")
    text = render_input(get_task("td"), "gaussian", mol, {"solvent": "acetonitrile"})
    assert "td=(nstates=10)" in text
    assert "scrf=(smd,solvent=acetonitrile)" in text


# ---------- NMR ----------

def test_nmr_task_registered():
    spec = get_task("nmr")
    assert spec.headline is True
    assert spec.default_params["basis"] == "def2-TZVP"


def test_gaussian_nmr_renders_giao():
    mol = smiles_to_3d("CC(=O)C")
    text = render_input(get_task("nmr"), "gaussian", mol, {})
    assert "nmr=giao" in text
    assert "B3LYP/def2-TZVP" in text


def test_orca_nmr_renders_keyword():
    mol = smiles_to_3d("CC(=O)C")
    text = render_input(get_task("nmr"), "orca", mol, {})
    assert "! B3LYP def2-TZVP NMR" in text


def test_nmr_with_chloroform_solvent():
    mol = smiles_to_3d("CC(=O)C")
    text = render_input(get_task("nmr"), "gaussian", mol, {"solvent": "chloroform"})
    assert "scrf=(smd,solvent=chloroform)" in text


# ---------- Scan ----------

def test_scan_task_registered():
    spec = get_task("scan")
    assert spec.headline is False
    assert "scan_step" in spec.default_params


def test_scan_requires_atom_indices(tmp_path: Path):
    with pytest.raises(ValueError, match="--scan-bond"):
        run_job(
            task_id="scan",
            smiles="CCO",
            out_dir=tmp_path / "scan_missing",
            params={},
            preopt="rdkit",
        )


def test_scan_rejects_out_of_range_atom(tmp_path: Path):
    with pytest.raises(ValueError, match="out of range"):
        run_job(
            task_id="scan",
            smiles="O",  # 3 atoms
            out_dir=tmp_path / "scan_oor",
            params={"scan_atom_i": 1, "scan_atom_j": 99, "scan_step": 0.1, "scan_nsteps": 5},
            preopt="rdkit",
        )


def test_scan_rejects_identical_atoms(tmp_path: Path):
    with pytest.raises(ValueError, match="must be different"):
        run_job(
            task_id="scan",
            smiles="CCO",
            out_dir=tmp_path / "scan_same",
            params={"scan_atom_i": 2, "scan_atom_j": 2, "scan_step": 0.1, "scan_nsteps": 5},
            preopt="rdkit",
        )


def test_scan_rejects_zero_nsteps(tmp_path: Path):
    with pytest.raises(ValueError, match="nsteps"):
        run_job(
            task_id="scan",
            smiles="CCO",
            out_dir=tmp_path / "scan_zero",
            params={"scan_atom_i": 1, "scan_atom_j": 2, "scan_step": 0.1, "scan_nsteps": 0},
            preopt="rdkit",
        )


def test_scan_gaussian_includes_modredundant(tmp_path: Path):
    result = run_job(
        task_id="scan",
        smiles="CCO",
        out_dir=tmp_path / "scan_g",
        software="gaussian",
        params={"scan_atom_i": 1, "scan_atom_j": 2, "scan_step": 0.1, "scan_nsteps": 10},
        preopt="rdkit",
    )
    text = result.files["input"].read_text(encoding="utf-8")
    assert "opt=modredundant" in text
    assert "B 1 2 S 10 0.1000" in text


def test_scan_orca_includes_geom_scan_block(tmp_path: Path):
    result = run_job(
        task_id="scan",
        smiles="CCO",
        out_dir=tmp_path / "scan_o",
        software="orca",
        params={"scan_atom_i": 1, "scan_atom_j": 2, "scan_step": 0.1, "scan_nsteps": 10},
        preopt="rdkit",
    )
    text = result.files["input"].read_text(encoding="utf-8")
    assert "%geom Scan" in text
    # ORCA uses 0-indexed atoms
    assert "B 0 1 =" in text
    # 10 steps
    assert ", 10" in text


def test_scan_negative_step_works(tmp_path: Path):
    result = run_job(
        task_id="scan",
        smiles="CCO",
        out_dir=tmp_path / "scan_neg",
        software="orca",
        params={"scan_atom_i": 1, "scan_atom_j": 2, "scan_step": -0.05, "scan_nsteps": 8},
        preopt="rdkit",
    )
    text = result.files["input"].read_text(encoding="utf-8")
    assert "%geom Scan" in text
