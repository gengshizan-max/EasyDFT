from pathlib import Path

import pytest

from easydft.input_generator import (
    input_filename,
    output_filename,
    render_input,
    render_submit_script,
    write_job_folder,
)
from easydft.rdkit_module import smiles_to_3d
from easydft.task_router import get_task


def test_gaussian_opt_freq_contains_keywords():
    mol = smiles_to_3d("CCO")
    text = render_input(
        task=get_task("opt_freq"),
        software="gaussian",
        molecule=mol,
        params={},
    )
    assert "B3LYP/def2-SVP" in text
    assert "opt freq" in text.lower()
    assert "%chk=molecule.chk" in text
    assert "0 1" in text  # charge / multiplicity
    assert text.count("C ") + text.count("H ") + text.count("O ") >= 9


def test_orca_opt_freq_contains_keywords():
    mol = smiles_to_3d("CCO")
    text = render_input(
        task=get_task("opt_freq"),
        software="orca",
        molecule=mol,
        params={},
    )
    assert "! B3LYP def2-SVP Opt NumFreq" in text
    assert "* xyz 0 1" in text
    assert text.strip().endswith("*")


def test_unknown_software_raises():
    mol = smiles_to_3d("O")
    with pytest.raises(ValueError, match="Unknown software"):
        render_input(get_task("opt"), software="psi4", molecule=mol, params={})


def test_input_filename_per_software():
    assert input_filename("gaussian") == "gaussian_input.gjf"
    assert input_filename("orca") == "orca_input.inp"
    assert output_filename("gaussian") == "gaussian_output.log"
    assert output_filename("orca") == "orca_output.out"


def test_submit_script_windows_vs_linux():
    win = render_submit_script("windows", "gaussian", "gaussian_input.gjf", "gaussian_output.log")
    lin = render_submit_script("linux", "gaussian", "gaussian_input.gjf", "gaussian_output.log")
    assert "@echo off" in win
    assert "pause" in win
    assert "#!/bin/bash" in lin
    assert "g16 " in lin


def test_write_job_folder_creates_all_files(tmp_path: Path):
    mol = smiles_to_3d("CCO")
    files = write_job_folder(
        out_dir=tmp_path / "etoh",
        task=get_task("opt_freq"),
        software="gaussian",
        os_target="windows",
        molecule=mol,
        params={},
    )
    for key in ("xyz", "input", "submit", "readme"):
        assert files[key].exists(), f"{key} file missing"

    input_text = files["input"].read_bytes()
    assert b"\r\n" in input_text  # Windows line endings

    readme_text = files["readme"].read_text(encoding="utf-8")
    assert "EasyDFT" in readme_text
    assert "submit.bat" in readme_text


def test_write_job_folder_linux_uses_sh_script(tmp_path: Path):
    mol = smiles_to_3d("CCO")
    files = write_job_folder(
        out_dir=tmp_path / "etoh",
        task=get_task("opt_freq"),
        software="orca",
        os_target="linux",
        molecule=mol,
        params={},
    )
    assert files["submit"].name == "submit.sh"
    raw = files["submit"].read_bytes()
    assert b"\r\n" not in raw


def test_custom_params_override_defaults():
    mol = smiles_to_3d("O")
    text = render_input(
        task=get_task("opt"),
        software="gaussian",
        molecule=mol,
        params={"functional": "M06-2X", "basis": "def2-TZVP", "charge": -1, "mult": 2},
    )
    # M06-2X → M062X for Gaussian (per-software translation)
    assert "M062X/def2-TZVP" in text
    assert "-1 2" in text


def test_gaussian_solvent_water_renders_smd():
    mol = smiles_to_3d("O")
    text = render_input(
        task=get_task("opt_freq"),
        software="gaussian",
        molecule=mol,
        params={"solvent": "water"},
    )
    assert "scrf=(smd,solvent=water)" in text


def test_gaussian_solvent_dcm_maps_to_dichloromethane():
    mol = smiles_to_3d("O")
    text = render_input(
        task=get_task("opt"),
        software="gaussian",
        molecule=mol,
        params={"solvent": "dcm"},
    )
    assert "scrf=(smd,solvent=dichloromethane)" in text


def test_orca_solvent_renders_cpcm():
    mol = smiles_to_3d("O")
    text = render_input(
        task=get_task("opt_freq"),
        software="orca",
        molecule=mol,
        params={"solvent": "water"},
    )
    assert "CPCM(water)" in text


def test_orca_solvent_dcm_uses_ch2cl2():
    mol = smiles_to_3d("O")
    text = render_input(
        task=get_task("sp"),
        software="orca",
        molecule=mol,
        params={"solvent": "dcm"},
    )
    assert "CPCM(ch2cl2)" in text


def test_gas_phase_has_no_solvent_keyword():
    mol = smiles_to_3d("O")
    g_text = render_input(get_task("opt"), "gaussian", mol, {})
    o_text = render_input(get_task("opt"), "orca", mol, {})
    assert "scrf" not in g_text.lower()
    assert "cpcm" not in o_text.lower()


def test_unknown_solvent_in_params_raises():
    mol = smiles_to_3d("O")
    with pytest.raises(ValueError, match="Unknown solvent"):
        render_input(get_task("opt"), "gaussian", mol, {"solvent": "unobtainium"})


def test_m062x_renders_correctly_per_software():
    mol = smiles_to_3d("O")
    g_text = render_input(get_task("opt"), "gaussian", mol, {"functional": "M06-2X"})
    o_text = render_input(get_task("opt"), "orca", mol, {"functional": "M06-2X"})
    # Gaussian needs M062X (no dash)
    assert "M062X/" in g_text
    assert "M06-2X" not in g_text
    # ORCA accepts M06-2X
    assert "! M06-2X " in o_text


def test_pbe0_renders_pbe1pbe_for_gaussian():
    mol = smiles_to_3d("O")
    g_text = render_input(get_task("opt"), "gaussian", mol, {"functional": "PBE0"})
    o_text = render_input(get_task("opt"), "orca", mol, {"functional": "PBE0"})
    assert "PBE1PBE/" in g_text
    assert "! PBE0 " in o_text


def test_wb97xd_renders_correctly():
    mol = smiles_to_3d("O")
    g_text = render_input(get_task("opt"), "gaussian", mol, {"functional": "ωB97X-D"})
    o_text = render_input(get_task("opt"), "orca", mol, {"functional": "ωB97X-D"})
    assert "wB97XD/" in g_text
    assert "! wB97X-D3 " in o_text


def test_custom_functional_passes_through():
    """User typed something not in our registry — should appear literally."""
    mol = smiles_to_3d("O")
    g_text = render_input(get_task("opt"), "gaussian", mol, {"functional": "r2SCAN-3c"})
    assert "r2SCAN-3c/" in g_text


def test_b3lyp_d3bj_emits_dispersion_keyword_gaussian():
    """B3LYP-D3(BJ) (now a registered preset) should render with
    EmpiricalDispersion=GD3BJ on the Gaussian route line."""
    mol = smiles_to_3d("O")
    text = render_input(
        get_task("opt"), "gaussian", mol, {"functional": "B3LYP-D3(BJ)"},
    )
    # Method translates to plain B3LYP; D3BJ goes as a separate route keyword
    assert "B3LYP/" in text
    assert "EmpiricalDispersion=GD3BJ" in text


def test_b3lyp_d3bj_emits_dispersion_keyword_orca():
    mol = smiles_to_3d("O")
    text = render_input(
        get_task("opt"), "orca", mol, {"functional": "B3LYP-D3(BJ)"},
    )
    assert "! B3LYP def2-SVP D3BJ" in text


def test_open_shell_doublet_gets_u_prefix_gaussian():
    """For mult=2 (radicals), Gaussian needs unrestricted method (UB3LYP)."""
    mol = smiles_to_3d("[CH3]")  # methyl radical, doublet
    text = render_input(
        get_task("opt"), "gaussian", mol, {"charge": 0, "mult": 2},
    )
    assert "UB3LYP/" in text


def test_open_shell_doublet_uks_orca():
    """For mult=2 (radicals), ORCA needs UKS."""
    mol = smiles_to_3d("[CH3]")
    text = render_input(
        get_task("opt"), "orca", mol, {"charge": 0, "mult": 2},
    )
    assert "UKS B3LYP" in text


def test_closed_shell_singlet_no_u_prefix():
    """For mult=1, no U prefix needed."""
    mol = smiles_to_3d("CCO")
    g_text = render_input(get_task("opt"), "gaussian", mol, {})
    o_text = render_input(get_task("opt"), "orca", mol, {})
    # Should NOT have UB3LYP or UKS
    assert "UB3LYP" not in g_text
    assert "UKS" not in o_text
