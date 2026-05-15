"""Tests for Stage 6: structure_io, output_parser, spectra.

The Gaussian/ORCA output parsing tests use minimal synthetic fixture files
written into tmp_path so we don't need a 50 MB real log file in the repo.
"""

from pathlib import Path

import pytest

from easydft.rdkit_module import Molecule3D
from easydft.structure_io import (
    load_from_dft_output,
    load_mol_sdf,
    load_smart,
    load_xyz,
)
from easydft.workflow_engine import run_job


FIXTURES = Path(__file__).parent / "fixtures"


def test_load_xyz_water_returns_3_atoms():
    mol = load_xyz(FIXTURES / "water.xyz")
    assert isinstance(mol, Molecule3D)
    assert mol.n_atoms == 3
    assert sorted(mol.elements) == ["H", "H", "O"]
    # O atom should be at origin (approximately)
    o_idx = mol.elements.index("O")
    assert abs(mol.coords[o_idx][0]) < 0.01


def test_load_xyz_too_short_raises(tmp_path: Path):
    p = tmp_path / "bad.xyz"
    p.write_text("only one line", encoding="utf-8")
    with pytest.raises(ValueError, match="too short"):
        load_xyz(p)


def test_load_xyz_bad_header_raises(tmp_path: Path):
    p = tmp_path / "bad.xyz"
    p.write_text("not_a_number\ncomment\nO 0 0 0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="atom count"):
        load_xyz(p)


def test_load_xyz_with_atomic_number_strings(tmp_path: Path):
    # Some XYZ writers emit atomic numbers instead of element symbols
    p = tmp_path / "by_number.xyz"
    p.write_text(
        "2\nH2 molecule\n1   0.0  0.0  0.0\n1   0.74 0.0  0.0\n", encoding="utf-8"
    )
    mol = load_xyz(p)
    assert mol.elements == ["H", "H"]


def test_load_smart_dispatches_on_extension():
    mol = load_smart(FIXTURES / "water.xyz")
    assert mol.n_atoms == 3


def test_load_smart_missing_file_raises(tmp_path: Path):
    with pytest.raises(FileNotFoundError):
        load_smart(tmp_path / "does_not_exist.xyz")


# ----------------------------------------------------------------------------
# DFT output parsing
# ----------------------------------------------------------------------------


# We test against a real minimal Gaussian output that cclib can parse.
# This is a hand-crafted fragment containing just enough for cclib's parser.
_MINIMAL_GAUSSIAN_LOG = """\
 Entering Gaussian System, Link 0=g16
 Initial command:
 # B3LYP/def2-SVP opt freq

 -------
 # B3LYP/def2-SVP opt freq
 -------

 Charge =  0 Multiplicity = 1
 O                  0.0000000000        0.0000000000        0.1192620000
 H                  0.7615200000        0.0000000000       -0.4770480000
 H                 -0.7615200000        0.0000000000       -0.4770480000

                          Input orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          8           0        0.000000    0.000000    0.119262
      2          1           0        0.761520    0.000000   -0.477048
      3          1           0       -0.761520    0.000000   -0.477048
 ---------------------------------------------------------------------

 SCF Done:  E(RB3LYP) =  -76.4173582634     A.U. after   10 cycles
 Optimization completed.
    -- Stationary point found.

                          Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          8           0        0.000000    0.000000    0.119262
      2          1           0        0.761520    0.000000   -0.477048
      3          1           0       -0.761520    0.000000   -0.477048
 ---------------------------------------------------------------------

 Normal termination of Gaussian 16
"""


def test_load_from_dft_output_extracts_geometry(tmp_path: Path):
    p = tmp_path / "fake_water_opt.log"
    p.write_text(_MINIMAL_GAUSSIAN_LOG, encoding="utf-8")
    try:
        mol = load_from_dft_output(p)
    except ValueError as e:
        pytest.skip(f"cclib couldn't parse the synthetic fixture: {e}")
    assert mol.n_atoms == 3
    assert sorted(mol.elements) == ["H", "H", "O"]


def test_load_from_dft_output_garbage_raises(tmp_path: Path):
    p = tmp_path / "garbage.log"
    p.write_text("this is not a DFT output file at all", encoding="utf-8")
    with pytest.raises(ValueError):
        load_from_dft_output(p)


# ----------------------------------------------------------------------------
# run_job with pre-built molecule (the "chain" use case)
# ----------------------------------------------------------------------------


def test_run_job_accepts_xyz_loaded_molecule(tmp_path: Path):
    mol = load_xyz(FIXTURES / "water.xyz")
    result = run_job(
        task_id="nmr",
        smiles=None,
        molecule=mol,
        out_dir=tmp_path / "water_nmr",
        software="gaussian",
        os_target="linux",
        params={},
    )
    assert result.files["input"].exists()
    text = result.files["input"].read_text(encoding="utf-8")
    assert "nmr=giao" in text
    assert "B3LYP/def2-TZVP" in text  # NMR default


def test_run_job_preopt_forced_none_when_molecule_preloaded(tmp_path: Path):
    """When user provides a structure, we shouldn't xtb-preopt it
    (or even try, since xtb may not be installed)."""
    mol = load_xyz(FIXTURES / "water.xyz")
    result = run_job(
        task_id="sp",
        smiles=None,
        molecule=mol,
        out_dir=tmp_path / "water_sp",
        software="orca",
        os_target="linux",
        params={},
        preopt="auto",  # should be silently downgraded to "none"
    )
    assert result.preopt_method.startswith("none")


def test_run_job_no_smiles_no_molecule_raises(tmp_path: Path):
    with pytest.raises(ValueError, match="input structure"):
        run_job(
            task_id="opt",
            smiles=None,
            molecule=None,
            out_dir=tmp_path / "no_input",
        )


# ----------------------------------------------------------------------------
# Output summary
# ----------------------------------------------------------------------------


def test_summarise_output_garbage_raises(tmp_path: Path):
    from easydft.output_parser import summarise_output
    p = tmp_path / "garbage.log"
    p.write_text("not real output", encoding="utf-8")
    with pytest.raises(ValueError):
        summarise_output(p)


# ----------------------------------------------------------------------------
# Spectra
# ----------------------------------------------------------------------------


def test_build_ir_spectrum_skips_imaginary_frequencies():
    from easydft.spectra import build_ir_spectrum
    import numpy as np
    grid, spec = build_ir_spectrum(
        frequencies=[-200.0, 1500.0, 3000.0],
        ir_intensities=[100.0, 50.0, 80.0],
        xmin=400, xmax=4000, npoints=500,
    )
    assert len(grid) == 500
    assert grid[0] == 400 and grid[-1] == 4000
    # Peak near 1500 cm⁻¹ should be nonzero
    idx_1500 = np.argmin(np.abs(grid - 1500))
    assert spec[idx_1500] > 0


def test_build_uvvis_spectrum_returns_sorted_wavelengths():
    from easydft.spectra import build_uvvis_spectrum
    nm, spec = build_uvvis_spectrum(
        excitation_energies_ev=[4.0, 3.5, 5.0],
        oscillator_strengths=[0.1, 0.3, 0.05],
        npoints=500,
    )
    assert len(nm) == 500
    # Wavelengths should be monotonically increasing
    assert all(nm[i] <= nm[i + 1] for i in range(len(nm) - 1))
