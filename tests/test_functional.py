import pytest

from easydft.functional import (
    BASIS_PRESETS,
    FUNCTIONAL_REGISTRY,
    list_functionals,
    resolve_functional,
)


def test_b3lyp_is_identical_across_software():
    assert resolve_functional("B3LYP", "gaussian") == "B3LYP"
    assert resolve_functional("B3LYP", "orca") == "B3LYP"


def test_m062x_translated_for_gaussian():
    # Gaussian wants M062X (no dash), ORCA wants M06-2X.
    assert resolve_functional("M06-2X", "gaussian") == "M062X"
    assert resolve_functional("M06-2X", "orca") == "M06-2X"


def test_pbe0_translated_for_gaussian():
    assert resolve_functional("PBE0", "gaussian") == "PBE1PBE"
    assert resolve_functional("PBE0", "orca") == "PBE0"


def test_wb97xd_translated():
    assert resolve_functional("ωB97X-D", "gaussian") == "wB97XD"
    assert resolve_functional("ωB97X-D", "orca") == "wB97X-D3"


def test_unknown_functional_passes_through():
    # Custom names not in the registry should pass through unchanged.
    assert resolve_functional("r2SCAN-3c", "gaussian") == "r2SCAN-3c"
    assert resolve_functional("r2SCAN", "orca") == "r2SCAN"


def test_unknown_software_raises():
    with pytest.raises(ValueError, match="Unknown software"):
        resolve_functional("B3LYP", "psi4")


def test_registry_has_core_presets():
    assert len(FUNCTIONAL_REGISTRY) >= 7
    must_have = {"B3LYP", "M06-2X", "PBE0", "CAM-B3LYP", "ωB97X-D", "TPSS", "HF",
                 "B3LYP-D3(BJ)", "PBE0-D3(BJ)", "TPSS-D3(BJ)"}
    assert must_have.issubset(set(FUNCTIONAL_REGISTRY.keys()))


def test_list_functionals_returns_entries():
    entries = list_functionals()
    assert len(entries) >= 7
    assert all(hasattr(e, "canonical") for e in entries)
    assert all(hasattr(e, "gaussian") for e in entries)
    assert all(hasattr(e, "orca") for e in entries)
    assert all(hasattr(e, "gaussian_extra") for e in entries)
    assert all(hasattr(e, "orca_extra") for e in entries)


def test_dispersion_variants_have_extras():
    from easydft.functional import resolve_extra
    # B3LYP-D3(BJ) should give the dispersion keyword
    assert resolve_extra("B3LYP-D3(BJ)", "gaussian") == "EmpiricalDispersion=GD3BJ"
    assert resolve_extra("B3LYP-D3(BJ)", "orca") == "D3BJ"
    # Plain B3LYP has no extras
    assert resolve_extra("B3LYP", "gaussian") == ""
    assert resolve_extra("B3LYP", "orca") == ""


def test_basis_presets_include_common():
    names = [n for n, _ in BASIS_PRESETS]
    must_have = {"def2-SVP", "def2-TZVP", "6-31G(d)", "cc-pVDZ", "aug-cc-pVTZ"}
    assert must_have.issubset(set(names))
