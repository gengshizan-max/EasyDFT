import pytest

from easydft.solvent import (
    GAS_PHASE,
    SOLVENT_REGISTRY,
    get_solvent,
    is_gas_phase,
    list_solvents,
)


def test_water_in_registry():
    e = get_solvent("water")
    assert e.canonical == "water"
    assert e.gaussian == "water"
    assert e.orca == "water"
    assert e.xtb == "water"


def test_dcm_differs_per_software():
    e = get_solvent("dcm")
    assert e.gaussian == "dichloromethane"
    assert e.orca == "ch2cl2"
    assert e.xtb == "ch2cl2"


def test_case_insensitive_lookup():
    assert get_solvent("Water").canonical == "water"
    assert get_solvent("DCM").canonical == "dcm"


def test_gas_phase_returns_none():
    assert get_solvent(None) is None
    assert get_solvent("gas") is None
    assert get_solvent("GAS") is None
    assert is_gas_phase(None)
    assert is_gas_phase("gas")
    assert not is_gas_phase("water")


def test_unknown_solvent_raises():
    with pytest.raises(ValueError, match="Unknown solvent"):
        get_solvent("unobtainium")


def test_registry_has_common_organics():
    must_have = {"water", "methanol", "ethanol", "acetonitrile", "dcm", "toluene", "dmso", "thf"}
    assert must_have.issubset(SOLVENT_REGISTRY.keys())


def test_list_solvents_returns_entries():
    entries = list_solvents()
    assert len(entries) >= 10
    assert all(hasattr(e, "canonical") for e in entries)
