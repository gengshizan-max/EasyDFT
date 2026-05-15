"""Tests for Stage 5: atom_mapper, reaction_module, ts_module, ts/irc tasks."""

from pathlib import Path

import pytest

from easydft.atom_mapper import (
    RXNMAPPER_INSTALL_HINT,
    auto_map_reaction,
    ensure_atom_mapped,
    is_atom_mapped,
    rxnmapper_available,
)
from easydft.input_generator import render_input
from easydft.reaction_module import linear_interpolate, parse_reaction
from easydft.rdkit_module import smiles_to_3d
from easydft.task_router import get_task
from easydft.ts_module import locate_ts_guess
from easydft.workflow_engine import run_job
from easydft.xtb_module import xtb_available


# ---------- atom_mapper ----------

def test_is_atom_mapped_detects_colon_tokens():
    assert is_atom_mapped("[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]")
    assert is_atom_mapped("[C:1]C>>CC")
    assert not is_atom_mapped("[Cl-].CBr>>ClC.[Br-]")
    assert not is_atom_mapped("CCO>>CC=O")


def test_ensure_atom_mapped_passes_mapped_through():
    rxn = "[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]"
    result = ensure_atom_mapped(rxn)
    assert result.rxn_smiles == rxn
    assert result.was_auto_mapped is False


def test_ensure_atom_mapped_no_arrow_raises():
    with pytest.raises(ValueError, match=">>"):
        ensure_atom_mapped("just_a_smiles")


def test_ensure_atom_mapped_without_rxnmapper_falls_through_if_already_mapped():
    rxn = "[C:1][O:2]>>[C:1]=[O:2]"
    result = ensure_atom_mapped(rxn, auto=False)
    assert result.rxn_smiles == rxn


def test_ensure_atom_mapped_without_rxnmapper_auto_false_raises_on_unmapped():
    with pytest.raises(ValueError, match="atom maps"):
        ensure_atom_mapped("CCO>>CC=O", auto=False)


@pytest.mark.skipif(rxnmapper_available(), reason="RXNMapper installed — testing the missing-deps path")
def test_auto_map_without_rxnmapper_gives_install_hint():
    with pytest.raises(RuntimeError, match="RXNMapper"):
        auto_map_reaction("CCO>>CC=O")


def test_rxnmapper_install_hint_mentions_pip():
    assert "pip install rxnmapper" in RXNMAPPER_INSTALL_HINT


# ---------- reaction_module ----------

SN2_RXN = "[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]"


def test_parse_sn2_reaction_yields_matching_atom_counts():
    # SN2: Cl + CH3 + Br = 1 + 1 + 3H + 1 = 6 atoms
    rs = parse_reaction(SN2_RXN)
    assert rs.n_atoms == 6
    assert rs.reactant.n_atoms == rs.product.n_atoms


def test_parse_sn2_element_order_matches():
    rs = parse_reaction(SN2_RXN)
    assert rs.reactant.elements == rs.product.elements


def test_parse_reaction_rejects_no_arrow():
    with pytest.raises(ValueError, match=">>"):
        parse_reaction("CCO")


def test_parse_reaction_rejects_unmapped_heavy_atoms():
    with pytest.raises(ValueError, match="atom-map"):
        parse_reaction("[Cl-].CBr>>ClC.[Br-]")  # no maps


def test_parse_reaction_rejects_unbalanced_atom_count():
    # Add an extra atom on one side
    with pytest.raises(ValueError, match="atoms"):
        parse_reaction("[C:1][O:2]>>[C:1]=[O:2].[H:3][H:4]")


def test_linear_interpolation_frame_count():
    rs = parse_reaction(SN2_RXN)
    frames = linear_interpolate(rs.reactant, rs.product, n_frames=5)
    assert len(frames) == 5
    # Frame 0 is exactly the reactant
    assert frames[0].coords == rs.reactant.coords
    # Frame -1 is exactly the product
    assert frames[-1].coords == rs.product.coords


def test_linear_interpolation_middle_is_average():
    rs = parse_reaction(SN2_RXN)
    frames = linear_interpolate(rs.reactant, rs.product, n_frames=3)
    # Middle frame should be the per-atom average of reactant and product
    for i in range(rs.n_atoms):
        r = rs.reactant.coords[i]
        p = rs.product.coords[i]
        m = frames[1].coords[i]
        for dim in range(3):
            assert m[dim] == pytest.approx((r[dim] + p[dim]) / 2)


def test_interpolation_rejects_few_frames():
    rs = parse_reaction(SN2_RXN)
    with pytest.raises(ValueError, match="n_frames"):
        linear_interpolate(rs.reactant, rs.product, n_frames=2)


# ---------- ts_module ----------

def test_locate_ts_guess_without_xtb_returns_middle_frame(tmp_path: Path):
    if xtb_available():
        pytest.skip("xtb installed — fallback path can't be tested in this env")
    rs = parse_reaction(SN2_RXN)
    frames = linear_interpolate(rs.reactant, rs.product, n_frames=7)
    guess = locate_ts_guess(frames, tmp_path / "ts")
    assert guess.method == "middle-frame-fallback"
    assert guess.frame_index == 3  # middle of 7
    assert all(e is None for e in guess.energies_hartree)


@pytest.mark.skipif(not xtb_available(), reason="xtb not on PATH")
def test_locate_ts_guess_with_xtb_scans(tmp_path: Path):
    rs = parse_reaction(SN2_RXN)
    frames = linear_interpolate(rs.reactant, rs.product, n_frames=5)
    guess = locate_ts_guess(frames, tmp_path / "ts", charge=-1, mult=1)
    assert guess.method == "xtb-scan"
    assert all(isinstance(e, float) for e in guess.energies_hartree)


# ---------- TS task templates ----------

def test_gaussian_ts_template_has_optts_keyword():
    rs = parse_reaction(SN2_RXN)
    text = render_input(
        get_task("ts"), "gaussian", rs.reactant,
        {"charge": -1, "mult": 1},
    )
    assert "opt=(ts,calcfc,noeigen" in text
    assert "freq" in text


def test_orca_ts_template_has_optts_block():
    rs = parse_reaction(SN2_RXN)
    text = render_input(
        get_task("ts"), "orca", rs.reactant,
        {"charge": -1, "mult": 1},
    )
    assert "OptTS" in text
    assert "Calc_Hess" in text


# ---------- IRC templates ----------

def test_gaussian_irc_template_has_irc_keyword():
    mol = smiles_to_3d("CCO")
    text = render_input(get_task("irc"), "gaussian", mol, {})
    assert "irc=(calcfc" in text


def test_orca_irc_template_has_irc_keyword():
    mol = smiles_to_3d("CCO")
    text = render_input(get_task("irc"), "orca", mol, {})
    assert "! B3LYP def2-SVP IRC" in text
    assert "%irc" in text


# ---------- Full workflow: TS task ----------

def test_run_job_ts_without_reaction_raises(tmp_path: Path):
    with pytest.raises(ValueError, match="reaction SMILES"):
        run_job(
            task_id="ts",
            smiles=None,
            out_dir=tmp_path / "ts_no_rxn",
            params={"charge": -1, "mult": 1},
        )


def test_run_job_ts_with_unmapped_rxn_no_rxnmapper_fails_gracefully(tmp_path: Path):
    if rxnmapper_available():
        pytest.skip("RXNMapper installed — error path can't be tested")
    with pytest.raises(RuntimeError, match="RXNMapper"):
        run_job(
            task_id="ts",
            smiles=None,
            out_dir=tmp_path / "ts_unmapped",
            params={"charge": -1, "mult": 1},
            reaction_smiles="[Cl-].CBr>>ClC.[Br-]",
            auto_map=True,
        )


def test_run_job_ts_with_mapped_rxn_produces_files(tmp_path: Path):
    result = run_job(
        task_id="ts",
        smiles=None,
        out_dir=tmp_path / "sn2",
        software="gaussian",
        os_target="linux",
        params={"charge": -1, "mult": 1},
        reaction_smiles=SN2_RXN,
        n_frames=5,
        auto_map=False,
    )
    for key in ("xyz", "input", "submit", "readme"):
        assert result.files[key].exists()
    text = result.files["input"].read_text(encoding="utf-8")
    assert "opt=(ts,calcfc,noeigen" in text
    assert "-1 1" in text  # charge / mult
    assert result.mapped_reaction is not None
    assert result.ts_guess is not None


def test_run_job_ts_orca_produces_optts(tmp_path: Path):
    result = run_job(
        task_id="ts",
        smiles=None,
        out_dir=tmp_path / "sn2_orca",
        software="orca",
        os_target="linux",
        params={"charge": -1, "mult": 1},
        reaction_smiles=SN2_RXN,
        n_frames=5,
        auto_map=False,
    )
    text = result.files["input"].read_text(encoding="utf-8")
    assert "OptTS" in text
    assert "* xyz -1 1" in text
