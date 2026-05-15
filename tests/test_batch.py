from pathlib import Path

import pytest

from easydft.batch import (
    BatchRow,
    parse_csv,
    parse_smiles_list,
    run_batch,
)


FIXTURES = Path(__file__).parent / "fixtures"


# ---------- parse_csv ----------

def test_parse_csv_returns_correct_count():
    rows = parse_csv(FIXTURES / "small_batch.csv")
    assert len(rows) == 4
    assert rows[0].name == "water"
    assert rows[0].input_kind == "smiles"
    assert rows[0].input_value == "O"


def test_parse_csv_picks_up_per_row_params():
    rows = parse_csv(FIXTURES / "small_batch.csv")
    # charge/mult parsed as int via _parse_param_value
    assert rows[0].params["charge"] == 0
    assert rows[0].params["mult"] == 1


def test_parse_csv_missing_file_raises(tmp_path: Path):
    with pytest.raises(FileNotFoundError):
        parse_csv(tmp_path / "nope.csv")


def test_parse_csv_missing_name_column_raises(tmp_path: Path):
    bad = tmp_path / "bad.csv"
    bad.write_text("smiles\nCCO\nCN\n", encoding="utf-8")
    with pytest.raises(ValueError, match="'name' column"):
        parse_csv(bad)


def test_parse_csv_missing_input_column_raises(tmp_path: Path):
    bad = tmp_path / "bad.csv"
    bad.write_text("name,foo\nwater,1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="input column"):
        parse_csv(bad)


# ---------- parse_smiles_list ----------

def test_parse_smiles_list_assigns_default_names():
    rows = parse_smiles_list("CCO\nCN\n")
    assert len(rows) == 2
    assert rows[0].name == "mol_001"
    assert rows[1].name == "mol_002"
    assert rows[0].input_value == "CCO"
    assert rows[1].input_value == "CN"


def test_parse_smiles_list_keeps_user_names_via_tab():
    rows = parse_smiles_list("ethanol\tCCO\nmethylamine\tCN\n")
    assert rows[0].name == "ethanol"
    assert rows[0].input_value == "CCO"


def test_parse_smiles_list_skips_comments_and_blanks():
    rows = parse_smiles_list("CCO\n\n# a comment\nCN\n")
    assert len(rows) == 2


# ---------- run_batch ----------

def test_run_batch_succeeds_on_good_rows_and_isolates_failures(tmp_path: Path):
    rows = parse_csv(FIXTURES / "small_batch.csv")
    report = run_batch(
        rows,
        out_dir=tmp_path / "batch",
        task_id="opt_freq",
        software="gaussian",
        os_target="linux",
        preopt="rdkit",
    )
    # Three good (water, methanol, ammonia), one bad SMILES → one failure
    assert report.n_success == 3
    assert report.n_failure == 1
    failed = [r for r in report.rows if not r.success][0]
    assert failed.row.name == "broken"
    assert "parse" in failed.error.lower() or "smiles" in failed.error.lower()


def test_run_batch_creates_per_row_folders(tmp_path: Path):
    rows = parse_smiles_list("ethanol\tCCO\nmethylamine\tCN\n")
    report = run_batch(
        rows,
        out_dir=tmp_path / "batch",
        task_id="opt",
        software="orca",
        os_target="linux",
        preopt="rdkit",
    )
    assert report.n_success == 2
    assert (tmp_path / "batch" / "ethanol" / "orca_input.inp").exists()
    assert (tmp_path / "batch" / "methylamine" / "orca_input.inp").exists()


def test_run_batch_writes_index_csv(tmp_path: Path):
    rows = parse_smiles_list("water\tO\n")
    report = run_batch(
        rows,
        out_dir=tmp_path / "batch",
        task_id="sp",
        preopt="rdkit",
    )
    index = (tmp_path / "batch" / "index.csv")
    assert index.exists()
    text = index.read_text(encoding="utf-8")
    assert "water" in text
    assert "success" in text or "1" in text


def test_run_batch_progress_callback_invoked(tmp_path: Path):
    rows = parse_smiles_list("water\tO\nmethanol\tCO\n")
    calls = []

    def cb(i, total, row):
        calls.append((i, total, row.name))

    run_batch(rows, out_dir=tmp_path / "batch",
              task_id="sp", preopt="rdkit", progress_callback=cb)
    assert len(calls) == 2
    assert calls[0] == (0, 2, "water")
    assert calls[1] == (1, 2, "methanol")


def test_run_batch_per_row_params_override_base(tmp_path: Path):
    # Per-row params should override CLI-level base params.
    rows = [
        BatchRow(row_index=0, name="anion", input_kind="smiles",
                 input_value="CCO", params={"charge": -1, "mult": 2,
                                            "functional": "M06-2X"}),
    ]
    report = run_batch(
        rows,
        out_dir=tmp_path / "batch",
        task_id="opt",
        software="gaussian",
        params={"functional": "B3LYP"},  # CSV row overrides this
        preopt="rdkit",
    )
    assert report.n_success == 1
    text = (tmp_path / "batch" / "anion" / "gaussian_input.gjf").read_text(
        encoding="utf-8"
    )
    assert "M062X" in text          # M06-2X → M062X for Gaussian
    assert "-1 2" in text           # charge/mult from CSV row
