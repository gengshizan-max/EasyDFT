"""Batch processing: run the same task on a list of molecules.

Input modes:
  - CSV file with at minimum a `name` and an input column (`smiles`,
    `reaction`, `xyz`, or `from_output`). Optional columns override the
    CLI-level defaults: `charge`, `mult`, `functional`, `basis`, `solvent`,
    `n_states`, `scan_atom_i`, ... — anything `run_job` accepts in `params`.
  - Plain list of SMILES (one per line, optional `name<TAB>smiles` form)
    via `run_batch_from_smiles_list()`.

Failed rows do NOT stop the batch: the exception is caught and recorded
in the per-row result. The batch always produces an `index.csv` summary.
"""

from __future__ import annotations

import csv
import sys
import traceback
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

from easydft.workflow_engine import JobResult, run_job


_NAME_COLS = {"name", "id", "label", "title"}
_INPUT_COLS = {"smiles", "reaction", "xyz", "from_output", "mol_file"}
# Params that get parsed as int / float instead of str
_INT_PARAM_KEYS = {"charge", "mult", "n_states", "scan_atom_i", "scan_atom_j",
                   "scan_nsteps", "nproc", "n_frames"}
_FLOAT_PARAM_KEYS = {"scan_step"}


@dataclass
class BatchRow:
    row_index: int
    name: str
    input_kind: str          # "smiles" / "reaction" / "xyz" / "from_output" / "mol_file"
    input_value: str
    params: dict[str, Any] = field(default_factory=dict)


@dataclass
class BatchRowResult:
    row: BatchRow
    success: bool
    out_dir: Path | None = None
    error: str | None = None


@dataclass
class BatchReport:
    rows: list[BatchRowResult]
    out_dir: Path
    n_success: int
    n_failure: int
    index_csv: Path


def _parse_param_value(key: str, raw: str) -> Any:
    """Convert CSV string values to the type run_job expects."""
    raw = raw.strip()
    if raw == "" or raw.lower() in {"none", "nan", "null"}:
        return None
    if key in _INT_PARAM_KEYS:
        return int(raw)
    if key in _FLOAT_PARAM_KEYS:
        return float(raw)
    return raw


def _slugify(name: str) -> str:
    """Make a name safe for use as a directory name."""
    cleaned = "".join(c if c.isalnum() or c in "-_." else "_" for c in name)
    return cleaned or "row"


def parse_csv(csv_path: Path) -> list[BatchRow]:
    """Read a batch CSV → list of BatchRow."""
    p = Path(csv_path)
    if not p.exists():
        raise FileNotFoundError(f"Batch CSV not found: {p}")

    with open(p, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            raise ValueError(f"Empty or unreadable CSV: {p}")

        headers = [h.strip() for h in reader.fieldnames]
        name_col = next((h for h in headers if h.lower() in _NAME_COLS), None)
        input_col = next((h for h in headers if h.lower() in _INPUT_COLS), None)
        if name_col is None:
            raise ValueError(
                f"CSV must have a 'name' column (got headers: {headers})."
            )
        if input_col is None:
            raise ValueError(
                f"CSV must have an input column ({', '.join(sorted(_INPUT_COLS))}); "
                f"got headers: {headers}."
            )

        param_cols = [h for h in headers if h != name_col and h != input_col]

        rows: list[BatchRow] = []
        for i, raw_row in enumerate(reader):
            row = {k.strip(): (v.strip() if isinstance(v, str) else v)
                   for k, v in raw_row.items() if k is not None}
            name = row.get(name_col) or f"row_{i+1:03d}"
            input_value = row.get(input_col) or ""
            if not input_value:
                # Allow blank input column to skip the row (with a placeholder)
                rows.append(BatchRow(
                    row_index=i, name=name,
                    input_kind=input_col.lower(),
                    input_value="",
                    params={},
                ))
                continue
            params: dict[str, Any] = {}
            for k in param_cols:
                raw = row.get(k, "")
                if raw == "" or raw is None:
                    continue
                value = _parse_param_value(k.lower(), raw)
                if value is not None:
                    params[k.lower()] = value
            rows.append(BatchRow(
                row_index=i,
                name=name,
                input_kind=input_col.lower(),
                input_value=input_value,
                params=params,
            ))
        return rows


def _run_single_row(
    row: BatchRow,
    *,
    base_dir: Path,
    task_id: str,
    software: str,
    os_target: str | None,
    base_params: dict[str, Any],
    preopt: str,
) -> BatchRowResult:
    """Run one row, catch any error so the batch keeps going."""
    if not row.input_value:
        return BatchRowResult(row=row, success=False, error="empty input value")

    sub_dir = base_dir / _slugify(row.name)
    # Merge: CLI defaults < per-row CSV params (row.params take precedence).
    merged_params = {**base_params, **row.params}

    try:
        kwargs: dict[str, Any] = dict(
            task_id=task_id,
            smiles=None,
            molecule=None,
            out_dir=sub_dir,
            software=software,
            os_target=os_target,
            params=merged_params,
            preopt=preopt,
            reaction_smiles=None,
        )
        if row.input_kind == "smiles":
            kwargs["smiles"] = row.input_value
        elif row.input_kind == "reaction":
            kwargs["reaction_smiles"] = row.input_value
        else:
            from easydft import structure_io
            loader = {
                "xyz": structure_io.load_xyz,
                "from_output": structure_io.load_from_dft_output,
                "mol_file": structure_io.load_mol_sdf,
            }[row.input_kind]
            kwargs["molecule"] = loader(row.input_value)

        result: JobResult = run_job(**kwargs)
        return BatchRowResult(row=row, success=True, out_dir=result.out_dir)
    except Exception as e:
        return BatchRowResult(
            row=row, success=False,
            error=f"{type(e).__name__}: {e}",
        )


def _write_index_csv(out_dir: Path, results: list[BatchRowResult]) -> Path:
    index_path = out_dir / "index.csv"
    with open(index_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["row_index", "name", "input_kind", "input_value",
                         "success", "out_dir", "error"])
        for r in results:
            writer.writerow([
                r.row.row_index,
                r.row.name,
                r.row.input_kind,
                r.row.input_value,
                int(r.success),
                str(r.out_dir) if r.out_dir else "",
                r.error or "",
            ])
    return index_path


def run_batch(
    rows: Iterable[BatchRow],
    *,
    out_dir: Path | str,
    task_id: str,
    software: str = "gaussian",
    os_target: str | None = None,
    params: dict[str, Any] | None = None,
    preopt: str = "auto",
    progress_callback=None,
) -> BatchReport:
    """Run a batch of rows. Returns a report. `progress_callback(i, total, row)`
    is called before each row (so a GUI can update a progress bar)."""
    base_dir = Path(out_dir)
    base_dir.mkdir(parents=True, exist_ok=True)
    base_params = dict(params or {})

    rows_list = list(rows)
    results: list[BatchRowResult] = []
    for i, row in enumerate(rows_list):
        if progress_callback is not None:
            progress_callback(i, len(rows_list), row)
        res = _run_single_row(
            row,
            base_dir=base_dir,
            task_id=task_id,
            software=software,
            os_target=os_target,
            base_params=base_params,
            preopt=preopt,
        )
        results.append(res)
        if res.success:
            print(f"  [batch] {i+1}/{len(rows_list)} {row.name}: OK → {res.out_dir}",
                  file=sys.stderr)
        else:
            print(f"  [batch] {i+1}/{len(rows_list)} {row.name}: FAILED — {res.error}",
                  file=sys.stderr)

    index_csv = _write_index_csv(base_dir, results)
    n_success = sum(1 for r in results if r.success)
    return BatchReport(
        rows=results,
        out_dir=base_dir,
        n_success=n_success,
        n_failure=len(results) - n_success,
        index_csv=index_csv,
    )


def parse_smiles_list(text: str, input_kind: str = "smiles") -> list[BatchRow]:
    """Parse a plain-text SMILES list — one per line, optional `name<TAB>smiles`."""
    rows: list[BatchRow] = []
    for i, line in enumerate(text.splitlines()):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if "\t" in line:
            name, smi = line.split("\t", 1)
        elif " " in line and line.count(" ") <= 3:
            # Tolerate space-separated "name smiles" (rare); but ONLY when SMILES
            # itself has no space (which is the standard).
            name, smi = line.split(" ", 1)
        else:
            name = f"mol_{i+1:03d}"
            smi = line
        rows.append(BatchRow(
            row_index=i,
            name=name.strip(),
            input_kind=input_kind,
            input_value=smi.strip(),
            params={},
        ))
    return rows
