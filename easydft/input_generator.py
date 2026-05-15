"""Render Jinja templates → Gaussian/ORCA input files, submit scripts, README.

This is the layer that knows about Jinja but doesn't know about RDKit or DFT.
It just takes structured params + a coord block and produces text files.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from jinja2 import Environment, PackageLoader, StrictUndefined

from easydft import __version__
from easydft.functional import resolve_extra, resolve_functional
from easydft.os_utils import submit_script_name, write_text
from easydft.rdkit_module import Molecule3D
from easydft.solvent import get_solvent
from easydft.task_router import TaskSpec


_VALID_SOFTWARE = ("gaussian", "orca")


def _build_env() -> Environment:
    return Environment(
        loader=PackageLoader("easydft", "templates"),
        undefined=StrictUndefined,
        keep_trailing_newline=True,
        trim_blocks=False,
        lstrip_blocks=False,
    )


_ENV = _build_env()


def input_filename(software: str) -> str:
    return "gaussian_input.gjf" if software == "gaussian" else "orca_input.inp"


def output_filename(software: str) -> str:
    return "gaussian_output.log" if software == "gaussian" else "orca_output.out"


def _resolve_solvent_keywords(params: dict[str, Any]) -> dict[str, str | None]:
    """Pull `solvent` out of params and expand into per-software keywords."""
    solvent_name = params.get("solvent")
    entry = get_solvent(solvent_name)
    return {
        "solvent_canonical": entry.canonical if entry else None,
        "solvent_gaussian": entry.gaussian if entry else None,
        "solvent_orca": entry.orca if entry else None,
        "solvent_xtb": entry.xtb if entry else None,
    }


def render_input(
    task: TaskSpec,
    software: str,
    molecule: Molecule3D,
    params: dict[str, Any],
) -> str:
    if software not in _VALID_SOFTWARE:
        raise ValueError(
            f"Unknown software {software!r}. Must be one of {_VALID_SOFTWARE}."
        )
    template_path = f"{software}/{task.task_id}.j2"
    template = _ENV.get_template(template_path)

    context = {**task.default_params, **params}
    # Capture extras (e.g. dispersion keywords) before translating the
    # functional name so registry lookup still works.
    raw_functional = context.get("functional")
    if raw_functional is not None:
        context["extra_method"] = resolve_extra(raw_functional, software)
    else:
        context["extra_method"] = ""
    if "functional" in context and context["functional"] is not None:
        context["functional"] = resolve_functional(context["functional"], software)
    # Open-shell handling: when mult > 1 we must use unrestricted Kohn-Sham.
    # Gaussian convention: prepend 'U' to the functional name (B3LYP → UB3LYP).
    # ORCA convention: add '! UKS' to the route keywords.
    mult = int(context.get("mult", 1) or 1)
    if mult > 1 and context.get("functional"):
        fn = str(context["functional"])
        if software == "gaussian" and not fn.upper().startswith("U"):
            context["functional"] = "U" + fn
        elif software == "orca" and not fn.upper().startswith("UKS"):
            context["functional"] = "UKS " + fn
    context.update(_resolve_solvent_keywords(params))
    context["coord_block"] = molecule.coord_block()
    return template.render(**context)


def render_submit_script(
    os_target: str,
    software: str,
    in_name: str,
    out_name: str,
) -> str:
    template_name = (
        "submit/windows.bat.j2" if os_target == "windows" else "submit/linux.sh.j2"
    )
    template = _ENV.get_template(template_name)
    return template.render(
        software=software,
        input_filename=in_name,
        output_filename=out_name,
    )


def render_readme(
    task: TaskSpec,
    software: str,
    os_target: str,
    molecule: Molecule3D,
    params: dict[str, Any],
    in_name: str,
    out_name: str,
    submit_name: str,
    preopt_method: str,
) -> str:
    template = _ENV.get_template("readme.txt.j2")
    merged = {**task.default_params, **params}
    solvent_kw = _resolve_solvent_keywords(params)
    return template.render(
        task_id=task.task_id,
        task_name_zh=task.name_zh,
        smiles=molecule.smiles_input,
        software=software,
        os_target=os_target,
        functional=merged["functional"],
        basis=merged["basis"],
        charge=merged["charge"],
        mult=merged["mult"],
        solvent=solvent_kw["solvent_canonical"] or "gas (无溶剂)",
        preopt_method=preopt_method,
        input_filename=in_name,
        output_filename=out_name,
        submit_script_name=submit_name,
        version=__version__,
    )


def write_job_folder(
    out_dir: Path,
    task: TaskSpec,
    software: str,
    os_target: str,
    molecule: Molecule3D,
    params: dict[str, Any],
    preopt_method: str = "rdkit",
) -> dict[str, Path]:
    """Render everything and dump the full job folder.

    Returns a dict of {logical_name: written_path}.
    `preopt_method` is logged in the README so the user knows how the starting
    geometry was prepared ('rdkit' / 'xtb' / 'xtb (water)' etc.).
    """
    out_dir.mkdir(parents=True, exist_ok=True)

    in_name = input_filename(software)
    out_name = output_filename(software)
    submit_name = submit_script_name(os_target)

    paths: dict[str, Path] = {}

    xyz_path = out_dir / "molecule.xyz"
    from easydft.rdkit_module import write_xyz
    write_xyz(molecule, xyz_path, os_target)
    paths["xyz"] = xyz_path

    input_text = render_input(task, software, molecule, params)
    input_path = out_dir / in_name
    write_text(input_path, input_text, os_target)
    paths["input"] = input_path

    submit_text = render_submit_script(os_target, software, in_name, out_name)
    submit_path = out_dir / submit_name
    write_text(submit_path, submit_text, os_target)
    paths["submit"] = submit_path

    readme_text = render_readme(
        task, software, os_target, molecule, params,
        in_name, out_name, submit_name, preopt_method,
    )
    readme_path = out_dir / "README.txt"
    write_text(readme_path, readme_text, os_target)
    paths["readme"] = readme_path

    return paths
