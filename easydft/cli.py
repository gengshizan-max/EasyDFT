"""Command-line entry point for EasyDFT."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from easydft import __version__
from easydft.os_utils import VALID_OS_TARGETS, detect_host_os
from easydft.solvent import GAS_PHASE, SOLVENT_REGISTRY, list_solvents
from easydft.task_router import TASK_REGISTRY, headline_tasks, other_tasks
from easydft.workflow_engine import run_job
from easydft.xtb_module import get_xtb_version, xtb_available


PREOPT_CHOICES = ("auto", "xtb", "rdkit", "none")


def _solvent_choices() -> list[str]:
    return sorted(list(SOLVENT_REGISTRY.keys()) + [GAS_PHASE])


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="easydft",
        description=(
            "EasyDFT — From SMILES to a Gaussian/ORCA input you can actually run."
        ),
    )
    parser.add_argument("--version", action="version", version=f"EasyDFT {__version__}")

    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="Generate a DFT job folder from a SMILES.")
    p_run.add_argument(
        "--task", required=True, choices=sorted(TASK_REGISTRY.keys()),
        help="Which DFT task to set up.",
    )
    p_run.add_argument(
        "--smiles", default=None,
        help="Input SMILES (one of --smiles/--xyz/--from-output/--mol-file is required).",
    )
    p_run.add_argument(
        "--xyz", default=None,
        help="Path to a .xyz file (use an already-built geometry instead of SMILES).",
    )
    p_run.add_argument(
        "--from-output", dest="from_output", default=None,
        help=(
            "Path to a Gaussian (.log) or ORCA (.out) output file. EasyDFT will "
            "extract the final optimised geometry. Lets you chain calculations: "
            "opt → NMR/TD/IRC on the optimised structure."
        ),
    )
    p_run.add_argument(
        "--mol-file", dest="mol_file", default=None,
        help="Path to a .mol or .sdf file (must contain 3D coordinates).",
    )
    p_run.add_argument(
        "--reaction", default=None,
        help=(
            "Reaction SMILES (for --task ts only). Example: "
            "'[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]'. If not atom-mapped, "
            "EasyDFT will try to auto-map via RXNMapper (pip install rxnmapper)."
        ),
    )
    p_run.add_argument(
        "--n-frames", dest="n_frames", type=int, default=11,
        help="(ts task) Number of interpolation frames along the reaction path. Default 11.",
    )
    p_run.add_argument(
        "--no-auto-map", dest="auto_map", action="store_false", default=True,
        help="(ts task) Don't try RXNMapper auto-mapping; require atom-mapped reaction SMILES.",
    )
    p_run.add_argument("--out", required=True, help="Output directory.")
    p_run.add_argument(
        "--software", default="gaussian", choices=("gaussian", "orca"),
        help="Which DFT package to target (default: gaussian).",
    )
    p_run.add_argument(
        "--os", dest="os_target", default=None, choices=VALID_OS_TARGETS,
        help=(
            "Target operating system for output files (line endings + submit script). "
            f"Default: auto-detect ({detect_host_os()} on this machine)."
        ),
    )
    p_run.add_argument(
        "--preopt", default="auto", choices=PREOPT_CHOICES,
        help=(
            "How to prepare the initial geometry. "
            "'auto' (default): use xTB if available, otherwise RDKit force-field. "
            "'xtb': require xTB and fail if missing. "
            "'rdkit': only force-field. 'none': raw embedded coords."
        ),
    )
    p_run.add_argument(
        "--solvent", default=None,
        help=(
            "Implicit-solvent model. Pick from: " + ", ".join(_solvent_choices()) +
            ". Default: gas phase (no solvent)."
        ),
    )
    p_run.add_argument("--functional", default=None, help="DFT functional (default per task, usually B3LYP).")
    p_run.add_argument("--basis", default=None, help="Basis set (default per task, usually def2-SVP).")
    p_run.add_argument("--charge", type=int, default=None, help="Net molecular charge.")
    p_run.add_argument("--mult", type=int, default=None, help="Spin multiplicity.")
    p_run.add_argument("--nproc", type=int, default=None, help="Number of parallel procs.")
    p_run.add_argument("--mem", default=None, help="Memory (e.g. '4GB' for Gaussian).")

    p_run.add_argument(
        "--n-states", dest="n_states", type=int, default=None,
        help="(TD task) Number of excited states to compute. Default 10.",
    )
    p_run.add_argument(
        "--scan-bond", dest="scan_bond", default=None,
        help=(
            "(scan task) Bond scan spec: 'i j step nsteps'. "
            "i,j = 1-indexed atom numbers; step = Å per step (can be negative); "
            "nsteps = number of points. Example: --scan-bond '1 2 0.1 20'."
        ),
    )
    p_run.set_defaults(func=_cmd_run)

    p_list = sub.add_parser("list-tasks", help="List all available DFT tasks.")
    p_list.set_defaults(func=_cmd_list_tasks)

    p_solv = sub.add_parser("list-solvents", help="List supported solvents.")
    p_solv.set_defaults(func=_cmd_list_solvents)

    p_env = sub.add_parser(
        "check-env",
        help="Check which external tools (xtb, etc.) are installed and visible.",
    )
    p_env.set_defaults(func=_cmd_check_env)

    p_analyze = sub.add_parser(
        "analyze",
        help="Inspect a Gaussian/ORCA output file: convergence, freqs, spectra.",
    )
    p_analyze.add_argument("output_path", help="Path to a Gaussian .log or ORCA .out file.")
    p_analyze.add_argument(
        "--plot", choices=("none", "ir", "uv-vis", "both"), default="none",
        help="If set, also save a PNG spectrum next to the output file.",
    )
    p_analyze.add_argument(
        "--out", default=None,
        help="Where to write the spectrum PNG (default: alongside the input file).",
    )
    p_analyze.set_defaults(func=_cmd_analyze)

    p_batch = sub.add_parser(
        "batch",
        help="Run the same task on a list of molecules (from a CSV file).",
    )
    p_batch.add_argument(
        "--csv", required=True,
        help=(
            "Path to a CSV with columns: name + one of (smiles/reaction/xyz/"
            "from_output/mol_file) + optional per-row overrides (charge, mult, "
            "functional, basis, solvent, n_states, ...)."
        ),
    )
    p_batch.add_argument(
        "--task", required=True, choices=sorted(TASK_REGISTRY.keys()),
        help="Which DFT task to run for every row.",
    )
    p_batch.add_argument(
        "--software", default="gaussian", choices=("gaussian", "orca"),
    )
    p_batch.add_argument(
        "--os", dest="os_target", default=None, choices=VALID_OS_TARGETS,
    )
    p_batch.add_argument("--out", required=True, help="Top-level output directory.")
    p_batch.add_argument(
        "--solvent", default=None,
        help="Default solvent for all rows (rows can override).",
    )
    p_batch.add_argument(
        "--preopt", default="auto", choices=PREOPT_CHOICES,
    )
    p_batch.set_defaults(func=_cmd_batch)

    p_gui = sub.add_parser(
        "gui",
        help="Launch the EasyDFT web GUI in your default browser (Streamlit).",
    )
    p_gui.add_argument(
        "--port", type=int, default=8501,
        help="Port to serve the GUI on (default 8501).",
    )
    p_gui.set_defaults(func=_cmd_gui)

    return parser


def _cmd_run(args: argparse.Namespace) -> int:
    params: dict[str, object] = {}
    if args.functional is not None:
        params["functional"] = args.functional
    if args.basis is not None:
        params["basis"] = args.basis
    if args.charge is not None:
        params["charge"] = args.charge
    if args.mult is not None:
        params["mult"] = args.mult
    if args.nproc is not None:
        params["nproc"] = args.nproc
    if args.mem is not None:
        params["mem"] = args.mem
    if args.solvent is not None:
        params["solvent"] = args.solvent
    if args.n_states is not None:
        params["n_states"] = args.n_states

    # Pre-build molecule if user passed a file (XYZ / Gaussian.log / ORCA.out / MOL/SDF)
    molecule = None
    file_sources = [
        ("xyz file",  args.xyz,         "structure_io.load_xyz"),
        ("DFT output", args.from_output, "structure_io.load_from_dft_output"),
        ("MOL/SDF",   args.mol_file,    "structure_io.load_mol_sdf"),
    ]
    provided = [(label, path) for label, path, _ in file_sources if path]
    if len(provided) > 1:
        names = ", ".join(label for label, _ in provided)
        raise SystemExit(f"Only one input source allowed at a time; got: {names}.")
    if provided:
        from easydft import structure_io
        label, path = provided[0]
        try:
            if args.xyz:
                molecule = structure_io.load_xyz(args.xyz)
            elif args.from_output:
                molecule = structure_io.load_from_dft_output(args.from_output)
            elif args.mol_file:
                molecule = structure_io.load_mol_sdf(args.mol_file)
            print(f"  [info] loaded structure from {label}: {molecule.n_atoms} atoms")
        except (ValueError, FileNotFoundError) as e:
            raise SystemExit(f"Failed to load structure from {label}: {e}") from None
    if args.scan_bond is not None:
        parts = args.scan_bond.split()
        if len(parts) != 4:
            raise SystemExit(
                f"--scan-bond expects 4 space-separated values 'i j step nsteps', "
                f"got: {args.scan_bond!r}"
            )
        try:
            params["scan_atom_i"] = int(parts[0])
            params["scan_atom_j"] = int(parts[1])
            params["scan_step"] = float(parts[2])
            params["scan_nsteps"] = int(parts[3])
        except ValueError as e:
            raise SystemExit(f"Invalid --scan-bond format: {e}") from None

    result = run_job(
        task_id=args.task,
        smiles=args.smiles,
        out_dir=Path(args.out),
        software=args.software,
        os_target=args.os_target,
        params=params,
        preopt=args.preopt,
        reaction_smiles=args.reaction,
        n_frames=args.n_frames,
        auto_map=args.auto_map,
        molecule=molecule,
    )

    print(f"OK. Job folder written to: {result.out_dir}")
    print(f"  task         : {result.task_id}")
    print(f"  software     : {result.software}")
    print(f"  os target    : {result.os_target}")
    print(f"  preopt       : {result.preopt_method}")
    if result.xtb_energy is not None:
        print(f"  xtb energy   : {result.xtb_energy} Eh")
    if result.mapped_reaction is not None:
        mr = result.mapped_reaction
        tag = "auto-mapped" if mr.was_auto_mapped else "user-provided"
        print(f"  reaction     : {mr.rxn_smiles} ({tag})")
    if result.ts_guess is not None:
        ts = result.ts_guess
        print(f"  TS guess     : frame {ts.frame_index}/{ts.n_frames - 1} via {ts.method}")
    print(f"  files        :")
    for name, path in result.files.items():
        print(f"    - {name:7s} {path}")
    return 0


def _cmd_list_tasks(_args: argparse.Namespace) -> int:
    print("Headline tasks (most common):")
    for t in headline_tasks():
        print(f"  {t.task_id:10s}  {t.name_zh}  —  {t.description_zh}")
    print()
    print("Other tasks:")
    for t in other_tasks():
        print(f"  {t.task_id:10s}  {t.name_zh}  —  {t.description_zh}")
    return 0


def _cmd_list_solvents(_args: argparse.Namespace) -> int:
    print("Supported solvents (use the leftmost name as --solvent value):")
    for s in list_solvents():
        print(f"  {s.canonical:14s}  {s.display}")
    print(f"  {GAS_PHASE:14s}  气相 / Gas phase (no solvent, default)")
    return 0


def _cmd_check_env(_args: argparse.Namespace) -> int:
    print(f"EasyDFT v{__version__}")
    print(f"Host OS                   : {detect_host_os()}")
    print()
    print("External tools:")
    if xtb_available():
        version = get_xtb_version() or "(version unknown)"
        print(f"  xtb                     : OK    [{version}]")
    else:
        print("  xtb                     : NOT FOUND on PATH")
        print("    Install: https://github.com/grimme-lab/xtb/releases")
        print("    Windows: extract zip, add bin/ to PATH, restart shell.")
    print()
    print("Note: EasyDFT does not invoke Gaussian or ORCA directly — it only")
    print("generates input files. You can use EasyDFT without them installed;")
    print("you only need them when you actually want to run the calculation.")
    return 0


def _cmd_batch(args: argparse.Namespace) -> int:
    from easydft.batch import parse_csv, run_batch

    rows = parse_csv(Path(args.csv))
    print(f"Loaded {len(rows)} row(s) from {args.csv}")

    base_params: dict[str, object] = {}
    if args.solvent is not None:
        base_params["solvent"] = args.solvent

    report = run_batch(
        rows,
        out_dir=Path(args.out),
        task_id=args.task,
        software=args.software,
        os_target=args.os_target,
        params=base_params,
        preopt=args.preopt,
    )
    print()
    print(f"Batch finished: {report.n_success} succeeded, {report.n_failure} failed.")
    print(f"  Summary CSV: {report.index_csv}")
    if report.n_failure > 0:
        print()
        print("  Failures:")
        for r in report.rows:
            if not r.success:
                print(f"    {r.row.name}: {r.error}")
    return 0 if report.n_failure == 0 else 1


def _cmd_analyze(args: argparse.Namespace) -> int:
    from easydft.output_parser import summarise_output

    path = Path(args.output_path)
    if not path.exists():
        raise SystemExit(f"File not found: {path}")

    summary = summarise_output(path)
    print(f"=== {path.name} ===")
    print(f"  Program           : {summary.program}")
    print(f"  Atoms             : {summary.n_atoms}")
    print(f"  Geometry steps    : {summary.n_geometry_steps}")
    if summary.geometry_converged is not None:
        print(f"  Opt converged     : {summary.geometry_converged}")
    if summary.scf_converged is not None:
        print(f"  SCF converged     : {summary.scf_converged}")
    if summary.final_energy_hartree is not None:
        print(f"  Final E (Hartree) : {summary.final_energy_hartree:.6f}")
    if summary.frequencies:
        print(f"  Vibrational modes : {len(summary.frequencies)}")
        print(f"  Imaginary freqs   : {summary.n_imaginary_freqs}")
        if summary.imaginary_frequencies:
            print(f"  Imag values (cm⁻¹): {', '.join(f'{f:.1f}' for f in summary.imaginary_frequencies)}")
        if summary.looks_like_minimum:
            print(f"  ✓ Looks like a minimum (0 imaginary frequencies).")
        elif summary.looks_like_ts:
            print(f"  ✓ Looks like a transition state (1 imaginary frequency).")
    if summary.homo_energy_ev is not None:
        spin_tag = " (alpha)" if summary.is_unrestricted else ""
        print(f"  HOMO{spin_tag:8s}      : {summary.homo_energy_ev:.3f} eV")
        if summary.lumo_energy_ev is not None:
            print(f"  LUMO{spin_tag:8s}      : {summary.lumo_energy_ev:.3f} eV")
            print(f"  HOMO-LUMO Gap     : {summary.homo_lumo_gap_ev:.3f} eV")
        if summary.is_unrestricted and summary.homo_beta_ev is not None:
            print(f"  HOMO (beta)       : {summary.homo_beta_ev:.3f} eV")
            if summary.lumo_beta_ev is not None:
                print(f"  LUMO (beta)       : {summary.lumo_beta_ev:.3f} eV")
    if summary.zpve_hartree is not None or summary.free_energy_hartree is not None:
        print(f"  Thermochemistry (Hartree):")
        if summary.zpve_hartree is not None:
            print(f"    ZPVE            : {summary.zpve_hartree:.6f}")
        if summary.enthalpy_hartree is not None:
            print(f"    H (298K)        : {summary.enthalpy_hartree:.6f}")
        if summary.free_energy_hartree is not None:
            print(f"    G (298K)        : {summary.free_energy_hartree:.6f}")
    if summary.nmr_shieldings:
        print(f"  NMR shieldings    : {len(summary.nmr_shieldings)} atoms")
        for s in summary.nmr_shieldings[:10]:
            print(f"    atom {s.atom_idx:>3d} ({s.element:>2s}): σ = {s.isotropic_shielding:.2f} ppm")
        if len(summary.nmr_shieldings) > 10:
            print(f"    ... ({len(summary.nmr_shieldings) - 10} more)")
    if summary.excited_states_ev:
        print(f"  Excited states    : {len(summary.excited_states_ev)}")
        for i, (e, f) in enumerate(zip(summary.excited_states_ev,
                                       summary.oscillator_strengths)):
            print(f"    S{i+1}: {e:.3f} eV  ({1240/e:.1f} nm)  f={f:.4f}")
    if summary.warnings:
        print()
        print("  Warnings:")
        for w in summary.warnings:
            print(f"    - {w}")

    if args.plot in ("ir", "both"):
        from easydft.spectra import plot_ir
        out_png = Path(args.out) if args.out else path.with_suffix(".ir.png")
        plot_ir(path, out_png=out_png)
        print(f"  IR spectrum     → {out_png}")
    if args.plot in ("uv-vis", "both"):
        from easydft.spectra import plot_uv_vis
        out_png = Path(args.out) if args.out else path.with_suffix(".uvvis.png")
        plot_uv_vis(path, out_png=out_png)
        print(f"  UV-Vis spectrum → {out_png}")
    return 0


def _cmd_gui(args: argparse.Namespace) -> int:
    try:
        from streamlit.web.cli import main as streamlit_main
    except ImportError:
        print(
            "Streamlit is not installed. Run `pip install streamlit py3Dmol` first.",
            file=sys.stderr,
        )
        return 1
    import os
    gui_path = Path(__file__).parent / "gui.py"
    sys.argv = [
        "streamlit", "run", str(gui_path),
        "--server.port", str(args.port),
        "--browser.gatherUsageStats", "false",
    ]
    os.environ.setdefault("STREAMLIT_BROWSER_GATHER_USAGE_STATS", "false")
    return streamlit_main()


def _force_utf8_stdio() -> None:
    """On Windows the default console codepage is GBK/CP936, which mangles
    Chinese characters in our CLI output. Force UTF-8 on stdout/stderr."""
    for stream_name in ("stdout", "stderr"):
        stream = getattr(sys, stream_name, None)
        if stream is None:
            continue
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError):
            pass


def main(argv: list[str] | None = None) -> int:
    _force_utf8_stdio()
    parser = _build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
