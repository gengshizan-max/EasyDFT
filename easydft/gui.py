"""EasyDFT — Streamlit GUI.

Launch:
    streamlit run easydft/gui.py
or:
    python -m easydft gui

Stage 4 MVP: live preview uses RDKit-only force-field geometry (fast). The
generated input file embeds that geometry as-is. xTB pre-optimisation is not
performed in the GUI for the MVP — users who want xTB-quality starting
geometry should use the CLI:
    python -m easydft run --task ... --preopt xtb ...
"""

from __future__ import annotations

import io
import zipfile

import py3Dmol
import streamlit as st
from streamlit.components.v1 import html

import tempfile

try:
    from streamlit_ketcher import st_ketcher
    _KETCHER_AVAILABLE = True
except Exception:  # pragma: no cover
    _KETCHER_AVAILABLE = False

from easydft import __version__
from easydft.atom_mapper import is_atom_mapped, rxnmapper_available
from easydft.batch import BatchRow, parse_csv, parse_smiles_list, run_batch
from easydft.functional import BASIS_PRESETS, FUNCTIONAL_REGISTRY, list_functionals
from easydft.input_generator import (
    input_filename,
    output_filename,
    render_input,
    render_readme,
    render_submit_script,
)
from easydft.os_utils import newline_for, submit_script_name
from easydft.output_parser import summarise_output
from easydft.rdkit_module import Molecule3D, smiles_to_3d
from easydft.reaction_module import linear_interpolate, parse_reaction
from easydft.solvent import GAS_PHASE, SOLVENT_REGISTRY
from easydft.structure_io import (
    load_from_dft_output,
    load_mol_sdf,
    load_xyz,
)
from easydft.task_router import TASK_REGISTRY, TaskSpec, headline_tasks, other_tasks
from easydft.ts_module import locate_ts_guess
from easydft.workflow_engine import prepare_scan_params
from easydft.xtb_module import xtb_available


CUSTOM_LABEL = "自定义..."


# ---------------------------------------------------------------------------
# Cached helpers
# ---------------------------------------------------------------------------


@st.cache_data(show_spinner=False)
def _smiles_to_3d_cached(smiles: str) -> Molecule3D:
    return smiles_to_3d(smiles)


# ---------------------------------------------------------------------------
# 3D viewer
# ---------------------------------------------------------------------------


def _render_3d_view(xyz_str: str, height: int = 360) -> None:
    viewer = py3Dmol.view(width=600, height=height)
    viewer.addModel(xyz_str, "xyz")
    viewer.setStyle({}, {"stick": {"radius": 0.12},
                         "sphere": {"scale": 0.28}})
    viewer.zoomTo()
    viewer.setBackgroundColor("0xf6f6f6")
    html(viewer._make_html(), height=height + 20)


# ---------------------------------------------------------------------------
# Sidebar — collects all user inputs into one params dict
# ---------------------------------------------------------------------------


def _task_label(t: TaskSpec) -> str:
    star = "⭐ " if t.headline else "   "
    return f"{star}{t.name_zh}"


def _pick_functional(default_value: str) -> str:
    """Sidebar picker: dropdown of preset functionals + 自定义 escape hatch."""
    entries = list_functionals()
    canonical_names = [e.canonical for e in entries]
    options = canonical_names + [CUSTOM_LABEL]

    def _label(name: str) -> str:
        if name == CUSTOM_LABEL:
            return name
        entry = FUNCTIONAL_REGISTRY[name]
        return f"{entry.display}  —  {entry.description_zh}"

    if default_value in canonical_names:
        default_idx = canonical_names.index(default_value)
    else:
        default_idx = len(options) - 1  # custom

    choice = st.sidebar.selectbox(
        "泛函", options, index=default_idx, format_func=_label,
        help="选择一个预设泛函；选 '自定义...' 可以手写任意 Gaussian/ORCA 关键字。",
    )
    if choice == CUSTOM_LABEL:
        return st.sidebar.text_input(
            "自定义泛函关键字",
            value="" if default_value in canonical_names else default_value,
            help=(
                "直接填写 Gaussian 或 ORCA 接受的关键字字符串。注意 Gaussian 和 "
                "ORCA 写法不同 —— 例如 M06-2X 在 Gaussian 是 M062X、ORCA 是 M06-2X。"
            ),
        ) or default_value
    return choice


def _pick_basis(default_value: str) -> str:
    """Sidebar picker: dropdown of preset basis sets + 自定义 escape hatch."""
    canonical_names = [name for name, _hint in BASIS_PRESETS]
    options = canonical_names + [CUSTOM_LABEL]
    hint_map = {name: hint for name, hint in BASIS_PRESETS}

    def _label(name: str) -> str:
        if name == CUSTOM_LABEL:
            return name
        return f"{name}  —  {hint_map[name]}"

    if default_value in canonical_names:
        default_idx = canonical_names.index(default_value)
    else:
        default_idx = len(options) - 1

    choice = st.sidebar.selectbox(
        "基组", options, index=default_idx, format_func=_label,
        help="选择一个预设基组；def2-* 系列 Gaussian / ORCA 都识别。",
    )
    if choice == CUSTOM_LABEL:
        return st.sidebar.text_input(
            "自定义基组",
            value="" if default_value in canonical_names else default_value,
        ) or default_value
    return choice


def _build_sidebar() -> tuple[TaskSpec, dict, str, str, str]:
    """Returns (task, params, software, os_target, preopt_choice).

    The returned `params` dict carries internal flags `__smiles__`,
    `__reaction_smiles__`, `__upload_kind__`, `__upload__` that the main
    function pops before passing params on to render_input.
    """
    upload_kind: str | None = None
    uploaded_file = None
    source: str = "smiles"

    st.sidebar.markdown("### 1. 任务选择")
    headline = headline_tasks()
    others = other_tasks()
    ordered_tasks: list[TaskSpec] = headline + others
    task_ids = [t.task_id for t in ordered_tasks]
    label_map = {t.task_id: _task_label(t) for t in ordered_tasks}
    default_idx = task_ids.index("opt_freq") if "opt_freq" in task_ids else 0
    task_id = st.sidebar.radio(
        "选哪个任务（⭐ = 常用）",
        options=task_ids,
        format_func=lambda tid: label_map[tid],
        index=default_idx,
    )
    task = TASK_REGISTRY[task_id]
    st.sidebar.caption(task.description_zh)

    # ----- task-specific input section -----
    st.sidebar.markdown("### 2. 分子输入")
    smiles: str | None = None
    reaction_smiles: str | None = None
    if task_id == "ts":
        reaction_smiles = st.sidebar.text_area(
            "反应 SMILES（必须含 '>>'）",
            value="[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]",
            height=80,
            help=(
                "反应物 SMILES >> 产物 SMILES。每个重原子最好都带 atom map (:n) "
                "标注；没装 RXNMapper 的话必须自己写。"
            ),
        )
        if reaction_smiles:
            if is_atom_mapped(reaction_smiles):
                st.sidebar.success("✔ 检测到 atom mapping（手写）")
            elif rxnmapper_available():
                st.sidebar.info("ℹ 未带 mapping — 将用 RXNMapper 自动推断")
            else:
                st.sidebar.error(
                    "✗ 未带 mapping，且 RXNMapper 未安装。请：(a) 自己加 [:n] 标注，"
                    "或 (b) 在终端运行 `pip install rxnmapper` 后重启 GUI。"
                )
    else:
        source_options = ["smiles"]
        if _KETCHER_AVAILABLE:
            source_options.append("draw")
        source_options += ["xyz", "from_output", "mol_sdf"]
        source = st.sidebar.radio(
            "输入方式",
            options=source_options,
            index=0,
            horizontal=False,
            format_func=lambda s: {
                "smiles":      "SMILES (输入字符串)",
                "draw":        "✏️ 画分子 (Ketcher 编辑器)",
                "xyz":         "上传 .xyz 文件",
                "from_output": "上传 Gaussian .log / ORCA .out（接续上一步）",
                "mol_sdf":     "上传 .mol / .sdf 文件",
            }[s],
        )
        if source == "smiles":
            smiles = st.sidebar.text_input(
                "SMILES",
                value="CCO",
                help="例如：CCO (乙醇), c1ccccc1 (苯), CC(=O)C (丙酮)",
            )
        elif source == "draw":
            st.sidebar.caption("👉 在主区域用 Ketcher 编辑器画分子，画完后这里会自动同步 SMILES。")
            # The actual ketcher widget renders in the MAIN area (it's too wide
            # for the sidebar). We stash a key for the main area to read.
            params_drawn_smiles = st.session_state.get("ketcher_smiles", "CCO")
            smiles = params_drawn_smiles
            st.sidebar.code(smiles, language="text")
        elif source == "xyz":
            upload_kind = "xyz"
            uploaded_file = st.sidebar.file_uploader(
                "上传 .xyz 文件",
                type=["xyz"],
                help="标准 XYZ 格式：第 1 行原子数，第 2 行注释，之后每行 '元素 x y z'。",
            )
        elif source == "from_output":
            upload_kind = "from_output"
            uploaded_file = st.sidebar.file_uploader(
                "上传 Gaussian / ORCA 输出文件",
                type=["log", "out", "gout", "txt"],
                help=(
                    "EasyDFT 会用 cclib 解析、提取最终的优化几何，作为下一步计算的起点。"
                    "这是连续做 opt → NMR / TD-DFT / IRC 的标准玩法。"
                ),
            )
        elif source == "mol_sdf":
            upload_kind = "mol_sdf"
            uploaded_file = st.sidebar.file_uploader(
                "上传 .mol / .sdf 文件",
                type=["mol", "sdf"],
                help="必须含 3D 坐标（不是只有 2D 结构图）。",
            )

    col_c, col_m = st.sidebar.columns(2)
    with col_c:
        charge = st.number_input("电荷", value=0, step=1)
    with col_m:
        mult = st.number_input("自旋多重度", value=1, min_value=1, step=1)

    st.sidebar.markdown("### 3. 软件 & 系统")
    software = st.sidebar.radio(
        "DFT 软件", ["gaussian", "orca"],
        horizontal=True,
        format_func=lambda s: "Gaussian" if s == "gaussian" else "ORCA",
    )
    os_target = st.sidebar.radio(
        "目标系统", ["windows", "linux"],
        horizontal=True,
        format_func=lambda s: "Windows" if s == "windows" else "Linux",
    )

    st.sidebar.markdown("### 4. 计算级别")
    functional = _pick_functional(str(task.default_params["functional"]))
    basis = _pick_basis(str(task.default_params["basis"]))

    solvent_choices = [GAS_PHASE] + sorted(SOLVENT_REGISTRY.keys())

    def _solvent_label(s: str) -> str:
        if s == GAS_PHASE:
            return "气相 (无溶剂)"
        return SOLVENT_REGISTRY[s].display

    solvent = st.sidebar.selectbox(
        "溶剂",
        solvent_choices,
        format_func=_solvent_label,
    )

    st.sidebar.markdown("### 5. 预优化")
    if xtb_available():
        st.sidebar.caption("✔️ 检测到 xtb (CLI 可用 --preopt xtb)")
    else:
        st.sidebar.caption("⚠️ 未检测到 xtb；GUI 当前只用 RDKit 力场结构")
    preopt_choice = st.sidebar.selectbox(
        "初始结构来源 (GUI 仅用 RDKit；xTB 请在 CLI 用)",
        ["rdkit"],
        index=0,
    )

    # Task-specific extra fields
    params: dict = {
        "functional": functional.strip() or task.default_params["functional"],
        "basis": basis.strip() or task.default_params["basis"],
        "charge": int(charge),
        "mult": int(mult),
    }
    if solvent != GAS_PHASE:
        params["solvent"] = solvent

    if task_id == "td":
        st.sidebar.markdown("### TD-DFT 参数")
        n_states = st.sidebar.slider(
            "激发态数 (n_states)", 1, 50,
            value=int(task.default_params.get("n_states", 10)),
        )
        params["n_states"] = int(n_states)

    if task_id == "ts":
        st.sidebar.markdown("### TS 路径参数")
        n_frames = st.sidebar.slider(
            "插值帧数 (n_frames)", min_value=3, max_value=31,
            value=11, step=2,
            help="线性插值的总帧数 (含反应物 + 产物)。xtb 装了的话会扫所有帧选最高能量。",
        )
        params["n_frames"] = int(n_frames)

    if task_id == "scan":
        st.sidebar.markdown("### 扫描参数")
        try:
            tmp_mol = _smiles_to_3d_cached(smiles) if smiles else None
            max_atom = tmp_mol.n_atoms if tmp_mol else 100
        except Exception:
            max_atom = 100
        col_si, col_sj = st.sidebar.columns(2)
        with col_si:
            scan_i = st.number_input("起始原子 i (1-indexed)",
                                     min_value=1, max_value=max_atom,
                                     value=1, step=1)
        with col_sj:
            scan_j = st.number_input("结束原子 j (1-indexed)",
                                     min_value=1, max_value=max_atom,
                                     value=min(2, max_atom), step=1)
        scan_step = st.sidebar.number_input(
            "每步 (Å, 可为负)", value=0.1, step=0.05, format="%.3f"
        )
        scan_nsteps = st.sidebar.number_input(
            "步数", value=15, min_value=1, step=1
        )
        params["scan_atom_i"] = int(scan_i)
        params["scan_atom_j"] = int(scan_j)
        params["scan_step"] = float(scan_step)
        params["scan_nsteps"] = int(scan_nsteps)

    params["__smiles__"] = smiles
    params["__reaction_smiles__"] = reaction_smiles
    params["__upload_kind__"] = upload_kind
    params["__upload__"] = uploaded_file
    params["__source__"] = source if task_id != "ts" else "ts"
    return task, params, software, os_target, preopt_choice


# ---------------------------------------------------------------------------
# Main page
# ---------------------------------------------------------------------------


def _normalize_lineendings(text: str, os_target: str) -> str:
    nl = newline_for(os_target)
    return text.replace("\r\n", "\n").replace("\n", nl)


def _load_uploaded_structure(upload_kind: str, uploaded_file) -> Molecule3D | None:
    """Save a Streamlit-uploaded file to a temp path and load via structure_io."""
    if uploaded_file is None:
        return None
    suffix_map = {"xyz": ".xyz", "from_output": ".log", "mol_sdf": ".mol"}
    suffix = suffix_map.get(upload_kind, "")
    with tempfile.NamedTemporaryFile(delete=False, suffix=suffix) as tf:
        tf.write(uploaded_file.getbuffer())
        tmp_path = tf.name
    if upload_kind == "xyz":
        return load_xyz(tmp_path)
    if upload_kind == "from_output":
        return load_from_dft_output(tmp_path)
    if upload_kind == "mol_sdf":
        return load_mol_sdf(tmp_path)
    raise ValueError(f"Unknown upload_kind: {upload_kind!r}")


def _generate_tab() -> None:
    task, params, software, os_target, preopt_choice = _build_sidebar()
    smiles = params.pop("__smiles__")
    reaction_smiles = params.pop("__reaction_smiles__")
    upload_kind = params.pop("__upload_kind__")
    uploaded_file = params.pop("__upload__")
    source = params.pop("__source__", "smiles")
    n_frames = params.pop("n_frames", 11) if task.task_id == "ts" else 11

    # Ketcher drawer in the main area (sidebar is too narrow). Renders only
    # when the user picks the "draw" source in the sidebar.
    if source == "draw" and _KETCHER_AVAILABLE:
        st.subheader("✏️ 画分子")
        starting_smiles = st.session_state.get("ketcher_smiles", "CCO")
        new_smiles = st_ketcher(starting_smiles, height=380, key="ketcher_widget")
        if new_smiles and new_smiles.strip():
            st.session_state["ketcher_smiles"] = new_smiles
            smiles = new_smiles
        st.caption(f"当前 SMILES: `{smiles}`")

    # Build the molecule we'll send to the renderer. For most tasks that's
    # the SMILES → 3D structure. For TS, it's the crude TS guess from
    # linear interpolation across the reaction path.
    if task.task_id == "ts":
        if not reaction_smiles or ">>" not in reaction_smiles:
            st.warning("请在左侧输入反应 SMILES（必须含 `>>`）。")
            st.stop()
        if not is_atom_mapped(reaction_smiles):
            if not rxnmapper_available():
                st.error(
                    "反应 SMILES 没有 atom mapping，且 RXNMapper 未安装。"
                    "请先手写 atom map（在重原子上加 `:1` `:2` ...），"
                    "或者在终端运行 `pip install rxnmapper` 后重启 GUI。"
                )
                st.stop()
        try:
            from easydft.atom_mapper import ensure_atom_mapped
            mapped = ensure_atom_mapped(reaction_smiles, auto=True)
            rs = parse_reaction(mapped.rxn_smiles)
            frames = linear_interpolate(rs.reactant, rs.product, n_frames=n_frames)
            # We don't run xTB in the GUI (Stage 4 MVP choice).
            # Use middle frame as the crude TS guess for preview.
            mol = frames[len(frames) // 2]
            display_smiles = mapped.rxn_smiles
        except Exception as e:
            st.error(f"解析反应失败：{e}")
            st.stop()
    else:
        # Non-TS task: pick source (SMILES typed in OR uploaded file)
        if upload_kind is not None:
            if uploaded_file is None:
                st.info("请在左侧选择并上传一个文件。")
                st.stop()
            try:
                mol = _load_uploaded_structure(upload_kind, uploaded_file)
                display_smiles = f"<from {uploaded_file.name}>"
                st.success(
                    f"✔ 从 {uploaded_file.name} 加载了 {mol.n_atoms} 个原子。"
                    "下一步计算会直接用这个几何，**不再做预优化**。"
                )
            except Exception as e:
                st.error(f"无法加载上传文件：{e}")
                st.stop()
        else:
            if not smiles or not smiles.strip():
                st.warning("请在左侧输入 SMILES。")
                st.stop()
            try:
                mol = _smiles_to_3d_cached(smiles)
                display_smiles = smiles
            except Exception as e:
                st.error(f"无法从 SMILES 生成 3D 结构：{e}")
                st.stop()

    if task.task_id == "scan":
        try:
            params.update(prepare_scan_params(mol, params))
        except ValueError as e:
            st.error(f"扫描参数错误：{e}")
            st.stop()

    try:
        input_text = render_input(task, software, mol, params)
    except Exception as e:
        st.error(f"渲染输入文件失败：{e}")
        st.stop()

    col_left, col_right = st.columns([3, 2])

    with col_left:
        st.subheader("3D 结构预览")
        _render_3d_view(mol.xyz_block(comment=display_smiles))
        if task.task_id == "ts":
            st.caption(
                f"{mol.n_atoms} 原子 · 反应路径线性插值的中间帧（粗略 TS 初猜）。"
                "Gaussian/ORCA 的 OptTS 会把这个初猜优化到真正的鞍点。装了 xtb "
                "的话用 CLI 跑 `easydft run --task ts ...` 会做能量扫描挑最高点，结果更可靠。"
            )
        else:
            st.caption(
                f"{mol.n_atoms} 原子 · 来自 RDKit MMFF/UFF 力场预优化结构。"
                "需要更高质量的初始结构请用 CLI 加 --preopt xtb。"
            )

        st.subheader(f"{software.upper()} 输入文件预览")
        st.code(input_text, language="text")

    with col_right:
        st.subheader("下载")
        in_name = input_filename(software)
        out_name = output_filename(software)
        sub_name = submit_script_name(os_target)

        norm_input = _normalize_lineendings(input_text, os_target)
        norm_xyz = _normalize_lineendings(
            mol.xyz_block(comment=f"EasyDFT: {display_smiles}"), os_target
        )
        submit_text = render_submit_script(os_target, software, in_name, out_name)
        norm_submit = _normalize_lineendings(submit_text, os_target)

        readme_text = render_readme(
            task, software, os_target, mol, params,
            in_name, out_name, sub_name,
            preopt_method=f"{preopt_choice} (GUI 默认)",
        )
        norm_readme = _normalize_lineendings(readme_text, os_target)

        zip_buf = io.BytesIO()
        with zipfile.ZipFile(zip_buf, "w", zipfile.ZIP_DEFLATED) as zf:
            zf.writestr(in_name, norm_input)
            zf.writestr(sub_name, norm_submit)
            zf.writestr("molecule.xyz", norm_xyz)
            zf.writestr("README.txt", norm_readme)

        zip_filename = f"easydft_{task.task_id}_{software}_{os_target}.zip"
        st.download_button(
            label=f"📦 下载完整 job 包 ({zip_filename})",
            data=zip_buf.getvalue(),
            file_name=zip_filename,
            mime="application/zip",
            type="primary",
            use_container_width=True,
        )

        st.markdown("**或者单独下载：**")
        st.download_button(
            f"⬇️ {in_name}",
            data=norm_input,
            file_name=in_name,
            mime="text/plain",
            use_container_width=True,
        )
        st.download_button(
            f"⬇️ {sub_name}",
            data=norm_submit,
            file_name=sub_name,
            mime="text/plain",
            use_container_width=True,
        )
        st.download_button(
            "⬇️ molecule.xyz",
            data=norm_xyz,
            file_name="molecule.xyz",
            mime="text/plain",
            use_container_width=True,
        )

        with st.expander("README 预览（中文说明）"):
            st.text(norm_readme)

        st.markdown("---")
        st.caption(
            "下载后：把 `.gjf` / `.inp` 拖进 Gaussian / ORCA 直接跑；"
            "或在文件夹里运行 submit 脚本。"
        )


# ---------------------------------------------------------------------------
# Analyze tab — upload a Gaussian/ORCA output, see summary + spectra
# ---------------------------------------------------------------------------


def _render_cube_isosurface(xyz_str: str, cube_str: str,
                             isoval: float = 0.02, height: int = 400) -> None:
    """Render an XYZ structure + a cube file as a blue/red isosurface."""
    viewer = py3Dmol.view(width=600, height=height)
    viewer.addModel(xyz_str, "xyz")
    viewer.setStyle({}, {"stick": {"radius": 0.10},
                         "sphere": {"scale": 0.22}})
    viewer.addVolumetricData(cube_str, "cube", {
        "isoval": isoval, "color": "blue", "opacity": 0.80,
    })
    viewer.addVolumetricData(cube_str, "cube", {
        "isoval": -isoval, "color": "red", "opacity": 0.80,
    })
    viewer.zoomTo()
    viewer.setBackgroundColor("0xfafafa")
    html(viewer._make_html(), height=height + 20)


def _analyze_tab() -> None:
    sub_section = st.radio(
        "选择子功能",
        ["summary", "cube"],
        format_func=lambda s: {
            "summary": "📊 输出文件摘要 (.log/.out)",
            "cube":    "🌀 MO / 轨道可视化 (.cube)",
        }[s],
        horizontal=True,
        key="analyze_subsection",
    )
    if sub_section == "cube":
        _cube_view_section()
        return

    st.markdown(
        "上传一个已经跑完的 Gaussian (`.log`) 或 ORCA (`.out`) 输出文件，"
        "EasyDFT 会用 [cclib](https://cclib.github.io) 解析、给出收敛状态、频率、"
        "**HOMO/LUMO 能量**、**NMR 化学位移**、**热化学量**、激发态信息，"
        "以及（可选）IR / UV-Vis 谱图。"
    )


def _cube_view_section() -> None:
    st.markdown(
        "上传 `.cube` 文件（分子轨道、电子密度、ESP 等等）→ 看 3D 等值面。\n\n"
        "**怎么生成 .cube 文件**：\n"
        "- Gaussian：在 input 里加 `pop=full`，跑完后用 cubegen 工具：\n"
        "  ```\n  cubegen 0 MO=Homo molecule.chk homo.cube 80 h\n"
        "  cubegen 0 MO=Lumo molecule.chk lumo.cube 80 h\n  ```\n"
        "- ORCA：在 input 加 `! KeepDens`，跑完后用 orca_plot：\n"
        "  ```\n  orca_plot molecule.gbw -i\n  ```\n  "
        "选项里选 MO → 选 HOMO/LUMO 编号 → 输出 cube 文件。\n\n"
        "上传 XYZ 显示结构 + cube 显示轨道，红蓝双瓣等值面。"
    )

    col_x, col_c = st.columns(2)
    with col_x:
        xyz_up = st.file_uploader("分子结构 (.xyz)", type=["xyz"], key="cube_xyz")
    with col_c:
        cube_up = st.file_uploader("轨道 / 密度 (.cube)", type=["cube", "cub"],
                                    key="cube_cube")

    if xyz_up is None or cube_up is None:
        st.info("上传 XYZ + cube 文件即可看到 3D 等值面。")
        return

    xyz_str = xyz_up.getvalue().decode("utf-8", errors="replace")
    cube_str = cube_up.getvalue().decode("utf-8", errors="replace")

    isoval = st.slider("等值面阈值", 0.005, 0.10, value=0.02, step=0.005,
                       help="较小值 → 更大体积；常见 HOMO/LUMO 用 0.02~0.05。")
    try:
        _render_cube_isosurface(xyz_str, cube_str, isoval=isoval)
        st.caption(
            "🔵 = 波函数正相位 · 🔴 = 负相位。"
            "对 HOMO 来说，颜色边界就是「前沿轨道相位」，是分析反应位点和对称性的依据。"
        )
    except Exception as e:
        st.error(f"渲染 cube 失败：{e}")

    output_file = st.file_uploader(
        "上传 Gaussian / ORCA 输出文件",
        type=["log", "out", "gout", "txt"],
        key="analyze_upload",
    )
    if output_file is None:
        st.info("还没上传 —— 上传一个文件就会看到分析结果。")
        return

    with tempfile.NamedTemporaryFile(delete=False, suffix=".log") as tf:
        tf.write(output_file.getbuffer())
        tmp_path = tf.name

    try:
        summary = summarise_output(tmp_path)
    except Exception as e:
        st.error(f"解析失败：{e}")
        return

    col_a, col_b = st.columns([2, 1])

    with col_a:
        st.subheader("计算摘要")
        col1, col2 = st.columns(2)
        with col1:
            st.metric("软件", summary.program)
            st.metric("原子数", summary.n_atoms)
            st.metric("几何步数", summary.n_geometry_steps)
            if summary.final_energy_hartree is not None:
                st.metric("最终能量 (Hartree)", f"{summary.final_energy_hartree:.6f}")
        with col2:
            if summary.geometry_converged is not None:
                color = "✅" if summary.geometry_converged else "❌"
                st.metric("几何收敛", f"{color} {summary.geometry_converged}")
            if summary.scf_converged is not None:
                color = "✅" if summary.scf_converged else "❌"
                st.metric("SCF 收敛", f"{color} {summary.scf_converged}")
            if summary.n_imaginary_freqs is not None:
                st.metric("虚频数", summary.n_imaginary_freqs)
                if summary.looks_like_minimum:
                    st.success("0 虚频 → 看起来是最小点 ✓")
                elif summary.looks_like_ts:
                    st.info("1 虚频 → 看起来是过渡态 ✓")
                elif summary.n_imaginary_freqs > 1:
                    st.warning(f"{summary.n_imaginary_freqs} 个虚频 → 既不是最小点也不是干净 TS")

        if summary.warnings:
            st.markdown("**警告：**")
            for w in summary.warnings:
                st.warning(w)

        # HOMO/LUMO + Gap
        if summary.homo_energy_ev is not None:
            st.markdown("**轨道能量**")
            cols = st.columns(3)
            with cols[0]:
                st.metric("HOMO (eV)", f"{summary.homo_energy_ev:.3f}")
            with cols[1]:
                if summary.lumo_energy_ev is not None:
                    st.metric("LUMO (eV)", f"{summary.lumo_energy_ev:.3f}")
            with cols[2]:
                if summary.homo_lumo_gap_ev is not None:
                    st.metric("Gap (eV)", f"{summary.homo_lumo_gap_ev:.3f}")
            if summary.is_unrestricted and summary.homo_beta_ev is not None:
                st.caption(
                    f"β 自旋：HOMO = {summary.homo_beta_ev:.3f} eV, "
                    f"LUMO = {summary.lumo_beta_ev:.3f} eV"
                    if summary.lumo_beta_ev is not None
                    else f"β 自旋 HOMO = {summary.homo_beta_ev:.3f} eV"
                )

        # Thermochemistry
        if (summary.zpve_hartree is not None or
                summary.free_energy_hartree is not None or
                summary.enthalpy_hartree is not None):
            st.markdown("**热化学量（Hartree）**")
            thermo_cols = st.columns(3)
            with thermo_cols[0]:
                if summary.zpve_hartree is not None:
                    st.metric("ZPVE", f"{summary.zpve_hartree:.6f}")
            with thermo_cols[1]:
                if summary.enthalpy_hartree is not None:
                    st.metric("H (298K)", f"{summary.enthalpy_hartree:.6f}")
            with thermo_cols[2]:
                if summary.free_energy_hartree is not None:
                    st.metric("G (298K)", f"{summary.free_energy_hartree:.6f}")

        # NMR shielding table
        if summary.nmr_shieldings:
            st.markdown(f"**NMR 屏蔽张量（前 20 个原子）**")
            rows = []
            for s in summary.nmr_shieldings[:20]:
                rows.append({
                    "atom #": s.atom_idx,
                    "element": s.element,
                    "σ_iso (ppm)": f"{s.isotropic_shielding:.2f}",
                })
            st.table(rows)
            if len(summary.nmr_shieldings) > 20:
                st.caption(f"...另有 {len(summary.nmr_shieldings) - 20} 个原子未显示。")
            st.caption(
                "注：σ 是绝对屏蔽张量。要得到化学位移 δ，需减去 TMS 参考的 σ_TMS "
                "（同方法同基组算的）。"
            )

        if summary.excited_states_ev:
            st.markdown("**激发态 (前 10 个)：**")
            rows = []
            for i, (e, f) in enumerate(zip(summary.excited_states_ev[:10],
                                            summary.oscillator_strengths[:10])):
                rows.append({"# State": f"S{i+1}",
                             "E (eV)": f"{e:.3f}",
                             "λ (nm)": f"{1240/e:.1f}",
                             "Oscillator f": f"{f:.4f}"})
            st.table(rows)

    with col_b:
        st.subheader("谱图")
        plot_choice = st.radio(
            "画什么", ["IR", "UV-Vis", "无"],
            horizontal=True,
            key="plot_choice",
        )
        if plot_choice == "IR":
            try:
                from easydft.spectra import plot_ir
                out_png = tmp_path + ".ir.png"
                plot_ir(tmp_path, out_png=out_png)
                st.image(out_png, caption="IR (Lorentzian broadening, HWHM=8 cm⁻¹)")
            except Exception as e:
                st.error(f"画 IR 谱失败：{e}")
        elif plot_choice == "UV-Vis":
            try:
                from easydft.spectra import plot_uv_vis
                out_png = tmp_path + ".uvvis.png"
                plot_uv_vis(tmp_path, out_png=out_png)
                st.image(out_png, caption="UV-Vis (Gaussian broadening, σ=0.3 eV)")
            except Exception as e:
                st.error(f"画 UV-Vis 谱失败：{e}")


# ---------------------------------------------------------------------------
# Batch tab — run the same task on many molecules at once
# ---------------------------------------------------------------------------


def _batch_tab() -> None:
    st.markdown(
        "对一组分子批量产生输入文件。两种输入方式：粘贴 SMILES 列表，或上传 CSV。"
        "失败的行不会影响其他行，所有结果会汇总在 `index.csv` 里。"
    )

    mode = st.radio(
        "输入方式",
        ["paste_list", "upload_csv"],
        format_func=lambda s: "粘贴 SMILES 列表" if s == "paste_list" else "上传 CSV 文件",
        horizontal=True,
        key="batch_mode",
    )

    rows: list[BatchRow] | None = None

    if mode == "paste_list":
        sample = "CCO\nCC(=O)C\nc1ccccc1\nO\nCN"
        text = st.text_area(
            "每行一个 SMILES（可选：用 Tab 分隔，左边写名字，比如 'ethanol<TAB>CCO'）",
            value=sample, height=180,
        )
        if text.strip():
            rows = parse_smiles_list(text)
            st.caption(f"解析到 {len(rows)} 个分子。")
    else:
        uploaded = st.file_uploader(
            "上传 CSV 文件（必须有 `name` 列 + 一个输入列：smiles / reaction / xyz / from_output / mol_file）",
            type=["csv"],
            key="batch_csv",
        )
        if uploaded is not None:
            with tempfile.NamedTemporaryFile(delete=False, suffix=".csv") as tf:
                tf.write(uploaded.getbuffer())
                tmp_csv = tf.name
            try:
                rows = parse_csv(tmp_csv)
                st.caption(f"解析到 {len(rows)} 行。")
                if rows:
                    preview = [
                        {"name": r.name, "input_kind": r.input_kind,
                         "input_value": r.input_value[:60]} for r in rows[:10]
                    ]
                    st.table(preview)
                    if len(rows) > 10:
                        st.caption(f"...另有 {len(rows) - 10} 行未显示。")
            except Exception as e:
                st.error(f"CSV 解析失败：{e}")

    st.markdown("---")
    st.markdown("**共用参数（应用到所有行；CSV 里的每行参数会覆盖这里）**")

    col1, col2 = st.columns(2)
    with col1:
        task_id = st.selectbox(
            "任务",
            options=sorted(TASK_REGISTRY.keys()),
            index=sorted(TASK_REGISTRY.keys()).index("opt_freq"),
            format_func=lambda tid: TASK_REGISTRY[tid].name_zh,
            key="batch_task",
        )
        software = st.radio("DFT 软件", ["gaussian", "orca"],
                            horizontal=True, key="batch_sw")
    with col2:
        os_target = st.radio("目标系统", ["windows", "linux"],
                             horizontal=True, key="batch_os")
        solvent_options = [GAS_PHASE] + sorted(SOLVENT_REGISTRY.keys())
        solvent = st.selectbox(
            "溶剂", solvent_options,
            format_func=lambda s: "气相" if s == GAS_PHASE else SOLVENT_REGISTRY[s].display,
            key="batch_solv",
        )

    if not rows:
        st.info("先在上面提供 SMILES 列表或 CSV 文件。")
        return

    if st.button(f"🚀 处理 {len(rows)} 个分子", type="primary", key="batch_run"):
        params: dict = {}
        if solvent != GAS_PHASE:
            params["solvent"] = solvent

        batch_dir = Path(tempfile.mkdtemp(prefix="easydft_batch_"))
        progress = st.progress(0.0, text="启动批处理...")
        status_lines: list[str] = []

        def _cb(i: int, total: int, row: BatchRow) -> None:
            progress.progress((i + 1) / total, text=f"处理 {row.name} ({i+1}/{total})")

        try:
            report = run_batch(
                rows,
                out_dir=batch_dir,
                task_id=task_id,
                software=software,
                os_target=os_target,
                params=params,
                preopt="auto",
                progress_callback=_cb,
            )
        except Exception as e:
            st.error(f"批处理崩了：{e}")
            return

        progress.empty()
        if report.n_failure == 0:
            st.success(f"✅ 全部 {report.n_success} 个成功！")
        else:
            st.warning(f"⚠️ {report.n_success} 成功 / {report.n_failure} 失败")
            failures = [(r.row.name, r.error) for r in report.rows if not r.success]
            st.table([{"name": n, "error": e} for n, e in failures])

        # Zip everything for download
        zip_buf = io.BytesIO()
        with zipfile.ZipFile(zip_buf, "w", zipfile.ZIP_DEFLATED) as zf:
            for root in batch_dir.rglob("*"):
                if root.is_file():
                    arc = root.relative_to(batch_dir.parent)
                    zf.write(root, arc)

        st.download_button(
            label=f"📦 下载所有 job 包 (zip)",
            data=zip_buf.getvalue(),
            file_name=f"easydft_batch_{task_id}_{software}.zip",
            mime="application/zip",
            type="primary",
            use_container_width=True,
        )

        st.caption(f"详细记录见 `{report.index_csv.relative_to(batch_dir.parent)}`")


# ---------------------------------------------------------------------------
# Top-level main()
# ---------------------------------------------------------------------------


def main() -> None:
    st.set_page_config(page_title="EasyDFT", layout="wide", page_icon="🧪")
    st.title("EasyDFT")
    st.caption(
        f"v{__version__} — From SMILES to a Gaussian/ORCA input you can "
        "actually run."
    )

    tab_generate, tab_analyze, tab_batch = st.tabs(
        ["🛠 生成输入文件", "🔍 分析输出文件", "📋 批量处理"]
    )
    with tab_generate:
        _generate_tab()
    with tab_analyze:
        _analyze_tab()
    with tab_batch:
        _batch_tab()


if __name__ == "__main__":
    main()
