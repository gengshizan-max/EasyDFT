"""Task registry — central definition of every DFT task EasyDFT supports.

Add a new task = add one entry here + add Gaussian/ORCA Jinja templates under
templates/{gaussian,orca}/<task_id>.j2. Nothing else needs to change.
"""

from dataclasses import dataclass, field
from typing import Any


@dataclass(frozen=True)
class TaskSpec:
    task_id: str
    name_en: str
    name_zh: str
    description_zh: str
    headline: bool
    needs_atom_mapping: bool
    default_params: dict[str, Any] = field(default_factory=dict)


TASK_REGISTRY: dict[str, TaskSpec] = {
    "opt": TaskSpec(
        task_id="opt",
        name_en="Geometry Optimization",
        name_zh="几何优化",
        description_zh="找出分子的稳定结构（能量最低的几何构型）",
        headline=False,
        needs_atom_mapping=False,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-SVP",
            "charge": 0,
            "mult": 1,
        },
    ),
    "sp": TaskSpec(
        task_id="sp",
        name_en="Single Point Energy",
        name_zh="单点能",
        description_zh="在已有几何上算一次能量，不做优化（常用于高级别能量精修）",
        headline=True,
        needs_atom_mapping=False,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-TZVP",
            "charge": 0,
            "mult": 1,
        },
    ),
    "freq": TaskSpec(
        task_id="freq",
        name_en="Frequency",
        name_zh="频率计算",
        description_zh="算振动频率，验证是不是最小点 + 给出热化学量（焓、自由能等）",
        headline=False,
        needs_atom_mapping=False,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-SVP",
            "charge": 0,
            "mult": 1,
        },
    ),
    "opt_freq": TaskSpec(
        task_id="opt_freq",
        name_en="Optimization + Frequency",
        name_zh="优化 + 频率",
        description_zh="先优化几何，再算频率验证。日常用得最多的组合。",
        headline=True,
        needs_atom_mapping=False,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-SVP",
            "charge": 0,
            "mult": 1,
        },
    ),
    "td": TaskSpec(
        task_id="td",
        name_en="TD-DFT (Excited States / UV-Vis)",
        name_zh="TD-DFT (激发态 / 紫外光谱)",
        description_zh="算激发态能量和振子强度，用来预测 UV-Vis 吸收光谱。",
        headline=True,
        needs_atom_mapping=False,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-SVP",
            "charge": 0,
            "mult": 1,
            "n_states": 10,
        },
    ),
    "nmr": TaskSpec(
        task_id="nmr",
        name_en="NMR Chemical Shift",
        name_zh="NMR 化学位移",
        description_zh="算核磁屏蔽张量，用来预测 ¹H / ¹³C 化学位移。",
        headline=True,
        needs_atom_mapping=False,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-TZVP",
            "charge": 0,
            "mult": 1,
        },
    ),
    "scan": TaskSpec(
        task_id="scan",
        name_en="Relaxed PES Scan (bond)",
        name_zh="势能面扫描 (键长)",
        description_zh="沿一根键拉伸，每步松弛优化其它坐标，画出能量曲线。",
        headline=False,
        needs_atom_mapping=False,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-SVP",
            "charge": 0,
            "mult": 1,
            # scan params filled in by CLI / workflow_engine
            "scan_atom_i": None,
            "scan_atom_j": None,
            "scan_step": 0.1,
            "scan_nsteps": 20,
        },
    ),
    "ts": TaskSpec(
        task_id="ts",
        name_en="Transition State Search",
        name_zh="过渡态搜索 (TS)",
        description_zh="从反应物 + 产物 SMILES 出发，找一个 TS 初猜，给 Gaussian/ORCA 做 OptTS。",
        headline=True,
        needs_atom_mapping=True,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-SVP",
            "charge": 0,
            "mult": 1,
        },
    ),
    "irc": TaskSpec(
        task_id="irc",
        name_en="Intrinsic Reaction Coordinate",
        name_zh="IRC 反应路径追踪",
        description_zh="从 TS 结构沿固有反应坐标追踪到反应物 / 产物，验证 TS。",
        headline=False,
        needs_atom_mapping=False,
        default_params={
            "functional": "B3LYP",
            "basis": "def2-SVP",
            "charge": 0,
            "mult": 1,
            "irc_maxpoints": 30,
        },
    ),
}


def get_task(task_id: str) -> TaskSpec:
    if task_id not in TASK_REGISTRY:
        available = ", ".join(sorted(TASK_REGISTRY.keys()))
        raise ValueError(
            f"Unknown task '{task_id}'. Available tasks: {available}"
        )
    return TASK_REGISTRY[task_id]


def list_tasks() -> list[TaskSpec]:
    return list(TASK_REGISTRY.values())


def headline_tasks() -> list[TaskSpec]:
    return [t for t in TASK_REGISTRY.values() if t.headline]


def other_tasks() -> list[TaskSpec]:
    return [t for t in TASK_REGISTRY.values() if not t.headline]
