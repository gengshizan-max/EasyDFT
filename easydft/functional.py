"""Functional registry — friendly name → software-specific keyword.

Same idea as solvent.py: user picks a friendly name like 'M06-2X' and we
translate to whatever Gaussian / ORCA actually want to see in the input
file. For names not in the registry we pass through unchanged so custom
inputs still work (e.g. user writes 'B3LYP-D3(BJ)' or 'r2SCAN').
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class FunctionalEntry:
    canonical: str
    display: str
    description_zh: str
    gaussian: str
    orca: str
    # Extra route-line keywords (e.g. dispersion). Gaussian and ORCA have
    # very different syntax, so we store both. Empty string = nothing extra.
    gaussian_extra: str = ""   # appended to the # line, e.g. "EmpiricalDispersion=GD3BJ"
    orca_extra: str = ""       # added to the `!` line, e.g. "D3BJ"


# 7 most common functionals for organic chemistry.
# Note Gaussian uses different keywords for several of these (M062X, PBE1PBE,
# wB97XD, TPSSTPSS), which is a frequent beginner pitfall.
FUNCTIONAL_REGISTRY: dict[str, FunctionalEntry] = {
    e.canonical: e
    for e in [
        FunctionalEntry(
            "B3LYP", "B3LYP",
            "经典杂化泛函，有机分子默认起点",
            "B3LYP", "B3LYP",
        ),
        FunctionalEntry(
            "M06-2X", "M06-2X",
            "Truhlar 组，热化学和动力学常用",
            "M062X", "M06-2X",
        ),
        FunctionalEntry(
            "PBE0", "PBE0",
            "流行的杂化泛函，固态 & 有机皆可",
            "PBE1PBE", "PBE0",
        ),
        FunctionalEntry(
            "CAM-B3LYP", "CAM-B3LYP",
            "范围分离杂化，TD-DFT / 激发态推荐",
            "CAM-B3LYP", "CAM-B3LYP",
        ),
        FunctionalEntry(
            "ωB97X-D", "ωB97X-D",
            "范围分离 + 色散校正，动力学常用",
            "wB97XD", "wB97X-D3",
        ),
        FunctionalEntry(
            "TPSS", "TPSS",
            "meta-GGA，比 GGA 准一档但不带 HF 交换",
            "TPSSTPSS", "TPSS",
        ),
        FunctionalEntry(
            "HF", "HF (Hartree-Fock)",
            "不带相关能的最便宜方法，常作 baseline",
            "HF", "HF",
        ),
        # Dispersion-corrected variants — essential for modern DFT
        FunctionalEntry(
            "B3LYP-D3(BJ)", "B3LYP + D3(BJ)",
            "B3LYP 加 Grimme D3 色散校正（Becke-Johnson），有机分子默认升级版",
            "B3LYP", "B3LYP",
            gaussian_extra="EmpiricalDispersion=GD3BJ",
            orca_extra="D3BJ",
        ),
        FunctionalEntry(
            "PBE0-D3(BJ)", "PBE0 + D3(BJ)",
            "PBE0 加 D3 色散校正",
            "PBE1PBE", "PBE0",
            gaussian_extra="EmpiricalDispersion=GD3BJ",
            orca_extra="D3BJ",
        ),
        FunctionalEntry(
            "TPSS-D3(BJ)", "TPSS + D3(BJ)",
            "TPSS 加 D3 色散校正",
            "TPSSTPSS", "TPSS",
            gaussian_extra="EmpiricalDispersion=GD3BJ",
            orca_extra="D3BJ",
        ),
    ]
}


def resolve_functional(name: str, software: str) -> str:
    """Translate a friendly functional name to the software's canonical keyword.

    If `name` is not in the registry, return it unchanged — this lets users
    pass arbitrary custom strings (e.g. 'B3LYP EmpiricalDispersion=GD3BJ',
    'r2SCAN-3c') through without us having to know about them.
    """
    if name in FUNCTIONAL_REGISTRY:
        entry = FUNCTIONAL_REGISTRY[name]
        if software == "gaussian":
            return entry.gaussian
        if software == "orca":
            return entry.orca
        raise ValueError(f"Unknown software {software!r}.")
    return name


def resolve_extra(name: str, software: str) -> str:
    """Extra route-line keyword(s) for this functional + software.

    Returns the empty string if the functional has no extras OR if the
    functional isn't in our registry (custom inputs pass through with no extras).
    """
    if name in FUNCTIONAL_REGISTRY:
        entry = FUNCTIONAL_REGISTRY[name]
        if software == "gaussian":
            return entry.gaussian_extra
        if software == "orca":
            return entry.orca_extra
        raise ValueError(f"Unknown software {software!r}.")
    return ""


def list_functionals() -> list[FunctionalEntry]:
    return list(FUNCTIONAL_REGISTRY.values())


# Basis-set presets. Basis names are generally portable between Gaussian
# and ORCA (both accept def2-*, cc-*, 6-31G(d), etc.), so no per-software
# translation is needed — these are just hints for the GUI dropdown.
BASIS_PRESETS: list[tuple[str, str]] = [
    ("def2-SVP",       "默认，小分子优化够用"),
    ("def2-TZVP",      "单点能 / NMR 推荐"),
    ("def2-TZVPP",     "比 TZVP 更准一档"),
    ("def2-QZVPP",     "大基组，benchmark 用"),
    ("6-31G(d)",       "经典 Pople 基组，老论文常见"),
    ("6-31+G(d,p)",    "带 diffuse + polarization，阴离子 OK"),
    ("6-311+G(d,p)",   "更大的 Pople 基组"),
    ("cc-pVDZ",        "Dunning correlation-consistent"),
    ("cc-pVTZ",        "比 cc-pVDZ 准一档"),
    ("aug-cc-pVTZ",    "带 augmentation，弱键 / 阴离子推荐"),
]
