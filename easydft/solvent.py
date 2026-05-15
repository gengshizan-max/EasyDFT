"""Solvent registry — one canonical name → software-specific keyword.

EasyDFT user picks a friendly name like 'water' or 'dcm'. We map it to:
  - Gaussian SMD keyword (used in `scrf=(smd,solvent=X)`)
  - ORCA CPCM keyword (used in `! CPCM(X)`)
  - xTB ALPB keyword (used as `--alpb X` on xtb command line)

All three solvation models (SMD / CPCM / ALPB) are implicit-solvent
continuum models. They differ in detail but give comparable results for
most organic chemistry use cases.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class SolventEntry:
    canonical: str
    display: str
    gaussian: str
    orca: str
    xtb: str


SOLVENT_REGISTRY: dict[str, SolventEntry] = {
    e.canonical: e
    for e in [
        SolventEntry("water",        "水 / Water",              "water",                   "water",        "water"),
        SolventEntry("methanol",     "甲醇 / Methanol",         "methanol",                "methanol",     "methanol"),
        SolventEntry("ethanol",      "乙醇 / Ethanol",          "ethanol",                 "ethanol",      "ethanol"),
        SolventEntry("acetonitrile", "乙腈 / Acetonitrile",     "acetonitrile",            "acetonitrile", "acetonitrile"),
        SolventEntry("dcm",          "二氯甲烷 / DCM",          "dichloromethane",         "ch2cl2",       "ch2cl2"),
        SolventEntry("chloroform",   "氯仿 / Chloroform",       "chloroform",              "chloroform",   "chcl3"),
        SolventEntry("toluene",      "甲苯 / Toluene",          "toluene",                 "toluene",      "toluene"),
        SolventEntry("dmso",         "DMSO",                    "dimethylsulfoxide",       "dmso",         "dmso"),
        SolventEntry("thf",          "四氢呋喃 / THF",          "tetrahydrofuran",         "thf",          "thf"),
        SolventEntry("benzene",      "苯 / Benzene",            "benzene",                 "benzene",      "benzene"),
        SolventEntry("acetone",      "丙酮 / Acetone",          "acetone",                 "acetone",      "acetone"),
        SolventEntry("hexane",       "正己烷 / n-Hexane",       "n-hexane",                "n-hexane",     "n-hexane"),
    ]
}

GAS_PHASE = "gas"


def is_gas_phase(name: str | None) -> bool:
    return name is None or name.lower() == GAS_PHASE


def get_solvent(name: str | None) -> SolventEntry | None:
    """None / 'gas' → None (gas phase). Otherwise look up canonical entry."""
    if is_gas_phase(name):
        return None
    key = name.lower()
    if key not in SOLVENT_REGISTRY:
        available = ", ".join(sorted(SOLVENT_REGISTRY.keys()) + [GAS_PHASE])
        raise ValueError(
            f"Unknown solvent '{name}'. Available: {available}"
        )
    return SOLVENT_REGISTRY[key]


def list_solvents() -> list[SolventEntry]:
    return list(SOLVENT_REGISTRY.values())
