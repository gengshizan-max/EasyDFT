"""Atom mapping for reaction SMILES.

Two modes:
- **Manual**: user provides a reaction SMILES that already has atom maps
  like ``[Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]``. We detect the ``:n``
  tokens and skip auto-mapping.
- **Auto** (optional): if RXNMapper is installed (``pip install rxnmapper``),
  we call it to add atom maps for the user. RXNMapper is an ML model with
  ~95% accuracy on standard organic reactions but pulls in PyTorch as a
  dependency, so we keep it optional.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Optional


# Matches tokens like [Cl-:1], [CH3:2], [C@@H:5] — anything with `:digit]`.
_ATOM_MAP_RE = re.compile(r"\[[^\]]*:\d+\]")


RXNMAPPER_INSTALL_HINT = (
    "RXNMapper not installed. Either:\n"
    "  (a) install it for automatic atom mapping:  pip install rxnmapper\n"
    "      (note: this pulls in ~200 MB of PyTorch/Transformers deps)\n"
    "  (b) provide your reaction SMILES with atom maps written by hand, e.g.\n"
    "      [Cl-:1].[CH3:2][Br:3]>>[Cl:1][CH3:2].[Br-:3]"
)


@dataclass
class MappedReaction:
    rxn_smiles: str         # the (possibly auto-mapped) reaction SMILES
    was_auto_mapped: bool   # True if RXNMapper added the maps; False if user-supplied
    confidence: Optional[float] = None  # RXNMapper confidence, if applicable


def is_atom_mapped(rxn_smiles: str) -> bool:
    """Return True if the SMILES contains any [...:n] atom-map tokens."""
    return bool(_ATOM_MAP_RE.search(rxn_smiles))


def rxnmapper_available() -> bool:
    """Return True if the rxnmapper Python package is importable."""
    try:
        import rxnmapper  # noqa: F401
    except ImportError:
        return False
    return True


def auto_map_reaction(rxn_smiles: str) -> MappedReaction:
    """Call RXNMapper to add atom maps. Raises if rxnmapper is not installed."""
    if not rxnmapper_available():
        raise RuntimeError(RXNMAPPER_INSTALL_HINT)
    from rxnmapper import RXNMapper
    mapper = RXNMapper()
    results = mapper.get_attention_guided_atom_maps([rxn_smiles])
    if not results:
        raise RuntimeError("RXNMapper returned no result.")
    r = results[0]
    return MappedReaction(
        rxn_smiles=r["mapped_rxn"],
        was_auto_mapped=True,
        confidence=r.get("confidence"),
    )


def ensure_atom_mapped(
    rxn_smiles: str,
    auto: bool = True,
) -> MappedReaction:
    """Top-level helper: take any reaction SMILES, return one guaranteed to be mapped.

    If `rxn_smiles` already has atom maps → return it unchanged.
    Else if `auto=True` and rxnmapper is installed → auto-map.
    Else → raise with the install hint.
    """
    if ">>" not in rxn_smiles:
        raise ValueError(
            "Reaction SMILES must contain '>>' separating reactants from products. "
            f"Got: {rxn_smiles!r}"
        )

    if is_atom_mapped(rxn_smiles):
        return MappedReaction(rxn_smiles=rxn_smiles, was_auto_mapped=False)

    if not auto:
        raise ValueError(
            "Reaction SMILES has no atom maps and auto-mapping is disabled. "
            "Either add atom maps manually (e.g. [C:1][O:2]>>...) or call "
            "ensure_atom_mapped(..., auto=True)."
        )

    return auto_map_reaction(rxn_smiles)
