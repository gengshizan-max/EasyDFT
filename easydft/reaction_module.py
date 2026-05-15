"""Reaction parsing + simple linear interpolation between reactant and product.

Pipeline:
  1. Take an atom-mapped reaction SMILES `R1.R2>>P1.P2`.
  2. Build 3D structures for the combined reactant complex and product complex.
  3. Reorder product atoms so atom[i] in product corresponds to the same
     mapped atom as atom[i] in reactant (heavy atoms by map number; hydrogens
     by parent heavy atom).
  4. Linearly interpolate Cartesian coordinates over N frames.

Limitations (be honest with users):
  - Linear interpolation can produce physically unreasonable intermediate
    geometries — atoms may pass through each other. The resulting "TS guess"
    is a starting point, NOT a finished TS. Always refine with Gaussian/ORCA's
    OptTS keyword in the actual DFT calculation.
  - For bimolecular reactions, RDKit places fragments at random positions in
    space. The interpolation may stretch unphysically. For best results, use
    xTB pre-optimisation (`--preopt xtb`) of reactant and product separately
    after they've been placed reasonably close.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import AllChem

from easydft.rdkit_module import Molecule3D


@dataclass
class ReactionStructures:
    reactant: Molecule3D
    product: Molecule3D                # atoms reordered to match reactant
    rxn_smiles: str
    n_atoms: int


def _embed_and_optimise(mol: Chem.Mol, seed: int = 42) -> None:
    """In-place 3D embedding + force-field optimisation. Falls back if embed fails."""
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    result = AllChem.EmbedMolecule(mol, params)
    if result != 0:
        params.useRandomCoords = True
        for attempt in range(10):
            params.randomSeed = seed + attempt
            result = AllChem.EmbedMolecule(mol, params)
            if result == 0:
                break
        else:
            raise RuntimeError("RDKit could not embed reactant/product in 3D.")
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=500)


def _heavy_atom_map_to_idx(mol: Chem.Mol) -> dict[int, int]:
    out: dict[int, int] = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        n = atom.GetAtomMapNum()
        if n > 0:
            out[n] = atom.GetIdx()
    return out


def _hydrogens_by_parent_map(mol: Chem.Mol) -> dict[int, list[int]]:
    """For each heavy-atom map number, list of H atom indices bonded to it."""
    out: dict[int, list[int]] = defaultdict(list)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 1:
            continue
        for nbr in atom.GetNeighbors():
            pmap = nbr.GetAtomMapNum()
            if pmap > 0:
                out[pmap].append(atom.GetIdx())
                break
    return out


def _build_reactant_to_product_map(
    reactant: Chem.Mol, product: Chem.Mol
) -> list[int]:
    """Return new_order such that product.atom[new_order[i]] matches reactant.atom[i]."""
    p_heavy = _heavy_atom_map_to_idx(product)

    r_to_p: dict[int, int] = {}

    for atom in reactant.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        m = atom.GetAtomMapNum()
        if m == 0:
            raise ValueError(
                f"Reactant heavy atom {atom.GetSymbol()} (idx {atom.GetIdx()}) "
                "has no atom-map number. All heavy atoms must be mapped."
            )
        if m not in p_heavy:
            raise ValueError(
                f"Atom map number {m} exists in reactant but not product. "
                "Check your reaction SMILES."
            )
        r_to_p[atom.GetIdx()] = p_heavy[m]

    r_h = _hydrogens_by_parent_map(reactant)
    p_h = _hydrogens_by_parent_map(product)

    for parent_map, r_h_list in r_h.items():
        p_h_list = p_h.get(parent_map, [])
        if len(p_h_list) != len(r_h_list):
            raise ValueError(
                f"H-atom count mismatch on heavy atom map {parent_map}: "
                f"{len(r_h_list)} in reactant vs {len(p_h_list)} in product. "
                "Reactions that add or remove H atoms must use explicit H "
                "and full atom-mapping including hydrogens."
            )
        for r_h_idx, p_h_idx in zip(r_h_list, p_h_list):
            r_to_p[r_h_idx] = p_h_idx

    new_order: list[int] = []
    for i in range(reactant.GetNumAtoms()):
        if i not in r_to_p:
            raise ValueError(
                f"Could not map reactant atom idx {i} to any product atom."
            )
        new_order.append(r_to_p[i])
    return new_order


def _mol_to_molecule3d(mol: Chem.Mol, smiles_label: str) -> Molecule3D:
    conf = mol.GetConformer()
    elements = [a.GetSymbol() for a in mol.GetAtoms()]
    coords = []
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        coords.append((p.x, p.y, p.z))
    return Molecule3D(
        elements=elements,
        coords=coords,
        smiles_input=smiles_label,
        n_atoms=mol.GetNumAtoms(),
    )


def parse_reaction(rxn_smiles: str) -> ReactionStructures:
    """Parse an atom-mapped reaction SMILES → 3D reactant + product (matched order)."""
    if ">>" not in rxn_smiles:
        raise ValueError(f"Reaction SMILES must contain '>>'. Got: {rxn_smiles!r}")
    r_smi, p_smi = rxn_smiles.split(">>", 1)

    reactant = Chem.MolFromSmiles(r_smi)
    if reactant is None:
        raise ValueError(f"RDKit could not parse reactant SMILES: {r_smi!r}")
    product = Chem.MolFromSmiles(p_smi)
    if product is None:
        raise ValueError(f"RDKit could not parse product SMILES: {p_smi!r}")

    reactant = Chem.AddHs(reactant)
    product = Chem.AddHs(product)

    if reactant.GetNumAtoms() != product.GetNumAtoms():
        raise ValueError(
            f"Reactant has {reactant.GetNumAtoms()} atoms but product has "
            f"{product.GetNumAtoms()}. Reactions must be balanced "
            "(same atom count on both sides)."
        )

    _embed_and_optimise(reactant, seed=42)
    _embed_and_optimise(product, seed=42)

    new_order = _build_reactant_to_product_map(reactant, product)
    product_reordered = Chem.RenumberAtoms(product, new_order)

    r_mol3d = _mol_to_molecule3d(reactant, f"reactant of {rxn_smiles}")
    p_mol3d = _mol_to_molecule3d(product_reordered, f"product of {rxn_smiles}")

    if r_mol3d.elements != p_mol3d.elements:
        raise ValueError(
            "After atom-map reordering, reactant and product element sequences "
            "still differ. Check your atom mapping.\n"
            f"reactant: {r_mol3d.elements}\nproduct : {p_mol3d.elements}"
        )

    return ReactionStructures(
        reactant=r_mol3d,
        product=p_mol3d,
        rxn_smiles=rxn_smiles,
        n_atoms=r_mol3d.n_atoms,
    )


def linear_interpolate(
    reactant: Molecule3D, product: Molecule3D, n_frames: int = 11
) -> list[Molecule3D]:
    """Return n_frames Molecule3D objects linearly interpolated from reactant to product.

    Frame 0 is the reactant; frame n_frames-1 is the product; the rest are
    evenly spaced. n_frames must be >= 3 so we get at least one intermediate.
    """
    if n_frames < 3:
        raise ValueError("n_frames must be >= 3 (reactant + middle + product).")
    if reactant.elements != product.elements:
        raise ValueError("Reactant and product element sequences must match before interpolation.")
    if reactant.n_atoms != product.n_atoms:
        raise ValueError("Reactant and product atom counts must match.")

    frames: list[Molecule3D] = []
    for k in range(n_frames):
        t = k / (n_frames - 1)
        coords = [
            (
                (1 - t) * rx + t * px,
                (1 - t) * ry + t * py,
                (1 - t) * rz + t * pz,
            )
            for (rx, ry, rz), (px, py, pz) in zip(reactant.coords, product.coords)
        ]
        frames.append(
            Molecule3D(
                elements=list(reactant.elements),
                coords=coords,
                smiles_input=f"frame {k}/{n_frames - 1} of {reactant.smiles_input}",
                n_atoms=reactant.n_atoms,
            )
        )
    return frames
