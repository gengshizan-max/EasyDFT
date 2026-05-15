"""Structured summary of a Gaussian / ORCA output file.

Wraps cclib to give EasyDFT users (and the GUI) a high-level
"did this calculation succeed, and what came out of it?" report.
Returns a plain dataclass — no LLM needed.

Heuristics covered:
  - geometry convergence (was `Stationary point found` reached?)
  - frequency analysis (count of imaginary frequencies — should be 0 for a
    minimum, exactly 1 for a transition state)
  - excited-state info (for TD-DFT)
  - final total energy
  - SCF convergence flag
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

import cclib


@dataclass
class NMRShield:
    atom_idx: int            # 0-indexed in the output
    element: str
    isotropic_shielding: float  # σ in ppm


@dataclass
class CalculationSummary:
    program: str                          # e.g. "Gaussian", "ORCA"
    source_file: Path
    n_atoms: int
    n_geometry_steps: int                 # how many geometry frames in output
    geometry_converged: Optional[bool]    # None = unknown / not applicable
    scf_converged: Optional[bool]
    final_energy_hartree: Optional[float]
    frequencies: list[float] = field(default_factory=list)  # cm^-1
    ir_intensities: list[float] = field(default_factory=list)  # km/mol
    n_imaginary_freqs: Optional[int] = None
    excited_states_ev: list[float] = field(default_factory=list)
    oscillator_strengths: list[float] = field(default_factory=list)
    # Orbital energies (eV)
    homo_energy_ev: Optional[float] = None
    lumo_energy_ev: Optional[float] = None
    homo_lumo_gap_ev: Optional[float] = None
    is_unrestricted: bool = False
    homo_beta_ev: Optional[float] = None  # only for unrestricted
    lumo_beta_ev: Optional[float] = None
    # NMR (σ in ppm), one entry per atom that has shielding data
    nmr_shieldings: list[NMRShield] = field(default_factory=list)
    # Thermochemistry (Hartree)
    zpve_hartree: Optional[float] = None         # zero-point vibrational energy
    enthalpy_hartree: Optional[float] = None
    free_energy_hartree: Optional[float] = None
    warnings: list[str] = field(default_factory=list)

    @property
    def imaginary_frequencies(self) -> list[float]:
        return [f for f in self.frequencies if f < 0.0]

    @property
    def looks_like_minimum(self) -> bool:
        return self.n_imaginary_freqs == 0

    @property
    def looks_like_ts(self) -> bool:
        return self.n_imaginary_freqs == 1


def summarise_output(path: Union[str, Path]) -> CalculationSummary:
    p = Path(path)
    try:
        data = cclib.io.ccread(str(p))
    except Exception as e:
        raise ValueError(f"cclib failed to parse {p}: {e}") from None

    if data is None:
        raise ValueError(f"cclib returned no data from {p}.")

    program = getattr(data, "metadata", {}).get("package", "unknown")

    warnings: list[str] = []
    geometry_converged: Optional[bool] = None
    if hasattr(data, "optdone"):
        geometry_converged = bool(data.optdone)
        if not geometry_converged:
            warnings.append("Geometry optimisation did NOT report convergence.")

    scf_converged: Optional[bool] = None
    if hasattr(data, "metadata") and "success" in data.metadata:
        scf_converged = bool(data.metadata["success"])
    if scf_converged is False:
        warnings.append("SCF did NOT converge.")

    final_energy = None
    if hasattr(data, "scfenergies") and len(data.scfenergies) > 0:
        # cclib stores SCF energies in eV; convert to Hartree.
        final_energy = float(data.scfenergies[-1]) / 27.211386245988

    n_atoms = int(getattr(data, "natom", 0)) or (
        len(data.atomnos) if hasattr(data, "atomnos") else 0
    )
    n_steps = (
        len(data.atomcoords) if getattr(data, "atomcoords", None) is not None else 0
    )

    freqs: list[float] = []
    ir_int: list[float] = []
    n_imag = None
    if hasattr(data, "vibfreqs") and data.vibfreqs is not None:
        freqs = [float(f) for f in data.vibfreqs]
        n_imag = sum(1 for f in freqs if f < 0.0)
        if hasattr(data, "vibirs") and data.vibirs is not None:
            ir_int = [float(i) for i in data.vibirs]

    excited_states: list[float] = []
    oscillators: list[float] = []
    if hasattr(data, "etenergies") and data.etenergies is not None:
        # cclib gives excitation energies in cm^-1 — convert to eV.
        excited_states = [float(e) / 8065.544 for e in data.etenergies]
        if hasattr(data, "etoscs") and data.etoscs is not None:
            oscillators = [float(o) for o in data.etoscs]

    if n_imag is not None:
        if n_imag == 1:
            warnings.append(
                "Found 1 imaginary frequency — correct for a transition state, "
                "wrong for a minimum."
            )
        elif n_imag > 1:
            warnings.append(
                f"Found {n_imag} imaginary frequencies — neither a minimum "
                "nor a clean TS. Re-optimise with tighter convergence."
            )

    # HOMO/LUMO orbital energies (cclib stores moenergies in eV)
    homo_energy = lumo_energy = gap = None
    homo_beta = lumo_beta = None
    is_unres = False
    mo_energies = getattr(data, "moenergies", None)
    homos = getattr(data, "homos", None)
    if mo_energies is not None and homos is not None and len(homos) > 0:
        is_unres = len(homos) > 1
        # alpha spin (or restricted)
        alpha = mo_energies[0]
        i_a = int(homos[0])
        if 0 <= i_a < len(alpha):
            homo_energy = float(alpha[i_a])
            if i_a + 1 < len(alpha):
                lumo_energy = float(alpha[i_a + 1])
                gap = lumo_energy - homo_energy
        if is_unres and len(mo_energies) > 1:
            beta = mo_energies[1]
            i_b = int(homos[1])
            if 0 <= i_b < len(beta):
                homo_beta = float(beta[i_b])
                if i_b + 1 < len(beta):
                    lumo_beta = float(beta[i_b + 1])

    # NMR shielding tensors
    nmr_list: list[NMRShield] = []
    nmr_tensors = getattr(data, "nmrtensors", None)
    if nmr_tensors:
        atomnos = getattr(data, "atomnos", None)
        from rdkit.Chem import GetPeriodicTable
        _PT = GetPeriodicTable()
        for atom_idx, tensor_info in nmr_tensors.items():
            if isinstance(tensor_info, dict) and "isotropic" in tensor_info:
                iso = float(tensor_info["isotropic"])
            else:
                continue
            element = (_PT.GetElementSymbol(int(atomnos[atom_idx]))
                       if atomnos is not None else "?")
            nmr_list.append(NMRShield(
                atom_idx=int(atom_idx),
                element=element,
                isotropic_shielding=iso,
            ))

    # Thermochemistry (cclib gives Hartree where present)
    zpve = getattr(data, "zpve", None)
    if zpve is not None:
        zpve = float(zpve)
    enthalpy = getattr(data, "enthalpy", None)
    if enthalpy is not None:
        enthalpy = float(enthalpy)
    free_energy = getattr(data, "freeenergy", None)
    if free_energy is not None:
        free_energy = float(free_energy)

    return CalculationSummary(
        program=program,
        source_file=p,
        n_atoms=n_atoms,
        n_geometry_steps=n_steps,
        geometry_converged=geometry_converged,
        scf_converged=scf_converged,
        final_energy_hartree=final_energy,
        frequencies=freqs,
        ir_intensities=ir_int,
        n_imaginary_freqs=n_imag,
        excited_states_ev=excited_states,
        oscillator_strengths=oscillators,
        homo_energy_ev=homo_energy,
        lumo_energy_ev=lumo_energy,
        homo_lumo_gap_ev=gap,
        is_unrestricted=is_unres,
        homo_beta_ev=homo_beta,
        lumo_beta_ev=lumo_beta,
        nmr_shieldings=nmr_list,
        zpve_hartree=zpve,
        enthalpy_hartree=enthalpy,
        free_energy_hartree=free_energy,
        warnings=warnings,
    )
