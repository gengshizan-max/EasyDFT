"""Spectra plotting from DFT outputs.

Takes a frequency / TD-DFT output (Gaussian or ORCA) and produces a PNG of
the corresponding spectrum with Lorentzian / Gaussian broadening applied
to the discrete stick-spectrum that DFT codes produce.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Optional

import matplotlib

matplotlib.use("Agg")  # we never need an interactive backend
import matplotlib.pyplot as plt
import numpy as np

from easydft.output_parser import summarise_output


def _lorentzian(grid: np.ndarray, centre: float, intensity: float, hwhm: float) -> np.ndarray:
    """Lorentzian line shape, peak height = intensity at x = centre."""
    return intensity * (hwhm**2 / ((grid - centre) ** 2 + hwhm**2))


def _gaussian(grid: np.ndarray, centre: float, intensity: float, sigma: float) -> np.ndarray:
    return intensity * np.exp(-((grid - centre) ** 2) / (2 * sigma**2))


# ----------------------------------------------------------------------------
# IR
# ----------------------------------------------------------------------------


def build_ir_spectrum(
    frequencies: Iterable[float],
    ir_intensities: Iterable[float],
    *,
    xmin: float = 400.0,
    xmax: float = 4000.0,
    npoints: int = 2000,
    hwhm: float = 8.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Broaden a stick spectrum into a continuous curve.

    Returns (wavenumbers, absorbance). Imaginary modes (freq < 0) are skipped.
    """
    grid = np.linspace(xmin, xmax, npoints)
    spec = np.zeros_like(grid)
    for f, intensity in zip(frequencies, ir_intensities):
        if f <= 0:
            continue
        spec += _lorentzian(grid, f, intensity, hwhm)
    return grid, spec


def plot_ir(
    path: Path,
    *,
    out_png: Path,
    hwhm: float = 8.0,
) -> Path:
    """Generate an IR plot PNG from a Gaussian/ORCA freq output."""
    summary = summarise_output(path)
    if not summary.frequencies:
        raise ValueError(
            f"No vibrational frequencies found in {path}. Was this a `freq` job?"
        )
    if not summary.ir_intensities:
        raise ValueError(
            f"Frequencies found but no IR intensities in {path}."
        )

    grid, spec = build_ir_spectrum(
        summary.frequencies, summary.ir_intensities, hwhm=hwhm
    )

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(grid, spec, color="#0b6e4f", linewidth=1.4)
    ax.invert_xaxis()  # IR convention: high wavenumber on the left
    ax.set_xlabel("Wavenumber / cm$^{-1}$")
    ax.set_ylabel("IR intensity (km mol$^{-1}$)")
    ax.set_title(f"IR spectrum — {Path(path).name}")

    # Annotate imaginary frequencies
    imags = summary.imaginary_frequencies
    if imags:
        text = "Imaginary modes: " + ", ".join(f"{f:.0f}" for f in imags)
        ax.text(0.02, 0.95, text, transform=ax.transAxes,
                fontsize=9, color="#b00020", verticalalignment="top")

    out_png = Path(out_png)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=120)
    plt.close(fig)
    return out_png


# ----------------------------------------------------------------------------
# UV-Vis from TD-DFT
# ----------------------------------------------------------------------------


def build_uvvis_spectrum(
    excitation_energies_ev: Iterable[float],
    oscillator_strengths: Iterable[float],
    *,
    xmin_nm: float = 150.0,
    xmax_nm: float = 800.0,
    npoints: int = 2000,
    sigma_ev: float = 0.3,
) -> tuple[np.ndarray, np.ndarray]:
    """Build a UV-Vis spectrum from TD-DFT roots.

    Returns (wavelength_nm, absorbance). The x-grid is in nanometres but
    broadening is applied in eV (which is more physical, since vibronic
    line widths scale with energy not wavelength).
    """
    # Build the spectrum in eV first, then transform x-axis to nm.
    ev_grid = np.linspace(1240.0 / xmax_nm, 1240.0 / xmin_nm, npoints)
    spec = np.zeros_like(ev_grid)
    for e_ev, f_osc in zip(excitation_energies_ev, oscillator_strengths):
        if e_ev <= 0:
            continue
        spec += _gaussian(ev_grid, e_ev, f_osc, sigma_ev)
    nm = 1240.0 / ev_grid
    # Sort for plot
    order = np.argsort(nm)
    return nm[order], spec[order]


def plot_uv_vis(
    path: Path,
    *,
    out_png: Path,
    sigma_ev: float = 0.3,
) -> Path:
    summary = summarise_output(path)
    if not summary.excited_states_ev:
        raise ValueError(
            f"No TD-DFT excited states found in {path}. Was this a `td` job?"
        )
    if not summary.oscillator_strengths:
        raise ValueError(
            f"Excited states found but no oscillator strengths in {path}."
        )

    nm, spec = build_uvvis_spectrum(
        summary.excited_states_ev, summary.oscillator_strengths, sigma_ev=sigma_ev,
    )

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(nm, spec, color="#3a3a7a", linewidth=1.4)
    ax.set_xlabel("Wavelength / nm")
    ax.set_ylabel("Oscillator strength (arb. broadened)")
    ax.set_title(f"UV-Vis spectrum — {Path(path).name}")

    # Stick plot of the individual roots
    nm_sticks = [1240.0 / e for e in summary.excited_states_ev if e > 0]
    osc_sticks = [
        f for e, f in zip(summary.excited_states_ev, summary.oscillator_strengths) if e > 0
    ]
    ax.vlines(nm_sticks, 0, osc_sticks, color="#b00020", linewidth=0.9, alpha=0.6)

    out_png = Path(out_png)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_png, dpi=120)
    plt.close(fig)
    return out_png
