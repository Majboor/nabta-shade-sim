"""Slat-density sweep: 15:00 loop shaded fraction vs density, both solstices.

Sweeps slat density (slat width / pitch) from 10% to 90% at fixed pitch,
holding the rest of the design pergola constant, and plots the 15:00 local
loop shaded fraction for Jun 21 and Dec 21.

Run: python3 sweep.py  ->  assets/density_sweep.png
"""

import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from shade_sim import (BASELINE, BLUE, GRID, INK, INK_2, ORANGE, SURFACE,
                       Pergola, _tidy, loop_shaded_fraction)
from solar_position import DEC_21, JUN_21, solar_position

DESIGN_DENSITY = Pergola().density   # 85%


def sweep(doy, densities, hour=15.0):
    el, az = solar_position(doy, hour)
    base = Pergola()
    out = np.empty(densities.size)
    for i, dens in enumerate(densities):
        q = Pergola(slat_width=dens * base.pitch, pitch=base.pitch,
                    slat_depth=base.slat_depth, height=base.height,
                    overhang=base.overhang, path_width=base.path_width)
        out[i] = loop_shaded_fraction(el, az, q)
    return out


if __name__ == "__main__":
    densities = np.linspace(0.10, 0.90, 81)
    jun = sweep(JUN_21, densities)
    dec = sweep(DEC_21, densities)

    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    for label, y, color in (("Jun 21", jun, ORANGE), ("Dec 21", dec, BLUE)):
        ax.plot(100 * densities, 100 * y, color=color, linewidth=2,
                label=label, solid_capstyle="round")
        ax.annotate(label, (100 * densities[-1], 100 * y[-1]), xytext=(8, 0),
                    textcoords="offset points", color=color, fontsize=9.5,
                    va="center", fontweight="bold")

    # Mark the design point (85% density) on the Jun 21 curve
    j = int(np.argmin(np.abs(densities - DESIGN_DENSITY)))
    ax.plot([100 * densities[j]], [100 * jun[j]], marker="o", markersize=8,
            color=ORANGE, markeredgecolor=SURFACE, markeredgewidth=2, zorder=5)
    ax.annotate(f"design: {densities[j]:.0%} density -> {jun[j]:.0%} shaded",
                (100 * densities[j], 100 * jun[j]), xytext=(-10, 12),
                textcoords="offset points", ha="right", color=INK, fontsize=9.5)

    ax.set_xlim(8, 100)
    ax.set_ylim(0, 105)
    ax.set_xlabel("Slat density, width / pitch (%)")
    ax.set_ylabel("Loop shaded at 15:00 (%)")
    ax.set_title("Slat-density sweep — loop shaded fraction at 15:00 local, both solstices",
                 loc="left", fontsize=11, color=INK, pad=12)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="lower right", labelcolor=INK_2)
    _tidy(ax)
    fig.tight_layout()

    os.makedirs("assets", exist_ok=True)
    fig.savefig("assets/density_sweep.png", dpi=160)
    print("wrote assets/density_sweep.png")
    for d, fj, fd in zip(densities[::10], jun[::10], dec[::10]):
        print(f"  density {d:.0%}: Jun 21 {fj:.1%}   Dec 21 {fd:.1%}")
