"""Pergola shade simulation for the nabta wellness loop.

Model
-----
The wellness loop is a 3.5 m wide path covered by a slatted pergola canopy.
The canopy is modeled as an infinite periodic array of parallel slats
(rectangular boards) mounted flat-side vertical ("on edge"):

  * slats run ACROSS the path (perpendicular to the walking direction),
  * repeat along the path with pitch `pitch`, horizontal width `slat_width`,
  * vertical depth `slat_depth`, underside at height `height`,
  * the canopy overhangs the path edges by `overhang` on each side.

For a given sun position (elevation `el`, azimuth `az`) and a path segment
with bearing `beta`, every slat casts a ground shadow rectangle obtained by
projecting its top and bottom edges along the sun ray. Because the array is
periodic along the path, the along-path shadow coverage is the projected
band width over the pitch; across the path the whole shadow band drifts
sideways by h/tan(el), which is what un-shades the path edge when the sun
is low or strongly cross-path.

The loop is closed, so its segments sweep every bearing; the loop-level
shaded fraction is the mean of the segment shaded fraction over bearings
uniformly distributed in [0, 180) (the geometry has 180-degree symmetry).

Only the direct solar beam is considered (fraction of path area receiving
no direct sun). Run `python3 shade_sim.py` to generate all plots into
assets/ and print the headline 15:00 Jun 21 number.
"""

from dataclasses import dataclass

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

from solar_position import DEC_21, JUN_21, solar_position

# ---------------------------------------------------------------------------
# Pergola geometry
# ---------------------------------------------------------------------------


@dataclass
class Pergola:
    slat_width: float = 0.17   # m, horizontal width of each slat
    pitch: float = 0.20        # m, centre-to-centre spacing along the path
    slat_depth: float = 0.25   # m, vertical depth (slats mounted on edge)
    height: float = 2.70       # m, ground to slat underside
    overhang: float = 1.25     # m, canopy beyond each path edge
    path_width: float = 3.50   # m

    @property
    def density(self):
        """Fraction of plan area occupied by slats (slat width / pitch)."""
        return self.slat_width / self.pitch


def segment_shaded_fraction(el_deg, az_deg, bearing_deg, p: Pergola):
    """Shaded fraction of one straight path segment.

    Vectorized over sun position arrays. Returns NaN when the sun is below
    the horizon (no direct beam to block).
    """
    el = np.radians(np.asarray(el_deg, dtype=float))
    az = np.asarray(az_deg, dtype=float)
    up = el > 1e-6

    cot = np.where(up, 1.0 / np.tan(np.where(up, el, 1.0)), np.inf)
    gamma = np.radians(az - bearing_deg)   # sun azimuth relative to path

    # Along-path (u): projected shadow band of one slat, periodic with pitch.
    band_u = p.slat_width + p.slat_depth * cot * np.abs(np.cos(gamma))
    frac_u = np.minimum(1.0, band_u / p.pitch)

    # Across-path (v): the canopy shadow band spans
    #   [-overhang, path_width + overhang] shifted by z*cot(el)*sin(gamma)
    # for z in [height, height + depth]; take the union over z.
    s1 = -cot * np.sin(gamma) * p.height
    s2 = -cot * np.sin(gamma) * (p.height + p.slat_depth)
    lo = -p.overhang + np.minimum(s1, s2)
    hi = p.path_width + p.overhang + np.maximum(s1, s2)
    cover_v = np.clip(np.minimum(hi, p.path_width) - np.maximum(lo, 0.0),
                      0.0, p.path_width)
    frac_v = cover_v / p.path_width

    return np.where(up, frac_u * frac_v, np.nan)


def loop_shaded_fraction(el_deg, az_deg, p: Pergola, n_bearings=72):
    """Mean shaded fraction over a closed loop (all segment bearings)."""
    import warnings

    bearings = np.linspace(0.0, 180.0, n_bearings, endpoint=False)
    fracs = np.stack([segment_shaded_fraction(el_deg, az_deg, b, p)
                      for b in bearings])
    with warnings.catch_warnings():
        # night hours are all-NaN slices by design; the mean stays NaN
        warnings.simplefilter("ignore", category=RuntimeWarning)
        out = np.nanmean(fracs, axis=0)
    return out if out.ndim else float(out)


# ---------------------------------------------------------------------------
# Plot styling (light surface, recessive chrome)
# ---------------------------------------------------------------------------

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
BASELINE = "#c3c2b7"
BLUE = "#2a78d6"      # Dec 21 series
ORANGE = "#eb6834"    # Jun 21 series
SEQ_BLUE = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7",
            "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281",
            "#0d366b"]
CMAP = LinearSegmentedColormap.from_list("seq_blue", SEQ_BLUE)

plt.rcParams.update({
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "font.family": "sans-serif",
    "text.color": INK,
    "axes.edgecolor": BASELINE,
    "axes.labelcolor": INK_2,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.grid": False,
    "font.size": 10,
})


def _tidy(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=3)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

HOURS = np.arange(5.0, 20.25, 0.25)          # local clock time, decimal hours


def plot_heatmap(path, p: Pergola):
    """Hour x slat-density heatmap of loop shaded fraction, Jun 21."""
    hours = np.arange(6, 20)                  # whole local hours
    densities = np.arange(0.10, 0.91, 0.10)   # slat width / pitch
    el, az = solar_position(JUN_21, hours.astype(float))

    grid = np.full((densities.size, hours.size), np.nan)
    for i, dens in enumerate(densities):
        q = Pergola(slat_width=dens * p.pitch, pitch=p.pitch,
                    slat_depth=p.slat_depth, height=p.height,
                    overhang=p.overhang, path_width=p.path_width)
        grid[i] = loop_shaded_fraction(el, az, q)

    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    im = ax.imshow(grid, cmap=CMAP, vmin=0.0, vmax=1.0, origin="lower",
                   aspect="auto", interpolation="nearest")
    # 2px-equivalent surface gap between cells
    ax.set_xticks(np.arange(-0.5, hours.size, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, densities.size, 1), minor=True)
    ax.grid(which="minor", color=SURFACE, linewidth=2)
    ax.tick_params(which="minor", length=0)

    ax.set_xticks(range(hours.size))
    ax.set_xticklabels([f"{h:02d}:00" for h in hours])
    ax.set_yticks(range(densities.size))
    ax.set_yticklabels([f"{d:.0%}" for d in densities])
    ax.set_xlabel("Local time (UTC+4), Jun 21")
    ax.set_ylabel("Slat density (width / pitch)")
    ax.set_title("Loop shaded fraction vs hour and slat density — Jun 21, Al Safa 2 Park",
                 loc="left", fontsize=11, color=INK, pad=12)
    for side in ax.spines.values():
        side.set_visible(False)
    ax.tick_params(length=0)

    # Selective direct labels: annotate the 15:00 column
    j = list(hours).index(15)
    for i in range(densities.size):
        v = grid[i, j]
        ax.text(j, i, f"{v:.0%}", ha="center", va="center", fontsize=7.5,
                color="#ffffff" if v > 0.55 else INK)

    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("Shaded fraction of loop", color=INK_2)
    cb.ax.yaxis.set_tick_params(color=MUTED, length=3)
    cb.outline.set_visible(False)
    plt.setp(cb.ax.get_yticklabels(), color=MUTED)

    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return grid, hours, densities


def plot_solstice_curves(path, p: Pergola):
    """Loop shaded % vs local hour for both solstices (design pergola)."""
    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    series = [("Jun 21", JUN_21, ORANGE), ("Dec 21", DEC_21, BLUE)]
    for label, doy, color in series:
        el, az = solar_position(doy, HOURS)
        frac = loop_shaded_fraction(el, az, p)
        ax.plot(HOURS, 100 * frac, color=color, linewidth=2, label=label,
                solid_capstyle="round")
        k = np.nanargmax(np.where(np.isfinite(frac), HOURS, -np.inf))
        ax.annotate(label, (HOURS[k], 100 * frac[k]), xytext=(8, 0),
                    textcoords="offset points", color=color, fontsize=9.5,
                    va="center", fontweight="bold")

    # Mark the 15:00 Jun 21 headline value
    el15, az15 = solar_position(JUN_21, 15.0)
    f15 = loop_shaded_fraction(el15, az15, p)
    ax.plot([15.0], [100 * f15], marker="o", markersize=8, color=ORANGE,
            markeredgecolor=SURFACE, markeredgewidth=2, zorder=5)
    ax.annotate(f"{f15:.0%} shaded at 15:00", (15.0, 100 * f15),
                xytext=(10, -16), textcoords="offset points", color=INK,
                fontsize=9.5)

    ax.set_xlim(5, 21)
    ax.set_ylim(0, 105)
    ax.set_xticks(range(5, 21, 2))
    ax.set_xticklabels([f"{h:02d}:00" for h in range(5, 21, 2)])
    ax.set_xlabel("Local time (UTC+4)")
    ax.set_ylabel("Loop shaded (%)")
    ax.set_title("Direct-sun blockage of the wellness loop across the day — both solstices",
                 loc="left", fontsize=11, color=INK, pad=12)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="lower center", ncols=2, labelcolor=INK_2)
    _tidy(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return float(f15)


def plot_shadow_3pm(path, p: Pergola):
    """Top-down slat shadows on the ground at 15:00 Jun 21, two bearings."""
    el, az = solar_position(JUN_21, 15.0)
    el, az = float(el), float(az)
    cot = 1.0 / np.tan(np.radians(el))
    seg_len = 12.0

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True)
    for ax, bearing, name in ((axes[0], 0.0, "path running N–S"),
                              (axes[1], 90.0, "path running E–W")):
        gamma = np.radians(az - bearing)
        frac = float(segment_shaded_fraction(el, az, bearing, p))

        # Path and canopy footprint (u along path, v across)
        ax.add_patch(Rectangle((0, 0), seg_len, p.path_width,
                               facecolor="#f0efec", edgecolor=BASELINE,
                               linewidth=1, zorder=1))
        ax.add_patch(Rectangle((0, -p.overhang), seg_len,
                               p.path_width + 2 * p.overhang, fill=False,
                               edgecolor=MUTED, linestyle=(0, (4, 3)),
                               linewidth=1, zorder=3))

        # Shadow rectangle of each slat (union over slat height extent)
        du = (-cot * np.cos(gamma) * p.height,
              -cot * np.cos(gamma) * (p.height + p.slat_depth))
        dv = (-cot * np.sin(gamma) * p.height,
              -cot * np.sin(gamma) * (p.height + p.slat_depth))
        u0s = np.arange(-np.ceil(abs(max(du, key=abs)) / p.pitch + 2) * p.pitch,
                        seg_len + abs(max(du, key=abs)) + 2 * p.pitch, p.pitch)
        for u0 in u0s:
            su = u0 + min(du)
            wu = p.slat_width + (max(du) - min(du))
            sv = -p.overhang + min(dv)
            wv = p.path_width + 2 * p.overhang + (max(dv) - min(dv))
            ax.add_patch(Rectangle((su, sv), wu, wv, facecolor=INK_2,
                                   alpha=0.55, edgecolor="none", zorder=2))

        # Sun direction arrow (horizontal component, pointing down-sun),
        # drawn on top of the shadow band with a surface halo for contrast
        cx, cy = seg_len - 1.4, p.path_width + p.overhang - 0.15
        d = np.array([-np.cos(gamma), -np.sin(gamma)])
        ax.annotate("", xy=(cx + 0.55 * d[0], cy + 0.55 * d[1]),
                    xytext=(cx - 0.55 * d[0], cy - 0.55 * d[1]), zorder=6,
                    arrowprops=dict(arrowstyle="-|>,head_width=0.32,head_length=0.55",
                                    linewidth=2.4, color=ORANGE,
                                    shrinkA=0, shrinkB=0))
        ax.text(cx - 1.0, cy, f"sun  az {az:.0f}°  el {el:.0f}°",
                ha="right", va="center", color=INK, fontsize=8.5, zorder=6,
                bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1.8))

        ax.set_title(f"{name} — segment {frac:.0%} shaded", loc="left",
                     fontsize=10, color=INK)
        ax.set_xlim(-0.5, seg_len + 0.5)
        ax.set_ylim(-p.overhang - 0.8, p.path_width + p.overhang + 0.8)
        ax.set_aspect("equal")
        ax.set_xlabel("along path (m)")
        _tidy(ax)
    axes[0].set_ylabel("across path (m)")

    loop = loop_shaded_fraction(el, az, p)
    fig.suptitle("Ground shadows at 15:00 local, Jun 21 — dashed line = canopy edge; "
                 f"loop average {loop:.0%} shaded",
                 x=0.02, ha="left", fontsize=11.5, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return float(loop)


# ---------------------------------------------------------------------------

if __name__ == "__main__":
    import os

    os.makedirs("assets", exist_ok=True)
    design = Pergola()
    print(f"Pergola: {design.slat_width*100:.0f} cm slats on edge "
          f"({design.slat_depth*100:.0f} cm deep) at {design.pitch*100:.0f} cm pitch "
          f"({design.density:.0%} density), {design.height:.2f} m clear height, "
          f"{design.overhang:.2f} m canopy overhang each side of the "
          f"{design.path_width:.1f} m path.\n")

    plot_heatmap("assets/shade_heatmap.png", design)
    print("wrote assets/shade_heatmap.png")

    f15 = plot_solstice_curves("assets/solstice_curves.png", design)
    print("wrote assets/solstice_curves.png")

    loop15 = plot_shadow_3pm("assets/shadow_3pm.png", design)
    print("wrote assets/shadow_3pm.png\n")

    el, az = solar_position(JUN_21, 15.0)
    print(f"Sun at 15:00 local, Jun 21: elevation {float(el):.2f} deg, "
          f"azimuth {float(az):.2f} deg")
    print(f"Loop shaded fraction at 15:00 local, Jun 21: {loop15:.4f} "
          f"({loop15:.1%})")

    eld, azd = solar_position(DEC_21, 15.0)
    loopd = loop_shaded_fraction(eld, azd, design)
    print(f"Loop shaded fraction at 15:00 local, Dec 21: {float(loopd):.4f} "
          f"({float(loopd):.1%})")
