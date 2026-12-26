from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cruise import cruise
from inlet_cone import cone_flow
from turbojet import cycle
from wave_drag import STL, area_rule, read_stl

OUT = Path(__file__).resolve().parent / "images"
INK, BLUE, COPPER, GREY, SOFT = "#1B2530", "#1B5E9B", "#C4561B", "#8A949D", "#5B6670"
plt.rcParams.update({"font.family": ["Fira Sans", "DejaVu Sans"], "font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
                     "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8})


def save(fig, name):
    fig.savefig(OUT / name, dpi=170, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def drag_parts():
    p = cruise()
    names = ["wave", "friction", "lift", "base", "small items"]
    values = [p.parts[n] / p.total_drag_coefficient for n in names]
    fig, ax = plt.subplots(figsize=(8, 2.9))
    y = np.arange(len(names))[::-1]
    ax.barh(y, values, height=0.62, color=[BLUE] + [GREY] * 4)
    for a, v in zip(y, values):
        ax.text(v + 0.006, a, f"{100 * v:.0f}%", va="center")
    ax.set_yticks(y, ["Shock waves", "Skin friction", "Lift", "Blunt base", "Small items"])
    ax.tick_params(length=0)
    ax.set_xticks([])
    ax.spines[["bottom", "left"]].set_visible(False)
    ax.set_xlim(0, 0.48)
    save(fig, "drag_parts.png")


def area_distribution():
    drag, x, area = area_rule(read_stl(STL), 2.0)
    fig, ax = plt.subplots(figsize=(8, 3.6))
    ax.plot(x, area, color=BLUE, lw=2.4)
    ax.fill_between(x, area, color=BLUE, alpha=0.08, lw=0)
    for a, text, dy in ((0.9, "nose", 0.012), (2.1, "body", 0.012), (4.3, "body, wing and fin", 0.012), (7.0, "blunt base", 0.012)):
        ax.text(a, np.interp(a, x, area) + dy, text, ha="center" if a > 1 else "right", color=SOFT)
    ax.set_xlim(-0.4, 7.5)
    ax.set_ylim(0, 0.23)
    ax.set_xlabel("Distance from the tip of the nose (m)")
    ax.set_ylabel("Area cut at Mach 2 (m²)")
    save(fig, "area_distribution.png")


def inlet_choice():
    angles = np.arange(8, 37.5, 1.0)
    kept = [cone_flow(2.0, a).recovery for a in angles]
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(angles, kept, color=BLUE, lw=2.4)
    here = cone_flow(2.0, 22.0).recovery
    ax.plot(22, here, "o", color=COPPER, ms=9)
    ax.annotate("chosen cone\n22°: 0.912", (22, here), (23, 0.858), color=COPPER, arrowprops=dict(arrowstyle="-", color=COPPER, lw=1))
    ax.set_xlabel("Half angle of the cone (degrees)")
    ax.set_ylabel("Total pressure kept")
    ax.set_ylim(0.76, 0.94)
    ax.grid(axis="y", color="#E3E7EA", lw=0.8)
    save(fig, "inlet_choice.png")


def engine_choice():
    ratios = np.geomspace(2, 14, 60)
    fig, ax = plt.subplots(figsize=(6, 4))
    for T, color in ((1200, GREY), (1400, BLUE), (1600, SOFT)):
        runs = [cycle(2.0, 20000, r, float(T)) for r in ratios]
        ax.plot([c.isp for c in runs if c], [c.specific_thrust for c in runs if c], color=color, lw=2.4)
        end = [c for c in runs if c][0]
        ax.text(end.isp - 8, end.specific_thrust, f"{T} K", ha="right", va="center", color=color)
    c = cycle(2.0, 20000, 6.0, 1400.0)
    ax.plot(c.isp, c.specific_thrust, "o", color=COPPER, ms=9)
    ax.annotate("chosen engine\npressure ratio 6", (c.isp, c.specific_thrust), (2130, 500), color=COPPER, arrowprops=dict(arrowstyle="-", color=COPPER, lw=1))
    ax.set_xlim(1950, 2700)
    ax.set_ylim(280, 720)
    ax.set_xlabel("Specific impulse (s)")
    ax.set_ylabel("Thrust per kg/s of air (m/s)")
    ax.grid(color="#E3E7EA", lw=0.8)
    save(fig, "engine_choice.png")


if __name__ == "__main__":
    drag_parts()
    area_distribution()
    inlet_choice()
    engine_choice()
