#!/usr/bin/env python3
# 63 — 2D interaction diagram (canonical LigPlot/PoseView style) for the TOC right panel
# Conventions: green dashed = H-bond with A label; red spoked arcs = hydrophobic;
# dashed lines to Zn = metal coordination; residue labels = 3-letter code + number.
# Data: real structure (templates/rec_clean.pdb, peptide_LxxLL.pdb, zn1/zn2).
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle

FIG_W, FIG_H = 960, 720  # 2x of 480x360 pt

fig, ax = plt.subplots(figsize=(FIG_W / 100, FIG_H / 100), dpi=100)
ax.set_xlim(0, 10); ax.set_ylim(0, 7.5); ax.axis("off")

GREEN, RED, ZINC, NAVY, DARK = "#2E9E5B", "#C0392B", "#FFD600", "#1a237e", "#333333"

# title + convention legend below it (widths measured, so the group is truly centered)
ax.text(5, 7.3, "E6\u2013E6AP interface (major contacts)", ha="center", va="center",
        fontsize=26, fontweight="bold", color=NAVY)
rend = fig.canvas.get_renderer()
t1 = ax.text(0, 0, "H-bond (\u00c5)", fontsize=13.5)
t2 = ax.text(0, 0, "hydrophobic", fontsize=13.5)
inv = ax.transData.inverted()
w1 = inv.transform((t1.get_window_extent(rend).width, 0))[0]
w2 = inv.transform((t2.get_window_extent(rend).width, 0))[0]
dash_w, pad, circ_d, gap = 0.38, 0.14, 0.15, 0.3
total = dash_w + pad + w1 + gap + circ_d + pad + w2
x0 = 5 - total / 2
ax.plot([x0, x0 + dash_w], [6.82, 6.82], lw=1.6, ls=(0, (4, 2)), color=GREEN)
ax.text(x0 + dash_w + pad, 6.82, "H-bond (\u00c5)", va="center", fontsize=13.5, color=DARK)
ax.add_patch(Circle((x0 + dash_w + pad + w1 + gap + circ_d / 2, 6.82), 0.075,
                    fc="none", ec=RED, lw=1.6))
ax.text(x0 + dash_w + pad + w1 + gap + circ_d + pad, 6.82, "hydrophobic",
        va="center", fontsize=13.5, color=DARK)
t1.remove(); t2.remove()

# --- central peptide band (the "ligand" of the plot) ---
band = FancyBboxPatch((1.9, 3.28), 6.2, 0.72, boxstyle="round,pad=0.05,rounding_size=0.15",
                      fc=GREEN, ec="none")
ax.add_patch(band)
ax.text(5, 3.64, "E6AP peptide (LxxLL)", ha="center", va="center",
        fontsize=19, color="white", fontweight="bold")

# interacting peptide residues as small labeled ticks under the band (white box so lines break around them)
pep_res = {"Ala6": 2.05, "Glu7": 2.55, "Thr9": 3.35, "Gln11": 4.05, "Glu12": 4.75,
           "Leu13": 5.45, "Leu14": 6.15, "Gly15": 6.85, "Glu17": 7.65}
for label, x in pep_res.items():
    ax.plot([x, x], [3.28, 3.16], lw=1.4, color="white")
    ax.text(x, 3.0, label, ha="center", va="top", fontsize=12.5, color=DARK, fontweight="bold",
            bbox=dict(fc="white", ec="none", pad=0.3))

# --- H-bonds: green dashed lines from E6 residue chips to the peptide tick, A labels ---
# top 6 by distance, from real structure (caption: "major contacts shown")
hbs = [
    ("Cys51", "Leu13", 2.72, -1, 5.45),
    ("Arg131", "Gly15", 2.79, 1, 6.85),
    ("Tyr32", "Ala6", 2.85, -1, 2.05),
    ("Arg10", "Glu17", 2.92, 1, 7.65),
    ("Arg55", "Glu12", 2.95, -1, 4.75),
    ("Ser74", "Glu7", 3.02, 1, 2.55),
]
hb_pos = {(-1, 5.45): (5.6, 5.6), (-1, 2.05): (2.05, 5.9), (-1, 4.75): (4.1, 5.65),
          (1, 6.85): (6.6, 1.55), (1, 7.65): (7.9, 2.15), (1, 2.55): (2.2, 1.5)}
for res, _, d, side, px in hbs:
    cx, cy = hb_pos[(side, px)]
    chip = FancyBboxPatch((cx - 0.6, cy - 0.26), 1.2, 0.52,
                          boxstyle="round,pad=0.03,rounding_size=0.1", fc="0.94", ec="0.6", lw=1.2)
    ax.add_patch(chip)
    ax.text(cx, cy, res, ha="center", va="center", fontsize=13, fontweight="bold")
    x2, y2 = px, 3.28
    x1 = cx - 0.6 if cx > px else cx + 0.6
    y1 = cy - 0.26 if side < 0 else cy + 0.26
    ax.plot([x1, x2], [y1, y2], lw=1.4, ls=(0, (4, 2)), color=GREEN, zorder=0)
    # distance label placed 40% along the line from the chip, offset perpendicular
    lx = x1 + 0.4 * (x2 - x1)
    ly = y1 + 0.4 * (y2 - y1)
    dx, dy = x2 - x1, y2 - y1
    n = (dx ** 2 + dy ** 2) ** 0.5
    off = 0.14 if side < 0 else -0.14
    lx, ly = lx - dy / n * off, ly + dx / n * off
    ax.text(lx, ly, f"{d:.2f}", fontsize=11, color=GREEN,
            ha="center", va="center", bbox=dict(fc="white", ec="none", pad=0.4))

# --- hydrophobic: red spoked arcs on E6 residue chips (top 6 by distance) ---
hyds = [("Tyr70", 9.0, 5.95), ("Leu50", 8.0, 5.35), ("Leu67", 9.2, 2.05),
        ("Leu100", 8.9, 2.85), ("Val31", 1.25, 5.4), ("Val53", 1.15, 1.85)]
for res, cx, cy in hyds:
    chip = FancyBboxPatch((cx - 0.6, cy - 0.26), 1.2, 0.52,
                          boxstyle="round,pad=0.03,rounding_size=0.1", fc="0.94", ec="0.6", lw=1.2)
    ax.add_patch(chip)
    ax.text(cx, cy, res, ha="center", va="center", fontsize=13)
    # red eyelash arc facing the peptide
    if cy > 3.3:  # above the band: arc on the underside
        angs = np.radians([215, 240, 265, 290, 315, 340])
    else:
        angs = np.radians([35, 60, 85, 110, 135, 160])
    r = 0.42
    ax.plot(cx + r * np.cos(angs), cy + r * np.sin(angs), lw=1.4, color=RED)
    for ang in angs:
        ax.plot([cx + 0.4 * np.cos(ang), cx + 0.56 * np.cos(ang)],
                [cy + 0.4 * np.sin(ang), cy + 0.56 * np.sin(ang)], lw=1.0, color=RED)

# --- dual-zinc coordination motifs at the bottom (kept inside the panel) ---
for zx, cys in [(2.4, ["Cys103", "Cys106", "Cys136", "Cys139"]),
                (7.05, ["Cys30", "Cys33", "Cys63", "Cys66"])]:
    ax.add_patch(Circle((zx, 1.05), 0.14, fc=ZINC, ec="0.4", lw=1))
    ax.text(zx + 0.2, 1.05, "Zn$^{2+}$", va="center", fontsize=12.5, color=DARK)
    for i, c in enumerate(cys):
        ang = np.radians(-55 + i * 32)
        lx, ly = zx + 1.25 * np.cos(ang), 1.05 + 0.72 * np.sin(ang)
        ax.plot([zx + 0.14 * np.cos(ang), lx], [1.05 + 0.14 * np.sin(ang), ly],
                lw=1.2, ls=(0, (3, 2)), color="0.35")
        ax.text(lx, ly, c, fontsize=11.5, ha="center", va="center", color=DARK,
                bbox=dict(fc="white", ec="none", pad=0.4))

plt.tight_layout(pad=0.3)
plt.savefig("/tmp/interaction.png", dpi=200, facecolor="white")
print("canonical interaction diagram -> /tmp/interaction.png")
