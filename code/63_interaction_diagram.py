#!/usr/bin/env python3
# 63 — 2D interaction diagram for the TOC right panel (from real structure data)
# Dual-zinc Cys coordination + E6AP LxxLL interface contacts
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch
from matplotlib.lines import Line2D

FIG_W, FIG_H = 960, 720  # 2x of 480x360 pt

# --- load real data ---
def load(pdb):
    out = []
    for line in open(pdb):
        if line.startswith("ATOM"):
            out.append({
                "name": line[12:16].strip(), "resn": line[17:20].strip(),
                "resi": int(line[22:26]),
                "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])})
    return out

rec = load("templates/rec_clean.pdb")
pep = load("templates/peptide_LxxLL.pdb")

contacts = {}
for a in rec:
    d = min(np.linalg.norm(a["xyz"] - p["xyz"]) for p in pep)
    if d < 3.6:
        key = f"{a['resn']}{a['resi']}"
        contacts[key] = min(contacts.get(key, 99), d)

top = sorted(contacts.items(), key=lambda x: x[1])[:9]
zn = {"Zn1": ["Cys103", "Cys106", "Cys136", "Cys139"],
      "Zn2": ["Cys30", "Cys33", "Cys63", "Cys66"]}

# --- draw ---
fig, ax = plt.subplots(figsize=(FIG_W / 100, FIG_H / 100), dpi=100)
ax.set_xlim(0, 10); ax.set_ylim(0, 7.5); ax.axis("off")

NAVY, ZINC, GREEN, GRAY = "#1a237e", "#FFD600", "#2E9E5B", "#8a8f98"

# title
ax.text(5, 7.1, "E6 E6AP interface", ha="center", va="center",
        fontsize=30, fontweight="bold", color=NAVY, family="sans-serif")

# peptide helix (green rounded rect, tilted)
helix = FancyBboxPatch((3.4, 2.9), 3.6, 0.85, boxstyle="round,pad=0.06,rounding_size=0.18",
                       fc=GREEN, ec="none")
ax.add_patch(helix)
ax.text(5.2, 3.33, "E6AP peptide (LxxLL)", ha="center", va="center",
        fontsize=19, color="white", fontweight="bold", family="sans-serif")

# contact residue chips arranged around the helix
pos = [(2.35, 5.15), (4.3, 5.55), (6.3, 5.55), (8.1, 5.0),
       (1.75, 3.75), (8.3, 3.45), (2.2, 1.95), (5.2, 1.35), (7.6, 1.75)]
for (label, d), (cx, cy) in zip(top, pos):
    chip = FancyBboxPatch((cx - 0.62, cy - 0.28), 1.24, 0.56,
                          boxstyle="round,pad=0.03,rounding_size=0.1",
                          fc="0.93", ec="0.55", lw=1.2)
    ax.add_patch(chip)
    ax.text(cx, cy, label, ha="center", va="center", fontsize=14.5, family="sans-serif")
    # dashed line to helix nearest edge
    ax.plot([cx, 5.2], [cy - 0.28 * np.sign(cy - 3.33), 3.33], lw=0.9,
            ls=(0, (3, 2)), color="0.55", zorder=0)

# dual-zinc scaffold strip at the bottom
ax.plot([0.7, 9.3], [1.05, 1.05], lw=1, color="0.8")
ax.text(5, 0.72, "dual-zinc scaffold:  ", ha="right", va="center",
        fontsize=16, color="0.35", family="sans-serif")
zx = [5.55, 8.15]
for (zname, cyslist), zxi in zip(zn.items(), zx):
    ax.add_patch(Circle((zxi, 0.72), 0.16, fc=ZINC, ec="0.4", lw=1))
    ax.text(zxi, 0.72, zname.replace("Zn", "Zn$^{2+}$ "), ha="right", va="center",
            fontsize=13.5, color="0.3", family="sans-serif")
    ax.text(zxi + 0.26, 0.72, "(" + "/".join(c.replace("Cys", "C") for c in cyslist) + ")",
            ha="left", va="center", fontsize=13.5, color="0.35", family="sans-serif")

plt.tight_layout(pad=0.3)
plt.savefig("/tmp/interaction.png", dpi=200, facecolor="white")
print("interaction diagram -> /tmp/interaction.png")
