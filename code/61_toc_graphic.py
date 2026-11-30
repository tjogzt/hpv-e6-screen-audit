#!/usr/bin/env python3
# 61 — generate the JCIM TOC/abstract graphic (8.25 x 4.75 cm, 300 dpi PNG)
# Composes the overview figure (Fig1) with a takeaway text bar.
import subprocess, sys
from PIL import Image, ImageDraw, ImageFont

W, H = 974, 561  # 8.25 x 4.75 cm @ 300 dpi
fig = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/latex/figures/fig1.pdf"
out = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/latex/toc_graphic.png"

# render fig1 at high dpi
tmp = "/tmp/toc_fig1.png"
subprocess.run(["pdftoppm", "-png", "-r", "300", "-f", "1", "-l", "1", fig, "/tmp/toc_fig1"],
               check=True)
tmp = "/tmp/toc_fig1-01.png" if subprocess.run(["test", "-f", "/tmp/toc_fig1-01.png"]).returncode == 0 else "/tmp/toc_fig1-1.png"
img = Image.open(tmp).convert("RGB")

# text bar height
bar_h = 118
canvas = Image.new("RGB", (W, H), "white")
# fit image into top area preserving aspect, with clearance above the bar
img_w, img_h = img.size
area_w, area_h = W - 24, H - bar_h - 36
scale = min(area_w / img_w, area_h / img_h)
nw, nh = int(img_w * scale), int(img_h * scale)
img = img.resize((nw, nh), Image.LANCZOS)
canvas.paste(img, ((W - nw) // 2, 10))

d = ImageDraw.Draw(canvas)
# separators
d.rectangle([0, 0, W - 1, H - 1], outline=(180, 180, 180), width=3)
d.line([24, H - bar_h - 2, W - 24, H - bar_h - 2], fill=(120, 120, 120), width=2)

# takeaway text (Arial Bold, ~9 pt at final size)
font_path = "/System/Library/Fonts/Supplemental/Arial Bold.ttf"
try:
    f1 = ImageFont.truetype(font_path, 52)
    f2 = ImageFont.truetype(font_path, 36)
except Exception:
    f1 = f2 = ImageFont.load_default()
line1 = "Audited virtual screen: 0/14 candidates stable"
line2 = "under pre-registered gates — negative verdict, lineage confound"
w1 = d.textlength(line1, font=f1)
w2 = d.textlength(line2, font=f2)
d.text(((W - w1) / 2, H - bar_h + 10), line1, fill=(157, 41, 51), font=f1)  # 胭脂
d.text(((W - w2) / 2, H - bar_h + 68), line2, fill=(60, 80, 110), font=f2)

canvas.save(out, dpi=(300, 300))
print("TOC graphic ->", out, canvas.size)
