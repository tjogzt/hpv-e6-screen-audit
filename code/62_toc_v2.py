#!/usr/bin/env python3
# 62 — BioHex-verdict JCIM TOC graphic v5: full-width 3D banner (top, centered) + full-width verdict card (bottom)
# Canvas 974x561 px @ 300 dpi = 8.25 x 4.75 cm
from PIL import Image, ImageDraw, ImageFont

W, H = 974, 561
CARD = "#1a237e"
WHITE = "white"

font = lambda size, bold=False: ImageFont.truetype(
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else
    "/System/Library/Fonts/Supplemental/Arial.ttf", size)

# --- top: full-width 3D banner (crop white margins, center, fit) ---
render = Image.open("/tmp/toc_pymol.png").convert("RGB")
bbox = render.getbbox()
render = render.crop(bbox)
rw, rh = render.size

TOP_Y0, TOP_Y1 = 4, 372
area_w, area_h = W - 8, TOP_Y1 - TOP_Y0 - 8
scale = min(area_w / rw, area_h / rh)
render = render.resize((int(rw * scale), int(rh * scale)), Image.LANCZOS)

canvas = Image.new("RGB", (W, H), WHITE)
canvas.paste(render, ((W - render.size[0]) // 2,
                      TOP_Y0 + (area_h - render.size[1]) // 2))
d = ImageDraw.Draw(canvas)

# divider under banner
d.line([0, TOP_Y1 + 1, W - 1, TOP_Y1 + 1], fill="#c8c8c8", width=2)

# --- bottom: full-width verdict card, 3 horizontal blocks ---
cy0, cy1 = TOP_Y1 + 5, H - 4
d.rectangle([0, cy0, W - 1, cy1], fill=CARD)

# block dividers
d.line([402, cy0 + 14, 402, cy1 - 14], fill="#3949AB", width=1)
d.line([672, cy0 + 14, 672, cy1 - 14], fill="#3949AB", width=1)

# -- left block: title + verdict
bx = 24
by = cy0 + 14
d.text((bx, by), "Audited virtual screen", fill=WHITE, font=font(30, True))
by += 44
n_size = 84
d.text((bx, by), "0/14", fill=WHITE, font=font(n_size, True))
w14 = d.textlength("0/14", font=font(n_size, True))
d.text((bx + w14 + 12, by + n_size - 40), "stable", fill=WHITE, font=font(38, True))

# -- middle block: gate chart
mx = 402 + 22
my = cy0 + 14
d.text((mx, my), "0 of 3 replicas", fill=WHITE, font=font(20, True))
my += 28
gw, gh = 236, 118
d.line([mx, my + gh + 4, mx + gw, my + gh + 4], fill=WHITE, width=2)
frac = 0.499
gate_y = my + gh - int(gh * frac)
d.line([mx, gate_y, mx + gw, gate_y], fill="#FF5252", width=2)
d.text((mx + gw - 106, gate_y - 28), "gate 0.499", fill="#FF8A80", font=font(19))
n = 3
bar_w = 48
gap = (gw - n * bar_w) // (n + 1)
for i in range(n):
    bx_ = mx + gap + i * (bar_w + gap)
    d.rectangle([bx_, my + gh - 12, bx_ + bar_w, my + gh], fill="#3F51B5", outline=WHITE, width=2)

# -- right block: context footnotes
rx = 672 + 22
ry = cy0 + 26
for txt, col, size in [
    ("14 candidates x 3 replicas", WHITE, 19),
    ("LxxLL retained, DMSO not", WHITE, 19),
    ("E6AP pocket \u00b7 dual-zinc scaffold", "#9FA8DA", 17),
]:
    d.text((rx, ry), txt, fill=col, font=font(size))
    ry += 44

# outer frame
d.rectangle([0, 0, W - 1, H - 1], outline="#b4b4b4", width=3)

out = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/latex/toc_graphic.png"
canvas.save(out, dpi=(300, 300))
print("TOC v5 ->", out, canvas.size)
