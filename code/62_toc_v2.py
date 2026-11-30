#!/usr/bin/env python3
# 62 — BioHex-verdict JCIM TOC graphic v2: PyMOL pocket render (left 60%) + verdict card (right 40%)
# Canvas 974x561 px @ 300 dpi = 8.25 x 4.75 cm
from PIL import Image, ImageDraw, ImageFont

W, H = 974, 561
CARD_X = 660   # left region width
CARD_W = W - CARD_X - 12  # 302
CARD = "#1a237e"
ZINC_Y = "#FFD600"
WHITE = "white"

font = lambda size, bold=False: ImageFont.truetype(
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else
    "/System/Library/Fonts/Supplemental/Arial.ttf", size)

# --- left: PyMOL render (crop white margins, then scale) ---
render = Image.open("/tmp/toc_pymol.png").convert("RGB")
bbox = render.getbbox()  # drop pure-white margins
render = render.crop(bbox)
rw, rh = render.size
area_w, area_h = CARD_X - 12, H - 16
scale = min(area_w / rw, area_h / rh)
render = render.resize((int(rw * scale), int(rh * scale)), Image.LANCZOS)

canvas = Image.new("RGB", (W, H), WHITE)
canvas.paste(render, ((CARD_X - render.size[0]) // 2, (H - render.size[1]) // 2))
d = ImageDraw.Draw(canvas)

# divider between render and card
d.line([CARD_X + 1, 12, CARD_X + 1, H - 12], fill="#c8c8c8", width=2)

# --- right: verdict card ---
x0, y0 = CARD_X + 7, 10
x1, y1 = W - 7, H - 10
d.rectangle([x0, y0, x1, y1], fill=CARD)
pad = 20
cx = x0 + pad
usable = x1 - pad - cx

# title with auto-fit to avoid wrap
title_text = "Audited virtual screen"
title_size = 30
while title_size > 16:
    if d.textlength(title_text, font=font(title_size, True)) <= usable:
        break
    title_size -= 1

y = y0 + 16
d.text((cx, y), title_text, fill=WHITE, font=font(title_size, True))
y += title_size + 14

# big verdict number
n_size = 88
d.text((cx, y), "0/14", fill=WHITE, font=font(n_size, True))
w14 = d.textlength("0/14", font=font(n_size, True))
d.text((cx + w14 + 12, y + n_size - 38), "stable", fill=WHITE, font=font(36, True))
y += n_size + 10

# gate bar: 3 replicas, all below the 0.499 line
gw, gh = 252, 150
gx, gy = cx, y
d.text((gx, gy - 2), "0 of 3 replicas", fill=WHITE, font=font(20, True))
gy += 30
d.line([gx, gy + gh + 4, gx + gw, gy + gh + 4], fill=WHITE, width=2)
frac = 0.499
gate_y = gy + gh - int(gh * frac)
d.line([gx, gate_y, gx + gw, gate_y], fill="#FF5252", width=2)
d.text((gx + gw - 104, gate_y - 30), "gate 0.499", fill="#FF8A80", font=font(19))
n = 3
bar_w = 50
gap = (gw - n * bar_w) // (n + 1)
for i in range(n):
    bx = gx + gap + i * (bar_w + gap)
    d.rectangle([bx, gy + gh - 12, bx + bar_w, gy + gh], fill="#3F51B5", outline=WHITE, width=2)
y = gy + gh + 14

# context footnotes (assert fit, then draw)
foot = [
    ("14 candidates x 3 replicas", WHITE, 18),
    ("LxxLL retained, DMSO not", WHITE, 18),
    ("static pose \u2260 stable binding", "#9FA8DA", 16),
]
for txt, col, size in foot:
    assert d.textlength(txt, font=font(size)) <= usable, f"footnote too wide: {txt}"
d.line([cx, y, x1 - pad, y], fill="#3949AB", width=1)
y += 12
d.text((cx, y), "14 candidates x 3 replicas", fill=WHITE, font=font(18))
y += 28
d.text((cx, y), "LxxLL retained, DMSO not", fill=WHITE, font=font(18))
y += 28
d.text((cx, y), "static pose \u2260 stable binding", fill="#9FA8DA", font=font(16))

# outer frame
d.rectangle([0, 0, W - 1, H - 1], outline="#b4b4b4", width=3)

out = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/latex/toc_graphic.png"
canvas.save(out, dpi=(300, 300))
print("TOC v2 ->", out, canvas.size)
