#!/usr/bin/env python3
# 62 — BioHex-verdict JCIM TOC graphic v2: PyMOL pocket render (left 60%) + verdict card (right 40%)
# Canvas 974x561 px @ 300 dpi = 8.25 x 4.75 cm
from PIL import Image, ImageDraw, ImageFont

W, H = 974, 561
CARD_X = 588   # left region width
CARD_W = W - CARD_X - 12  # 374
CARD = "#1a237e"
ZINC_Y = "#FFD600"
WHITE = "white"

font = lambda size, bold=False: ImageFont.truetype(
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else
    "/System/Library/Fonts/Supplemental/Arial.ttf", size)

# --- left: PyMOL render ---
render = Image.open("/tmp/toc_pymol.png").convert("RGB")
rw, rh = render.size
area_w, area_h = CARD_X - 16, H - 16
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
pad = 24
cx = x0 + pad

y = y0 + 18
d.text((cx, y), "Audited virtual screen", fill=WHITE, font=font(26, True))
y += 40

# big verdict number
d.text((cx, y), "0/14", fill=WHITE, font=font(76, True))
w14 = d.textlength("0/14", font=font(76, True))
d.text((cx + w14 + 10, y + 30), "stable", fill=WHITE, font=font(30, True))
y += 96

# gate bar: 3 replicas, all below the 0.499 line
gw, gh = 240, 84
gx, gy = cx, y
d.line([gx, gy + gh + 4, gx + gw, gy + gh + 4], fill=WHITE, width=2)
frac = 0.499
gate_y = gy + gh - int(gh * frac)
d.line([gx, gate_y, gx + gw, gate_y], fill="#FF5252", width=2)
d.text((gx + gw - 66, gate_y - 20), "gate 0.499", fill="#FF8A80", font=font(14))
n = 3
bar_w = 46
gap = (gw - n * bar_w) // (n + 1)
for i in range(n):
    bx = gx + gap + i * (bar_w + gap)
    d.rectangle([bx, gy + gh - 6, bx + bar_w, gy + gh], fill="#3F51B5", outline=WHITE, width=2)
d.text((gx, gy - 24), "0 of 3 replicas", fill=WHITE, font=font(16, True))
y += gh + 18

# context footnotes
d.line([cx, y, x1 - pad, y], fill="#3949AB", width=1)
y += 10
d.text((cx, y), "14 candidates x 3 replicas", fill=WHITE, font=font(15))
y += 22
d.text((cx, y), "LxxLL retained, DMSO not", fill=WHITE, font=font(15))
y += 22
d.text((cx, y), "static pose \u2260 stable binding", fill="#9FA8DA", font=font(13))

# outer frame
d.rectangle([0, 0, W - 1, H - 1], outline="#b4b4b4", width=3)

out = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/latex/toc_graphic.png"
canvas.save(out, dpi=(300, 300))
print("TOC v2 ->", out, canvas.size)
