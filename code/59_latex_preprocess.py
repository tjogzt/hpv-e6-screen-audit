#!/usr/bin/env python3
# 59 — LaTeX preprocess: convert unicode math to LaTeX math, protect code spans.
# Input: manuscript/merged_manuscript_v2.md  Output: manuscript_latex.md (temp)
import re

SRC = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/manuscript/merged_manuscript_v2.md"
OUT = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/manuscript_latex.md"

t = open(SRC, encoding="utf-8").read()

# drop the trailing figure-legend section (captions move into LaTeX floats)
i = t.find("### Figure legends")
assert i > 0
t = t[:i].rstrip() + "\n"

# protect code spans (backticks) — process only prose segments
segs = re.split(r"(`[^`]*`)", t)

SUP = str.maketrans({"⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5",
                     "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁻": "-", "⁺": "+"})
SUB = str.maketrans({"₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4", "₅": "5",
                     "₆": "6", "₇": "7", "₈": "8", "₉": "9"})

def prose(s):
    if not s or s.startswith("`"):
        return s
    # ellipsis
    s = s.replace("⋯", "$\\cdots$")
    # combined greek-dot forms first
    s = s.replace("β·σ_ΔV", "$\\beta\\cdot\\sigma_{\\Delta V}$")
    # underscore identifiers
    s = s.replace("ΔH_PB", "$\\Delta H_{\\mathrm{PB}}$")
    s = s.replace("ΔG_bind", "$\\Delta G_{\\mathrm{bind}}$")
    s = s.replace("σ_ΔV", "$\\sigma_{\\Delta V}$")
    s = s.replace("r_rb", "$r_{\\mathrm{rb}}$")
    s = s.replace("n_splits", "$n_{\\mathrm{splits}}$")
    # epsilon-squared (plain and inside |...|)
    s = s.replace("|Δε²|", "$\\lvert\\Delta\\varepsilon^2\\rvert$")
    s = s.replace("ε²", "$\\varepsilon^2$")
    s = s.replace("ε2", "$\\varepsilon_2$")
    # subscripts runs
    s = re.sub(r"[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "$_{" + m.group(0).translate(SUB) + "}$", s)
    # superscript runs
    s = re.sub(r"[⁻⁰¹²³⁴⁵⁶⁷⁸⁹⁺]+", lambda m: "$^{" + m.group(0).translate(SUP) + "}$", s)
    return s

out = "".join(prose(x) for x in segs)
open(OUT, "w", encoding="utf-8").write(out)
print("preprocessed ->", OUT)

# residual risk scan
for ch in "⁻⁰¹²³⁴⁵⁶⁷⁸⁹⁺₀₁₂₃₄₅₆₇₈₉⋯ε":
    n = re.sub(r"`[^`]*`", "", out).count(ch)
    if n:
        print(f"  residual {ch!r}: {n}")
print("done")
