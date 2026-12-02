#!/usr/bin/env python3
# 60 — post-process pandoc output into the final LaTeX main document.
import re, sys

RAW = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/latex/main_raw.tex"
MD  = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/manuscript/merged_manuscript_v2.md"
OUT = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/latex/main_manuscript.tex"

tex = open(RAW, encoding="utf-8").read()
fails = []

# keep pandoc's iftex block working (iftex now loaded in preamble);
# only remove the lmodern override and the empty font-selection block
tex = tex.replace("\\usepackage{lmodern}\n", "")
tex = re.sub(r"% xetex/luatex font selection\n", "", tex)

def rep(old, new, tag, count=1):
    global tex
    n = tex.count(old)
    if n != count:
        fails.append(f"[{tag}] expected {count}, found {n}")
        return
    tex = tex.replace(old, new)

TITLE = ("\\begin{center}\n"
         "{\\LARGE\\bfseries Auditing an HPV16 E6 zinc-finger-pocket virtual screen: "
         "negative verdict, lineage confound\\par}\n"
         "\\vspace{8pt}\n"
         "{\\large Qian Sun\\textsuperscript{1,2}, Qingqing Mo\\textsuperscript{1,2}, Pingbo "
         "Chen\\textsuperscript{1,2}, Cheng Xu\\textsuperscript{1,2}, Ya "
         "Wang\\textsuperscript{1,2}, Ting Hu\\textsuperscript{1,2}, Tao "
         "Zhu\\textsuperscript{1,2,*}\\par}\n"
         "\\vspace{6pt}\n"
         "{\\small \\textsuperscript{1}Department of Obstetrics and Gynecology, National "
         "Clinical Research Center for Obstetrics and Gynecology, Tongji Hospital, Tongji "
         "Medical College, Huazhong University of Science and Technology, Wuhan, China\\par\n"
         "\\textsuperscript{2}Key Laboratory of Cancer Invasion and Metastasis (Ministry of "
         "Education), Hubei Key Laboratory of Tumor Invasion and Metastasis, Tongji Hospital, "
         "Tongji Medical College, Huazhong University of Science and Technology, Wuhan, "
         "China\\par}\n"
         "\\vspace{4pt}\n"
         "{\\small *Corresponding author: Tao Zhu (zhutao@tjh.tjmu.edu.cn); ORCID "
         "0009-0001-0779-2245. First author: Qian Sun (ORCID 0000-0002-9313-8986).\\par}\n"
         "\\end{center}\n\n")

m = re.search(r"\\author\{\}\n\\date\{\}\n\n\\begin\{document\}\n(?:\\maketitle\n\n)?.*?0000-0002-9313-8986\)\.\n\n",
              tex, re.S)
if not m:
    fails.append("[title] region not found")
else:
    tex = tex[:m.start()] + "\\begin{document}\n\n" + TITLE + tex[m.end():]

# abstract environment
rep("\\subsection{Abstract}\\label{abstract}", "\\begin{abstract}", "abs-open")
rep("\\subsection{1. Introduction}", "\\end{abstract}\n\n\\subsection{1. Introduction}", "abs-close")

# ---- figure floats ----
md = open(MD, encoding="utf-8").read()
leg = md[md.find("### Figure legends"):]
legs = {}
for m_ in re.finditer(r"\*\*Figure (\d)([AB])?\.\*\*\s*(.*?)(?=\n\n\*\*Figure |\Z)", leg, re.S):
    key = f"{m_.group(1)}{m_.group(2) or ''}"
    legs[key] = m_.group(3).replace("\n", " ").strip()

# merge 2A/2B into a single Figure 2 caption
legs["2"] = "**(A)** " + legs["2A"] + " **(B)** " + legs["2B"]

# caption preprocessing: same math conversion as code/59 + quote fixing
SUP = str.maketrans({"⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5",
                     "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁻": "-", "⁺": "+"})
SUB = str.maketrans({"₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4", "₅": "5",
                     "₆": "6", "₇": "7", "₈": "8", "₉": "9"})

def cap_prose(s):
    s = s.replace("β·σ_ΔV", "$\\beta\\cdot\\sigma_{\\Delta V}$")
    s = s.replace("ΔH_PB", "$\\Delta H_{\\mathrm{PB}}$")
    s = s.replace("ΔG_bind", "$\\Delta G_{\\mathrm{bind}}$")
    s = s.replace("σ_ΔV", "$\\sigma_{\\Delta V}$")
    s = s.replace("r_rb", "$r_{\\mathrm{rb}}$")
    s = s.replace("|Δε²|", "$\\lvert\\Delta\\varepsilon^2\\rvert$")
    s = s.replace("ε²", "$\\varepsilon^2$")
    s = re.sub(r"[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "$_{" + m.group(0).translate(SUB) + "}$", s)
    s = re.sub(r"[⁻⁰¹²³⁴⁵⁶⁷⁸⁹⁺]+", lambda m: "$^{" + m.group(0).translate(SUP) + "}$", s)
    s = s.replace("%", "\\%")
    s = s.replace("&", "\\&")
    s = s.replace("#", "\\#")
    # straight quotes -> TeX quotes (paired, ASCII input)
    out, open_q = [], True
    for ch in s:
        if ch == '"':
            out.append("``" if open_q else "''")
            open_q = not open_q
        else:
            out.append(ch)
    return "".join(out)

for k in legs:
    legs[k] = cap_prose(legs[k])

# ---- overfull pass: breakable \texttt, wrapped URLs ----
tex = re.sub(r"\\texttt\{([^}]+)\}", r"\\texttt{\\seqsplit{\1}}", tex)
tex = re.sub(r"https?://[^\s\)\]\}]+", lambda m: "\\url{" + m.group(0) + "}", tex)
tex = re.sub(r"(events\.iarc\.who\.int/[^\s\)\}]+)",
             lambda m: "\\url{" + m.group(1) + "}", tex)
# trim trailing punctuation swallowed by the URL wrap
tex = re.sub(r"\\url\{([^}]*?)([,;])\}", r"\\url{\1}\2", tex)
# breakable residue chains, type lists and DOIs (URL spans protected)
url_segs = re.split(r"(\\url\{[^}]*\})", tex)
url_segs = [u if u.startswith("\\url") else
            re.sub(r"(?<=[A-Z0-9])/(?=[A-Z]{3}\d)", r"/\\allowbreak ", u) for u in url_segs]
url_segs = [u if u.startswith("\\url") else
            re.sub(r"(?<=\d)/(?=\d)", r"/\\allowbreak ", u) for u in url_segs]
tex = "".join(url_segs)
tex = re.sub(r"doi:[A-Za-z0-9\./\-]+", lambda m: "\\url{" + m.group(0) + "}", tex)
# ---- longtable -> tabular conversion (pandoc's longtable+minipage renders broken here) ----
def convert_longtables(tx):
    def conv(m):
        blk = m.group(0)
        fracs = [float(f) for f in re.findall(r"\\real\{([\d.]+)\}", blk)]
        spec = re.search(r"\\begin\{longtable\}\[\]\{@\{\}(.*?)@\{\}\}", blk, re.S)
        if not fracs or not spec:
            return blk  # leave untouched
        total_cm = 16.2
        widths = [f * total_cm for f in fracs]
        # ledger table: content-weighted widths (Defect/Detected-by/Consequence need room)
        if "Detected by" in blk and "Defect" in blk:
            widths = [0.8, 5.0, 3.0, 4.4, 3.0]
        colspec = "@{}" + "".join(f"p{{{w:.2f}cm}}" for w in widths) + "@{}"
        # drop longtable scaffolding
        blk = re.sub(r"\\begin\{longtable\}\[\]\{@\{\}.*?@\{\}\}\n", "", blk, count=1, flags=re.S)
        blk = re.sub(r"\\end\{longtable\}", "", blk)
        blk = blk.replace("\\toprule\\noalign{}\n", "\\toprule\n")
        blk = blk.replace("\\midrule\\noalign{}\n", "\\midrule\n")
        blk = blk.replace("\\bottomrule\\noalign{}\n", "\\bottomrule\n")
        blk = re.sub(r"\\endhead\n|\\endlastfoot\n", "", blk)
        # strip minipage cell wrappers
        blk = re.sub(r"\\begin\{minipage\}\[b\]\{\\linewidth\}(\\raggedright|\\raggedleft)\n?", "", blk)
        blk = blk.replace("\\end{minipage}", "")
        return ("\\begin{table}[H]\n\\centering\n\\small\n\\begin{tabular}{" + colspec + "}\n"
                + blk.strip() + "\n\\end{tabular}\n\\end{table}\n\n")
    return re.sub(r"\\begin\{longtable\}.*?\\end\{longtable\}", conv, tx, flags=re.S)

tex = convert_longtables(tex)

def figfloat(key, files, width="0.85\\textwidth"):
    body = "\\begin{figure}[htbp]\n\\centering\n"
    if len(files) == 1:
        body += f"\\includegraphics[width={width}]{{{files[0]}}}\n"
    else:
        body += ("\\begin{minipage}[t]{0.48\\textwidth}\\centering\n"
                 f"\\includegraphics[width=\\textwidth]{{{files[0]}}}\n"
                 "\\end{minipage}\\hfill\n"
                 "\\begin{minipage}[t]{0.48\\textwidth}\\centering\n"
                 f"\\includegraphics[width=\\textwidth]{{{files[1]}}}\n"
                 "\\end{minipage}\n")
    body += f"\\caption{{{legs[key]}}}\n\\end{{figure}}\n\n"
    return body

# insertion anchors: locate the paragraph containing each callout, insert after it
def insert_after_para(tag, anchor, block):
    global tex
    i = tex.find(anchor)
    if i < 0:
        fails.append(f"[float {tag}] anchor not found")
        return
    # paragraph end = end of the line + blank line
    j = tex.find("\n\n", i)
    if j < 0:
        j = tex.find("\n", i)
        j = j + 1 if j > 0 else i
    else:
        j = j + 2
    tex = tex[:j] + block + tex[j:]

insert_after_para("fig1", "\\textbf{Figure 1} summarises", figfloat("1", ["fig1.pdf"]))
insert_after_para("fig2", "\\textbf{Figure 2B} --- one-vs-rest AUC",
                  figfloat("2", ["fig2a.pdf", "fig2b.pdf"]))
insert_after_para("fig3", "\\textbf{Figure 3} --- panels A and B are supported by data now",
                  figfloat("3", ["fig3.pdf"]))
insert_after_para("fig4", "\\textbf{Figure 4} --- (A) start-pose engagement",
                  figfloat("4", ["fig4.pdf"]))
insert_after_para("fig5", "\\textbf{Figure 5} --- per-position lineage coherence",
                  figfloat("5", ["fig5.pdf"]))
insert_after_para("fig6", "\\textbf{Figure 6} --- (A) ligand RMSD from the docked pose",
                  figfloat("6", ["fig6.pdf"]))

if fails:
    print("FAILED:", *fails, sep="\n  ")
    sys.exit(1)

open(OUT, "w", encoding="utf-8").write(tex)
print("OK ->", OUT, len(tex), "chars")
