#!/usr/bin/env python3
# Script B — R4 citation renumbering to ACS order-of-appearance superscripts.
# 1) insert 8 missing in-text citations; 2) compute first-appearance order;
# 3) replace citation groups with pandoc superscripts ^n^; 4) rebuild reference list.
import re, sys

P = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit/manuscript/merged_manuscript_v2.md"
text = open(P, encoding="utf-8").read()
fails = []

def rep(old, new, tag, count=1):
    global text
    n = text.count(old)
    if n != count:
        fails.append(f"[{tag}] expected {count}, found {n}")
        return
    text = text.replace(old, new)

# ---- 1. insert missing citations (pure groups; Vina/4XR8/IARC handled later) ----
rep("**MM-PBSA:** MMPBSA.py,", "**MM-PBSA:** MMPBSA.py (Miller et al. 2012),", "B1")
rep("**Simulation:** GROMACS; energy minimisation",
    "**Simulation:** GROMACS (Abraham et al. 2015); energy minimisation", "B2")
rep("built from the ChEMBL web API (`molecule/search` endpoint",
    "built from the ChEMBL web API (Gaulton et al. 2017) (`molecule/search` endpoint", "B3")
rep("protein ff19SB; ligand GAFF2", "protein ff19SB (Tian et al. 2020); ligand GAFF2", "B4")
rep("converted with Open Babel.", "converted with Open Babel (O'Boyle et al. 2011).", "B5")
rep("we ran Gaussian accelerated molecular dynamics (GaMD) on the zinc-corrected",
    "we ran Gaussian accelerated molecular dynamics (GaMD) (Miao et al. 2015) on the "
    "zinc-corrected", "B6")
# 4XR8: insert citation into the existing parenthetical (mixed group, handled in step 3h)
rep("From 4XR8 (the E6\u2013E6AP\u2013p53 ternary complex; 4GIZ itself contains **no p53**)",
    "From 4XR8 (Martinez-Zapien et al. 2016; the E6\u2013E6AP\u2013p53 ternary complex; 4GIZ "
    "itself contains **no p53**)", "B7")
# Vina: append citation at sentence end (mixed group, handled in step 3h)
rep("AutoDock Vina (exhaustiveness 8, 9 poses per ligand, energy range 4.0 kcal/mol).",
    "AutoDock Vina (exhaustiveness 8, 9 poses per ligand, energy range 4.0 kcal/mol; "
    "Trott & Olson 2010).", "B8")
# ICTV sentence rewrite into a pure group
rep("Clusters mapped to official taxonomy (de Villiers et al. 2004; ICTV "
    "Betapapillomavirus reorganisation; Burk et al. 2013 high-risk superclade "
    "alpha-5/6/7/9/11).",
    "Clusters mapped to official taxonomy (de Villiers et al. 2004; Burk et al. 2013; "
    "ICTV MSL41); the high-risk superclade alpha-5/6/7/9/11 follows the Burk et al. "
    "definition.", "B9")

KEYS = {
    "Werness et al. 1990": 12, "Scheffner et al. 1990": 14, "Huibregtse et al. 1991": 13,
    "Moody & Laimins 2010": 15, "Vande Pol & Klingelhutz 2013": 16,
    "Beerheide et al. 1999": 17, "Baleja et al. 2006": 28, "Zanier et al. 2013": 6,
    "Cherry et al. 2013": 18, "Rietz et al. 2016": 29, "Rietz et al. 2026": 30,
    "Kim & Zhang 2006": 19, "Xu et al. 2020": 21, "Kim et al. 2009": 20,
    "de Villiers et al. 2004": 1, "Burk et al. 2013": 3, "ICTV MSL41": 2,
    "Peters et al. 2010": 22, "Li et al. 2013": 23, "Martinez-Zapien et al. 2016": 7,
    "Miao et al. 2015": 8, "Miller et al. 2012": 9, "Trott & Olson 2010": 10,
    "Abraham et al. 2015": 11, "Gaulton et al. 2017": 25, "Tian et al. 2020": 26,
    "O'Boyle et al. 2011": 27, "Cole & Danos 1987": 24,
}
# narrative keys (no year suffix patterns; handled by hand anchors)
NARR = {"IARC Monographs 100B": 4, "IARC Scientific Council report": 5}

# ---- 2. first-appearance order ----
first_pos = {}
for k in KEYS:
    p = text.find(k)
    if p < 0:
        fails.append(f"[order] key not found: {k}")
    else:
        first_pos[k] = p
for k in NARR:
    p = text.find(k)
    first_pos[k] = p if p >= 0 else 10**9

ordered = sorted(first_pos, key=lambda k: first_pos[k])
newnum = {k: i + 1 for i, k in enumerate(ordered)}
old2new = {KEYS[k]: newnum[k] for k in KEYS}
for k in NARR:
    old2new[NARR[k]] = newnum[k]
print("citation order:")
for k in ordered:
    print(f"  {newnum[k]:>2} <- old {KEYS.get(k, NARR.get(k))}  {k}")

# ---- 3a. pure parenthesized citation groups ----
def build_sup(nums):
    nums = sorted(nums)
    # compress consecutive runs
    parts, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        if j - i >= 2:
            parts.append(f"{nums[i]}\u2013{nums[j]}")
        else:
            parts.extend(str(x) for x in nums[i:j + 1])
        i = j + 1
    return "^" + ",".join(parts) + "^"

def group_repl(m):
    inner = m.group(1)
    tokens = [t.strip() for t in inner.split(";")]
    nums, ok = [], True
    for t in tokens:
        if t in KEYS:
            nums.append(newnum[t])
        else:
            ok = False
            break
    if not ok or not nums:
        return m.group(0)
    return build_sup(nums)

text = re.sub(r"\(([^()]*)\)", group_repl, text)

# ---- 3b. narrative "Burk et al. (2013)" ----
rep("Burk et al. (2013)", f"Burk et al.{build_sup([newnum['Burk et al. 2013']])}", "B-narr-burk")
rep("the Burk et al. definition", f"the ref. {build_sup([newnum['Burk et al. 2013']])} "
    "definition", "B-narr-def")

# ---- 3c. hand: IARC narrative ----
rep("IARC Monographs 100B as quoted by the IARC Scientific Council report",
    f"IARC Monographs 100B{build_sup([newnum['IARC Monographs 100B']])} as quoted by the "
    f"IARC Scientific Council report{build_sup([newnum['IARC Scientific Council report']])}",
    "B-iarc")

# ---- 3d. hand: mixed groups now carry a citation inside the parens ----
rep("(Martinez-Zapien et al. 2016; the E6\u2013E6AP\u2013p53 ternary complex",
    f"({build_sup([newnum['Martinez-Zapien et al. 2016']])}; the E6\u2013E6AP\u2013p53 "
    "ternary complex", "B-mz")
rep("energy range 4.0 kcal/mol; Trott & Olson 2010).",
    f"energy range 4.0 kcal/mol).{build_sup([newnum['Trott & Olson 2010']])}", "B-trott")

# ---- 3e. period before superscript: move citation after trailing period ----
text = re.sub(r"\^\.", ".\u2002", text)  # placeholder
text = re.sub(r"(\^[\d,\u2013]+\^)\.", r".\1", text)
text = text.replace(".\u2002", "^.")

# ---- 4. rebuild reference list in new order ----
lst_start = text.find("## 8. References")
lst_end = text.find("### Figure legends")
if lst_start < 0 or lst_end < 0:
    fails.append("[refs] reference section markers not found")
else:
    head = text[:lst_start]
    tail = text[lst_end:]
    block = text[lst_start:lst_end]
    entries = re.findall(r"^\d+\.\s(.*?)(?=^\d+\.\s|\Z)", block, re.M | re.S)
    print("reference entries found:", len(entries))
    assert len(entries) == 30, len(entries)
    # strip the trailing annotation marker retention: keep text as-is
    by_old = {i + 1: e.strip() for i, e in enumerate(entries)}
    new_block = "## 8. References\n\n"
    for new_i in range(1, 31):
        old_i = [o for o, n in old2new.items() if n == new_i]
        assert len(old_i) == 1, (new_i, old_i)
        new_block += f"{new_i}. {by_old[old_i[0]]}\n\n"
    text = head + new_block + tail

# ---- 5. verify: every ref cited, every citation resolves ----
cited = set()
for m in re.finditer(r"\^([\d,\u2013]+)\^", text):
    for part in m.group(1).split(","):
        if "\u2013" in part:
            a, b = part.split("\u2013")
            cited.update(range(int(a), int(b) + 1))
        else:
            cited.add(int(part))
print("cited set:", sorted(cited))
uncited = set(range(1, 31)) - cited
print("uncited:", sorted(uncited))
if uncited:
    fails.append(f"[refs] uncited after pass: {sorted(uncited)}")
dangling = cited - set(range(1, 31))
if dangling:
    fails.append(f"[refs] dangling citations: {sorted(dangling)}")

if fails:
    print("FAILED:", *fails, sep="\n  ")
    sys.exit(1)
open(P, "w", encoding="utf-8").write(text)
print("OK — citations renumbered; reference list rebuilt")
