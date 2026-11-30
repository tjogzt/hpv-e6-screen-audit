#!/usr/bin/env python3
# R4 edits — applies the JCIM stats-review checklist to merged_manuscript_v2.md
# All replacements assert an exact match count; any mismatch aborts before writing.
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

# ---- A1: abstract rewrite (structured -> single paragraph, <=250 words) ----
ABS_NEW = ("No small-molecule HPV16 E6 inhibitor has reached the clinic, virtual screens "
"concentrate on one 4GIZ-derived construct, and E6 sequence classifiers report \u226596% "
"accuracy although risk labels are type-level and E6 is phylogenetically structured, so "
"lineage separation can masquerade as risk prediction. We audited 878 E6 records (524 "
"retained, 45 types) and tested twelve physicochemical descriptors at sequence and type "
"units under type-grouped cross-validation. We rebuilt an archived docking-to-MD screen of "
"14 ChEMBL ligands in the E6AP-interface pocket: three 20 ns replicas per complex with DMSO "
"and LxxLL controls (48 runs) under a dual-zinc gate, MM-PBSA re-scoring of gate-passing "
"complexes, and an exploratory GaMD check (9 \u00d7 100 ns). The dual-zinc scaffold is "
"invariant in all 45 type consensus sequences (27/524 records lack two complete units; no "
"type affected). Ten of twelve descriptors differ across clusters at the type level "
"(largest \u03b5\u00b2 = 0.85), yet type-grouped discrimination falls to AUC "
"0.484\u20131.000 from 0.958\u20131.000: the descriptors encode lineage, largely "
"within-type. The screen is negative: an initial 42-run batch failed its zinc audit and was "
"withdrawn; in the corrected batch 0/14 candidates are stable under the pre-specified gate, "
"and of the three that reach the positive-control retention range only one shows internally "
"consistent exploratory energetics; the GaMD check recovered no docked pose (evidence grade: "
"qualitative). The contribution is methodological: an audit chain that caught six pipeline "
"defects invisible to the archived pipeline, controls that exposed an over-strict gate, and "
"a quantified lineage confound. E6 classifiers on type-level labels are lineage-signature "
"models; single-structure E6 screens need pre-registered structural-validity gates.")
wc = len(re.findall(r"[A-Za-z0-9][A-Za-z0-9'\u2013\u2014\-\./%\u2265]+", ABS_NEW))
print(f"new abstract word count: {wc}")
assert wc <= 250, "abstract still over 250 words"

start = "**Background.** No small-molecule E6 inhibitor has reached the clinic."
end = "single-structure E6 screens need pre-registered structural-validity gates."
m = re.search(re.escape(start) + r".*?" + re.escape(end), text, re.S)
if not m:
    fails.append("[A1] abstract span not found")
else:
    text = text[:m.start()] + ABS_NEW + text[m.end():]

# ---- A2: table header ----
rep("\u0394H_PB mean \u00b1 SD (kcal/mol)",
    "\u0394H_PB per gate-passing replica (kcal/mol)", "A2")

# ---- A3: n=1 note appended ----
rep("- **NA in the \u0394H column means that no replica of that ligand cleared the hard "
    "500/1001-frame gate**, not that the ligand is inactive; where a rescue value was recovered "
    "offline it is given in parentheses and in the table below.",
    "- **NA in the \u0394H column means that no replica of that ligand cleared the hard "
    "500/1001-frame gate**, not that the ligand is inactive; where a rescue value was recovered "
    "offline it is given in parentheses and in the table below. Single \u0394H_PB values are "
    "single replicas, not means; mean \u00b1 SD is given only where at least two replicas "
    "contribute.", "A3")

# ---- A4: bootstrap resampling-unit phrase ----
rep("A nonparametric bootstrap over the three control replicas (100 000 resamples, seed 42",
    "A nonparametric bootstrap resampling the three control-replica values with replacement "
    "(100 000 resamples, seed 42", "A4")

# ---- A5: kept -> retained fraction ----
rep("kept fraction 0.214785", "retained fraction 0.214785", "A5")

# ---- A6: cite Table S2 ----
rep("the 500-frame rule is retained as the pre-specified gate. The control-calibrated tiers",
    "the 500-frame rule is retained as the pre-specified gate (Table S2). The "
    "control-calibrated tiers", "A6")

# ---- A7: cite Table S3 ----
rep("per-replica diagnostics in Supplementary Information",
    "per-replica diagnostics in Table S3", "A7")

# ---- A8: expand LOCO in data availability ----
rep("cross-k robustness and LOCO evaluability",
    "cross-k robustness and leave-one-cluster-out (LOCO) evaluability", "A8")

# ---- A9: Discussion integration paragraph ----
rep("## 5. Limitations\n",
    "**The two parts join at the verdict.** Part A supplies the validity premise for Part B: "
    "type-level variation is lineage-structured but does not concentrate at the druggable "
    "interfaces, so a single 4GIZ-based construct is a defensible first-pass approximation \u2014 "
    "and it is exactly under that approximation that the audited screen returns a negative "
    "result with controls on both sides of the scale. Neither part carries the other's weight: "
    "the lineage confound shows why published classifier accuracies overstate risk prediction, "
    "and the audited screen shows what a pre-registered negative verdict looks like in practice "
    "for this pocket. Together they argue that E6 campaigns should report both the "
    "construct-validity premise and the control calibration of their acceptance rules.\n\n"
    "## 5. Limitations\n", "A9")

# ---- A10: ICTV ref with MSL41 ----
rep("International Committee on Taxonomy of Viruses (ICTV). Papillomaviridae taxonomy, "
    "current MSL (Betapapillomavirus 1\u20136 reorganisation used for the species mapping in "
    "\u00a72.3). https://ictv.global (accessed 2026-10-25; MSL release identifier not recorded "
    "at access time)",
    "International Committee on Taxonomy of Viruses (ICTV). Papillomaviridae taxonomy, Master "
    "Species List 41 (2025\u20132026 release; Betapapillomavirus 1\u20136 reorganisation used "
    "for the species mapping in \u00a72.3). https://ictv.global, archived at "
    "doi:10.5281/zenodo.19154110 (accessed 2026-10-25)", "A10")

# ---- A11: Rietz article number ----
rep("*Proc Natl Acad Sci USA*. 2026;123. doi:10.1073/pnas.2606213123",
    "*Proc Natl Acad Sci USA*. 2026;123:e2606213123. doi:10.1073/pnas.2606213123", "A11")

# ---- A12: Huibregtse DOI ----
rep("1991;10(13):4129-4135.", "1991;10(13):4129-4135. doi:10.1002/j.1460-2075.1991.tb04990.x",
    "A12")

# ---- A13: intro grouped-CV motivation sentence ----
rep("Two structural facts temper any such figure: risk is a **type-level** attribute, and E6 "
    "sequences are phylogenetically structured \u2014 a classifier that separates lineages will "
    "appear to predict risk.",
    "Two structural facts temper any such figure: risk is a **type-level** attribute, and E6 "
    "sequences are phylogenetically structured \u2014 a classifier that separates lineages will "
    "appear to predict risk. Evaluations that do not group folds by type therefore measure "
    "within-type repetition as much as between-type signal.", "A13")

# ---- A14: strip figure filenames from in-text figure lines ----
rep("(`Fig3A_clade_signature_heatmap.pdf`).", ".", "A14a")
rep("(`Fig3B_cluster_discriminability.pdf`; light bars ungrouped, dark bars type-grouped, "
    "single-type clusters annotated)", "(light bars ungrouped, dark bars type-grouped, "
    "single-type clusters annotated)", "A14b")
rep("**Figure 5** \u2014 drawn now (`results/Fig4_lineage_conservation.pdf`): per-position "
    "lineage coherence along the E6 sequence with the functional sites marked, and the "
    "interface-vs-background comparison with permutation p and post-hoc power.",
    "**Figure 5** \u2014 per-position lineage coherence along the E6 sequence with the "
    "functional sites marked, and the interface-vs-background comparison with permutation p "
    "and post-hoc power.", "A14c")

# ---- A15: rewrite the figure-legend block (drop Source lines and filenames) ----
old_leg_start = "### Figure legends (current + planned)"
m = re.search(re.escape(old_leg_start) + r".*$", text, re.S)
if not m:
    fails.append("[A15] legend block not found")
else:
    text = text[:m.start()]

LEG = """
### Figure legends

**Figure 1.** Overview of the study's three-stage evidence structure. **(A)** Data audit: the 878-record input resolved into 524 retained (45 types; 429 high-risk / 95 low-risk), 321 excluded (non-human 210; dual description/accession type mismatch 95; accession-only 12; other 4) and 33 records held for review (19 types, all in the retained set; documented sensitivity in \u00a73.1); the inferential unit throughout Part A is the type (n = 45). **(B)** The six-plus-one pipeline audit ledger of Table 1 with the status of each defect (fixed / resolved / declared); none was detectable by the archived pipeline itself. **(C)** The corrected screen (batch 2, 48 runs): median pose retention per candidate against the control-calibrated lines (DMSO ceiling 0.05, LxxLL floor 0.215), tiered as LxxLL-like (3), intermediate (4) and DMSO-like (7); 0/14 candidates stable in 3/3 replicas under the 500-frame gate.

**Figure 2A.** Physicochemical signatures of HPV E6 sequence-similarity clusters. Rows: 12 physicochemical features; columns: 10 clusters (C1\u2013C10); cells: row-wise z-scores of per-cluster medians.

**Figure 2B.** One-vs-rest discriminability per cluster (AUC, 5-fold stratified CV, balanced logistic regression, scaler inside pipeline). Clusters with < 5 sequences not evaluable. Dashed line: AUC = 0.5.

**Figure 3.** Zinc-site integrity and pose retention in the corrected screen (batch 2, 48 runs: 14 candidates + DMSO + LxxLL peptide, 3 replicas each). **(A)** Per-run pose retention (fraction of 1001 frames with ligand heavy-atom RMSD < 4 \u00c5 after protein-backbone fitting), ordered by median; dashed line: pre-specified 500-frame threshold (0.499); dotted line: positive-control floor (0.215, the LxxLL minimum), making the calibration gap visible; red points are above the hard threshold, median per ligand shown as a dark tick. **(B)** Mean distance from each Zn\u00b2\u207a to its four nearest cysteine S atoms per run (0.239\u20130.241 nm) with the crystal-template reference band (0.226\u20130.236 nm) marked \u2014 the batch-2 counterpart of the batch-1 failure (median 0.997 nm, not shown).

**Figure 4.** Start-pose audit and MM-PBSA re-scoring. **(A)** Minimum heavy-atom distance from each docked pose to the receptor, before (MODEL 1) and after applying the uniform \u22643.6 \u00c5 engagement rule; the three non-engaged poses (9.16 / 10.05 / 9.47 \u00c5, recomputed from coordinates) and their MODEL 2 replacements (3.12\u20133.36 \u00c5) are labelled, with the \u22643.6 \u00c5 threshold marked. **(B)** Per-replica \u0394H_PB (PB-only, strict parser) for candidates only: gate-passing replicas (blue: CHEMBL1129 \u22129.24; CHEMBL235668 +4.34) and exploratory rescue values for replicas that exceed the positive-control floor but fall short of the 500-frame gate (green squares: CHEMBL848 \u221215.91 / \u221219.54 / \u221219.72; CHEMBL717 \u221218.69; CHEMBL184 \u221211.20; CHEMBL320775 \u22128.67; CHEMBL1129 \u22128.36; CHEMBL235668 \u22125.18; CHEMBL4650485 \u22124.10); the retracted \u221214.58 kcal/mol value for CHEMBL46917 is annotated and struck through. **(C)** The two controls on their own y-scale (annotated in-panel), because the peptide's \u2248\u2212115 kcal/mol would otherwise flatten panel B: LxxLL hard-gate replicas \u2212115.75 / \u2212115.01 and rescued replica \u2212110.24; DMSO is shown as \"not scored\".

**Figure 5.** Lineage conservation of the functional sites defined in \u00a72.5c. **(A)** Per-position lineage coherence (\u00a73.7b) plotted against E6 sequence position (UniProt P03126, 30\u2013150), coloured by site class \u2014 E6AP LxxLL interface, p53 interface, their overlap, and background; the eight zinc-coordination positions are marked as red diamonds at the top because they are invariant (coherence undefined) \u2014 cysteine in all 45 type consensus sequences. Dashed line: background median. **(B)** Distribution of lineage coherence for the E6AP interface, p53 interface and background positions (invariant positions excluded); Mann-Whitney U with permutation p (9999 permutations, seed 42) and post-hoc power annotated.

**Figure 6.** Exploratory GaMD check of the two nominated candidates and the LxxLL positive control on the single HPV16 E6 structure (3 \u00d7 100 ns per system; dual boost, \u03c3\u2080 = 0.25 kcal/mol). **(A)** Ligand RMSD from the docked pose after superposition on the C\u03b1 atoms of the 24 E6AP LxxLL-interface residues, one trace per replica (square-root ordinate; dashed line, 4 \u00c5). **(B)** Per-residue contact occupancy in the boosted ensemble (one point per residue, replica mean); purple ticks mark the interface residues and the inset gives their mean occupancy for each system. **(C)** Three-state decomposition of every replica's production frames into pose retained (RMSD \u2264 4 \u00c5), displaced but in contact, and fully detached. No quantitative free-energy profile is shown because boost reweighting failed its pre-specified criteria (effective sample size \u2264 3.7% of frames); all panels are reweighting-free.
"""
text = text.rstrip() + "\n" + LEG

if fails:
    print("FAILED:", *fails, sep="\n  ")
    sys.exit(1)

open(P, "w", encoding="utf-8").write(text)
print("OK — all A-edits applied")
