#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# 56_manuscript_number_audit.py — Round-3 pre-submission number audit.
#
# Asserts that key numbers quoted in manuscript/merged_manuscript_v2.md match
# the values computed from the archived source files (CSV/JSON). Round-2 numbers
# come from the 51/52/53 outputs. Failures are printed with source-of-truth values.
#
# Exit code 0 = all checks passed.

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

AUDIT = Path("/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit")
REBUILD = Path("/Users/taozhu/my researches/HPV_structure/rebuild_20261025")
MS = (AUDIT / "manuscript" / "merged_manuscript_v2.md").read_text(encoding="utf-8")

fails = []
checks = []


def ok(cond, label, detail=""):
    checks.append((bool(cond), label, detail))
    if not cond:
        fails.append(f"{label} :: {detail}")


def has(pattern, label):
    ok(re.search(pattern, MS, re.IGNORECASE) is not None, label, f"pattern not found: {pattern}")


def fmt(v, nd=2):
    return f"{v:.{nd}f}".rstrip("0").rstrip(".")


# ---------- Part A: data cleaning ----------
dec = pd.read_csv(AUDIT / "results" / "02_ml_taxonomy_audit.csv")
ok(len(dec) == 878, "878 records", f"dec rows={len(dec)}")
ok((dec.decision == "retain").sum() == 524, "524 retained", f"{(dec.decision=='retain').sum()}")
ok((dec.decision == "exclude").sum() == 321, "321 excluded", f"{(dec.decision=='exclude').sum()}")
ok((dec.decision == "review").sum() == 33, "33 review", f"{(dec.decision=='review').sum()}")
clean = pd.read_csv(REBUILD / "data" / "02_dataset_clean.csv")
ok(len(clean) == 524, "clean 524", f"{len(clean)}")
ok(clean.hpv_type.nunique() == 45, "45 types", f"{clean.hpv_type.nunique()}")
ok((clean.risk_level == "high_risk").sum() == 429, "429 HR", f"{(clean.risk_level=='high_risk').sum()}")
ok((clean.risk_level == "low_risk").sum() == 95, "95 LR", f"{(clean.risk_level=='low_risk').sum()}")

# ---------- Part A: KW tables (published CSVs) ----------
kw_t = pd.read_csv(AUDIT / "results" / "08_feature_kruskal_typelevel.csv")
for feat, eps in [("isoelectric_point", 0.854), ("positive_charged", 0.836),
                  ("net_charge", 0.816), ("hydrophobicity", 0.770),
                  ("negative_charged", 0.740), ("length", 0.551)]:
    v = float(kw_t.loc[kw_t.feature == feat, "epsilon2"].iloc[0])
    ok(abs(v - eps) < 0.001, f"type-level eps2 {feat}", f"csv={v:.3f} ms={eps}")

# ---------- Part A: IARC ----------
iarc = pd.read_csv(AUDIT / "results" / "09_iarc_risk_verification.csv")
evaluated = iarc[iarc.iarc_group.notna() & (iarc.iarc_group != "not evaluated")]
ok(len(evaluated) == 18, "IARC 18/45 evaluated", f"{len(evaluated)}")

# ---------- Part B: screen ----------
sc = pd.read_csv(AUDIT / "results" / "36_screen_full.csv")
ok(len(sc) == 48, "48 runs", f"{len(sc)}")
ok(sc.CHEMBL.str.replace("_pose\\d+$", "", regex=True).nunique() == 16, "16 ligands incl controls",
   f"{sc.CHEMBL.str.replace('_pose\\d+$','',regex=True).nunique()}")
zn = pd.to_numeric(sc.zn_mean_min4_dist, errors="coerce")
ok(np.allclose([zn.min(), zn.max()], [0.239, 0.241], atol=0.002), "Zn 0.239-0.241 nm",
   f"[{zn.min():.3f},{zn.max():.3f}]")
dmso = sc[sc.CHEMBL.str.startswith("DMSO")]
ok(dmso.kept_frac.max() <= 0.005, "DMSO <=0.005", f"{dmso.kept_frac.max():.4f}")
lxx = sc[sc.CHEMBL.str.startswith("LxxLL")]
ok(lxx.kept_frac.min() >= 0.214, "LxxLL >=0.215", f"{lxx.kept_frac.min():.5f}")

# tiers: reproduce counts
def tier(f):
    return "DMSO-like" if f <= 0.050 else ("LxxLL-like" if f >= 0.214 else "intermediate")
cand = sc[~sc.CHEMBL.str.startswith(("DMSO", "LxxLL"))].copy()
cand["lig"] = cand.CHEMBL.str.replace("_pose\\d+$", "", regex=True)
med = cand.groupby("lig").kept_frac.median()
tc = med.apply(tier).value_counts()
ok(tc.get("LxxLL-like", 0) == 3 and tc.get("intermediate", 0) == 4 and tc.get("DMSO-like", 0) == 7,
   "tiers 3/4/7", dict(tc))

# hard verdict at 500
cand["pass500"] = (cand.kept_frames >= 500) & (pd.to_numeric(cand.zn_pass_rate) >= 0.95)
hard = cand.groupby("lig").pass500.sum()
ok((hard == 3).sum() == 0 and (hard.between(1, 2)).sum() == 2 and (hard == 0).sum() == 12,
   "hard 0S/2M/12U", dict(hard))

# ---------- Part B: rescue energies ----------
resc = pd.read_csv(AUDIT / "results" / "39_rescue_deltaH.csv")
v848 = resc[resc.ligand.str.contains("848")]["delta_H_PB_kcal_mol"].dropna().astype(float)
ok(len(v848) == 3 and abs(v848.mean() + 18.39) < 0.01, "848 rescue -18.39", f"{v848.tolist()} {v848.mean():.2f}")

# ---------- Part B: engagement audit ----------
eng33 = pd.read_csv(AUDIT / "results" / "33_engagement_recomputed.csv")
pre = eng33[eng33.pose_replaced == True]["d_model1_A"]
ok(len(pre) == 3 and np.allclose(sorted(pre), sorted([9.16, 10.05, 9.47]), atol=0.02),
   "3 non-engaged poses 9.16/10.05/9.47", sorted(pre.tolist()))
post = eng33["d_selected_model_A"]
ok(np.allclose([post.min(), post.max()], [2.86, 3.45], atol=0.02), "post-rule 2.86-3.45",
   f"[{post.min():.2f},{post.max():.2f}]")

# ---------- Part B: bootstrap ----------
boot = json.loads((AUDIT / "results" / "50_tier_floor_bootstrap.json").read_text())
ci = boot.get("bootstrap", {})
lo, hi = (ci.get("floor_ci95") or [None, None])[:2]
ok(abs(lo - 0.215) < 1e-3 and abs(hi - 0.688) < 1e-3, "bootstrap CI [0.215,0.688]", f"[{lo},{hi}]")

# ---------- Part B: GaMD ----------
N = json.loads((AUDIT / "results" / "45_section39_numbers_gamd_v2.json").read_text())
occ = N["occ_if"]
ok(abs(occ["CHEMBL848"] - 0.30) < 0.02 and abs(occ["CHEMBL1129"] - 0.35) < 0.02
   and abs(occ["LxxLL"] - 0.82) < 0.02, "GaMD occupancy 0.30/0.35/0.82", occ)

# ---------- R2 additions ----------
s51 = pd.read_csv(AUDIT / "results" / "51_review33_sensitivity.csv")
tt = s51[s51.unit == "type-level"]
ok(abs(tt.deps2.abs().max() - 0.1627) < 0.001, "51 max|deps2| type 0.1627",
   f"{tt.deps2.abs().max():.4f}")
ss = s51[s51.unit == "sequence-level"]
ok(abs(ss.deps2.abs().max() - 0.0339) < 0.001, "51 max|deps2| seq 0.0339",
   f"{ss.deps2.abs().max():.4f}")
ok(tt.flip.sum() == 0 and ss.flip.sum() == 0, "51 no sig flips")

s53 = pd.read_csv(AUDIT / "results" / "53_metric_robustness.csv")
km = s53[s53.metric.str.contains("k-mer")]
ok(all(abs(r - 0.895) < 0.001 for r in km.ARI_vs_published), "53 ARI 0.90", km.ARI_vs_published.tolist())

s52 = pd.read_csv(AUDIT / "results" / "52_threshold_sensitivity.csv")
b = s52[(s52.threshold_frames == 500) & (~s52.ligand.isin(["DMSO", "LxxLL_peptide"]))]
ok((b.hard_verdict == "UNSTABLE").sum() == 12 and (b.hard_verdict == "MARGINAL").sum() == 2,
   "52 T=500 12U/2M", b.hard_verdict.value_counts().to_dict())
t848 = s52[(s52.ligand == "CHEMBL848")]
ok((t848.hard_verdict == "STABLE").sum() == 1, "52 848 STABLE once",
   t848.hard_verdict.tolist())

# ---------- manuscript text presence ----------
has(r"429 high-risk", "text: 429 high-risk")
has(r"leave-one-cluster-out", "text: LOCO")
has(r"0\.215, 0\.570, 0\.688", "text: LxxLL trio")
has(r"−115\.38 ± 0\.53|−115\.38±0\.53", "text: LxxLL dH")
has(r"2\.4–2\.8-fold", "text: GaMD occupancy ratio")
has(r"falsifies this screen", "text: boundary sentence")
has(r"evidence grade: qualitative", "text: GaMD grade")
has(r"10\.1016/j\.virol\.2013\.04\.026", "text: ref16 DOI fixed")
has(r"10\.1093/jnci/91\.14\.1211", "text: ref17 JNCI")
has(r"10\.1016/j\.compbiomed\.2008\.12\.005", "text: ref20 DOI fixed")
has(r"10\.1021/ct1002626", "text: ref22 DOI fixed")
has(r"10\.1016/0022-2836\(87\)90343-3", "text: ref24 DOI fixed")
has(r"10\.1016/j\.virol\.2013\.07\.018", "text: ref3 Burk fixed")

# ---------- report ----------
npass = sum(1 for c in checks if c[0])
print(f"PASS {npass}/{len(checks)}")
for cond, label, detail in checks:
    if not cond:
        print(f"  FAIL  {label} :: {detail}")
if fails:
    print("\nFAILURES:")
    for f in fails:
        print(" -", f)
    sys.exit(1)
print("ALL CHECKS PASSED")
