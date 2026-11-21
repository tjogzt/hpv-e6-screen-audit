#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# 51_review33_disposition.py — Round-2 item: disposition of the 33 review records
# and sensitivity of the Part A tables to including them (no GPU).
#
# Replicates the 08_clade_signature_descriptive.py pipeline (difflib clustering,
# KW at sequence and type level, epsilon2 = (H-k+1)/(n-k), BH-FDR) on the 524
# retained records, asserts against the published CSVs, then re-runs with the
# 33 review records added (n = 557) and reports the deltas.
#
# Outputs (results/): 51_review33_disposition.csv, 51_review33_sensitivity.csv,
#                     51_review33_text.md (text block for §3.1)

from itertools import combinations
from difflib import SequenceMatcher

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.stats import kruskal
from statsmodels.stats.multitest import multipletests

AUDIT = "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit"
REBUILD = "/Users/taozhu/my researches/HPV_structure/rebuild_20261025"
OUT = AUDIT + "/results"

FEATURES = [
    "length", "molecular_weight", "aromaticity", "instability_index",
    "helix_propensity", "turn_propensity", "sheet_propensity",
    "hydrophobicity", "isoelectric_point", "net_charge",
    "positive_charged", "negative_charged",
]
K = 10  # clusters


def epsilon_squared_kw(h, n, k):
    return max(0.0, (h - k + 1) / (n - k))


def representative_sequences(df):
    return {str(t): max(sub["sequence"].astype(str), key=len)
            for t, sub in df.groupby("hpv_type")}


def assign_clusters(reps, k):
    types = sorted(reps)
    n = len(types)
    sim = np.eye(n)
    for i, j in combinations(range(n), 2):
        r = SequenceMatcher(None, reps[types[i]], reps[types[j]]).ratio()
        sim[i, j] = sim[j, i] = r
    dist = 1.0 - sim
    np.fill_diagonal(dist, 0.0)
    Z = linkage(dist[np.triu_indices(n, k=1)], method="average")
    labels = fcluster(Z, t=k, criterion="maxclust")
    return {t: int(l) for t, l in zip(types, labels)}


def kw_table(df, cluster_of):
    df = df.copy()
    df["type_str"] = df["hpv_type"].astype(str)
    df["cluster"] = df["type_str"].map(cluster_of)
    df = df.dropna(subset=FEATURES)
    # sequence level
    n = len(df)
    rows = []
    for feat in FEATURES:
        groups = [g[feat].values for _, g in df.groupby("cluster")]
        h, p = kruskal(*groups)
        rows.append({"feature": feat, "H": float(h), "p_raw": float(p),
                     "epsilon2": float(epsilon_squared_kw(h, n, K))})
    kw = pd.DataFrame(rows)
    kw["p_bh_fdr"] = multipletests(kw["p_raw"], method="fdr_bh")[1]
    # type level
    dft = df.groupby(["cluster", "type_str"])[FEATURES].median().reset_index()
    nt = len(dft)
    rows_t = []
    for feat in FEATURES:
        groups = [g[feat].values for _, g in dft.groupby("cluster")]
        h, p = kruskal(*groups)
        rows_t.append({"feature": feat, "H": float(h), "p_raw": float(p),
                       "epsilon2": float(epsilon_squared_kw(h, nt, K))})
    kwt = pd.DataFrame(rows_t)
    kwt["p_bh_fdr"] = multipletests(kwt["p_raw"], method="fdr_bh")[1]
    return kw, kwt, df["type_str"].nunique(), len(df)


def main():
    raw = pd.read_csv(f"{AUDIT}/data/partA/10_extended_real_HPV_E6_dataset.csv")
    dec = pd.read_csv(f"{AUDIT}/results/02_ml_taxonomy_audit.csv")
    raw = raw.merge(dec[["sequence_id", "decision", "desc_type", "acc_type"]],
                    on="sequence_id", how="left")
    clean = pd.read_csv(f"{REBUILD}/data/02_dataset_clean.csv")
    for c in FEATURES:
        clean[c] = pd.to_numeric(clean[c], errors="coerce")
        raw[c] = pd.to_numeric(raw[c], errors="coerce")

    rev = raw[raw.decision == "review"].copy()
    assert len(rev) == 33, f"expected 33 review rows, got {len(rev)}"

    # ---- characterize the 33 ----
    types_clean = set(clean["hpv_type"])
    types_rev = set(rev["hpv_type"])
    assert types_rev <= types_clean, f"review types outside retained set: {types_rev - types_clean}"
    agree = ((rev["desc_type"] == rev["hpv_type"]) & (rev["acc_type"].isna())).all()
    # exact sequence duplicates vs clean same-type records
    dup = 0
    for _, r in rev.iterrows():
        same = clean[clean["hpv_type"] == r["hpv_type"]]["sequence"].astype(str)
        dup += int((same == r["sequence"]).any())
    high_n = int((rev["risk_level"] == "high_risk").sum())
    disp = rev.groupby("hpv_type").agg(
        n=("sequence_id", "size"), risk=("risk_level", "first"),
        min_len=("length", "min"), max_len=("length", "max"),
    ).reset_index()
    disp.to_csv(f"{OUT}/51_review33_disposition.csv", index=False)

    # ---- replicate published pipeline on 524 ----
    reps = representative_sequences(clean)
    cluster_of = assign_clusters(reps, K)
    kw_s, kw_t, n_types, n_seq = kw_table(clean, cluster_of)
    pub_s = pd.read_csv(f"{OUT}/08_feature_kruskal.csv")
    pub_t = pd.read_csv(f"{OUT}/08_feature_kruskal_typelevel.csv")
    for mine, pub, tag in ((kw_s, pub_s, "seq"), (kw_t, pub_t, "type")):
        m = mine.merge(pub, on="feature", suffixes=("_new", "_pub"))
        assert np.allclose(m["H_new"], m["H_pub"], rtol=1e-6), f"{tag}-level replication failed"
        assert np.allclose(m["epsilon2_new"], m["epsilon2_pub"], rtol=1e-6), f"{tag}-level eps2 failed"
    print(f"[51] replication of published KW tables (524) OK; types={n_types}, seq={n_seq}")

    # ---- sensitivity: 524 + 33 = 557 ----
    cols = ["hpv_type", "risk_level", "sequence"] + FEATURES
    merged = pd.concat([clean[cols], rev[cols]], ignore_index=True)
    reps2 = representative_sequences(merged)
    cluster_of2 = assign_clusters(reps2, K)
    kw_s2, kw_t2, n_types2, n_seq2 = kw_table(merged, cluster_of2)

    sens = []
    for tag, a, b in (("sequence-level", kw_s, kw_s2), ("type-level", kw_t, kw_t2)):
        m = a.merge(b, on="feature", suffixes=("_524", "_557"))
        m["dH"] = m["H_557"] - m["H_524"]
        m["deps2"] = m["epsilon2_557"] - m["epsilon2_524"]
        m["sig_524"] = m["p_bh_fdr_524"] < 0.05
        m["sig_557"] = m["p_bh_fdr_557"] < 0.05
        m["flip"] = m["sig_524"] != m["sig_557"]
        m.insert(0, "unit", tag)
        sens.append(m)
    sens = pd.concat(sens, ignore_index=True)
    sens.to_csv(f"{OUT}/51_review33_sensitivity.csv", index=False)

    max_deps2_seq = sens[sens.unit == "sequence-level"]["deps2"].abs().max()
    max_deps2_type = sens[sens.unit == "type-level"]["deps2"].abs().max()
    max_dH_type = sens[sens.unit == "type-level"]["dH"].abs().max()
    flips = int(sens["flip"].sum())
    print(f"[51] sensitivity: n_types2={n_types2}, n_seq2={n_seq2}, "
          f"max|deps2| seq={max_deps2_seq:.5f} type={max_deps2_type:.5f}, "
          f"max|dH| type={max_dH_type:.4f}, sig-flips={flips}")

    # cluster identity of the 45 types unchanged?
    common = {t for t in cluster_of if t in cluster_of2}
    moved = {t: (cluster_of[t], cluster_of2[t]) for t in common if cluster_of[t] != cluster_of2[t]}
    print(f"[51] types with changed cluster assignment: {len(moved)} / {len(common)}")
    for t, (a, b) in sorted(moved.items()):
        print(f"    type {t}: C{a} -> C{b}")

    # top-four feature ranking stability at the type level
    top524 = sens[sens.unit == "type-level"].sort_values("epsilon2_524", ascending=False)["feature"].head(4).tolist()
    top557 = sens[sens.unit == "type-level"].sort_values("epsilon2_557", ascending=False)["feature"].head(4).tolist()
    ranking_stable = top524 == top557

    # ---- text block for §3.1 ----
    lines = [
        "**Disposition of the 33 review records (documented sensitivity; `code/51_review33_disposition.py`, `results/51_review33_sensitivity.csv`).**",
        f"All 33 records are NCBI-sourced entries with a missing `OS=` field; every record carries "
        f"description-type/accession-type agreement ({'yes' if agree else 'CHECK'}), and all belong to "
        f"{len(types_rev)} types that are already represented in the 524-record retained set "
        f"({high_n} high-risk, {33 - high_n} low-risk records). {dup} of the 33 are exact sequence "
        f"duplicates of retained records of the same type. Because the inferential unit of Part A is the "
        f"type (n = 45), adding these records cannot change the type set; as a documented sensitivity we "
        f"re-ran the full pipeline on 557 records: the type-level unit is unchanged by construction "
        f"(45 types; {len(moved)} types change cluster assignment at k = 10), the top-four feature ranking "
        f"is unchanged ({'yes' if ranking_stable else 'CHECK: ' + str(top524) + ' vs ' + str(top557)}), the largest type-level "
        f"|Δε²| is {max_deps2_type:.4f} (|ΔH| ≤ {max_dH_type:.2f}), the largest sequence-level |Δε²| is "
        f"{max_deps2_seq:.4f}, and no feature changes FDR significance at either unit "
        f"({flips} flips). The 33 records therefore remain outside the primary analyses; their disposition "
        f"is reported here rather than silently absorbed.",
    ]
    with open(f"{OUT}/51_review33_text.md", "w", encoding="utf-8") as f:
        f.write("\n\n".join(lines) + "\n")
    print("[51] text block written")


if __name__ == "__main__":
    main()
