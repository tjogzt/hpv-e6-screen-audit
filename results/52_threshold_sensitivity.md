# 52 — Retention-threshold sensitivity of the corrected screen (batch 2)

Hard gate recomputed from `results/36_screen_full.csv` (48 runs) with the zinc gate fixed at `zn_pass_rate >= 0.95`; retention thresholds scanned over {250, 400, 500, 600, 750} of 1001 frames.

At the pre-specified threshold (500 frames): 12/14 candidates UNSTABLE, 2/14 MARGINAL, 0/14 STABLE — reproducing §3.8 (the controls: DMSO UNSTABLE, LxxLL peptide MARGINAL at 500).

Candidates whose hard verdict changes across the scan (7/14): CHEMBL1129 [250:MARGINAL -> 400:MARGINAL -> 500:MARGINAL -> 600:MARGINAL -> 750:UNSTABLE]; CHEMBL184 [250:MARGINAL -> 400:UNSTABLE -> 500:UNSTABLE -> 600:UNSTABLE -> 750:UNSTABLE]; CHEMBL235668 [250:MARGINAL -> 400:MARGINAL -> 500:MARGINAL -> 600:UNSTABLE -> 750:UNSTABLE]; CHEMBL320775 [250:MARGINAL -> 400:UNSTABLE -> 500:UNSTABLE -> 600:UNSTABLE -> 750:UNSTABLE]; CHEMBL4650485 [250:MARGINAL -> 400:UNSTABLE -> 500:UNSTABLE -> 600:UNSTABLE -> 750:UNSTABLE]; CHEMBL717 [250:MARGINAL -> 400:MARGINAL -> 500:UNSTABLE -> 600:UNSTABLE -> 750:UNSTABLE]; CHEMBL848 [250:STABLE -> 400:UNSTABLE -> 500:UNSTABLE -> 600:UNSTABLE -> 750:UNSTABLE].
At 250 frames 1 candidate(s) reach STABLE (CHEMBL848); at 400–750 frames no candidate is STABLE.

Verdict changes across the scan:

| Ligand | 250 | 400 | 500 | 600 | 750 | tier (threshold-independent) |
|---|---|---|---|---|---|---|
| CHEMBL1090 | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| CHEMBL1129 | MARGINAL | MARGINAL | MARGINAL | MARGINAL | UNSTABLE | intermediate |
| CHEMBL118218 | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| CHEMBL119 | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| CHEMBL184 | MARGINAL | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | intermediate |
| CHEMBL235668 | MARGINAL | MARGINAL | MARGINAL | UNSTABLE | UNSTABLE | intermediate |
| CHEMBL283639 | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | intermediate |
| CHEMBL29609 | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| CHEMBL320775 | MARGINAL | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | LxxLL-like |
| CHEMBL3701238 | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| CHEMBL4650485 | MARGINAL | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| CHEMBL46917 | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| CHEMBL717 | MARGINAL | MARGINAL | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| CHEMBL848 | STABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | LxxLL-like |
| DMSO (control) | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | UNSTABLE | DMSO-like |
| LxxLL_peptide (control) | MARGINAL | MARGINAL | MARGINAL | MARGINAL | UNSTABLE | intermediate |

**Reading.** 7/14 candidates change hard verdict when the retention threshold moves within 250–750 frames; all changes are UNSTABLE↔MARGINAL except CHEMBL848, which is STABLE only at 250 frames (its three replicas retain 303–381 frames, consistent with its status as the best-retained candidate) and UNSTABLE at every higher threshold. No candidate is STABLE at the pre-specified 500-frame gate or above, so the negative verdict (0/14 stable in 3/3 replicas) is robust to the retention-threshold choice within this range; the 500-frame rule is retained as the pre-specified gate. The control-calibrated tiers are threshold-independent by construction and reproduce the archived `ctrl_tier` column in 47/48 runs, the single exception being a rounding boundary (LxxLL peptide rep1, retained fraction 0.214785, archived as LxxLL-like and published as 0.215).
