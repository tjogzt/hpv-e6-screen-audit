## Supplementary Information

**Table S1 — Cluster-level Kruskal-Wallis tests at both units of analysis (full twelve-feature table; `code/08_clade_signature_descriptive.py`, `results/08_feature_kruskal.csv`, `results/08_feature_kruskal_typelevel.csv`).**

| Feature | H (seq, n = 524) | $\varepsilon^2$ (seq) | q (seq) | H (type, n = 45) | $\varepsilon^2$ (type) | q (type) |
|---|---:|---:|---:|---:|---:|---:|
| isoelectric_point | 164.8 | 0.303 | 2.3 × 10$^{-30}$ | 38.9 | **0.854** | 8.3 × 10$^{-5}$ |
| positive_charged | 206.8 | 0.385 | 7.3 × 10$^{-39}$ | 38.2 | 0.836 | 8.3 × 10$^{-5}$ |
| net_charge | 160.8 | 0.295 | 1.2 × 10$^{-29}$ | 37.6 | 0.816 | 8.3 × 10$^{-5}$ |
| hydrophobicity | 220.2 | 0.411 | 2.3 × 10$^{-41}$ | 36.0 | 0.770 | 1.2 × 10$^{-4}$ |
| negative_charged | 178.2 | 0.329 | 4.9 × 10$^{-33}$ | 34.9 | 0.740 | 1.5 × 10$^{-4}$ |
| length | 139.3 | 0.253 | 2.5 × 10$^{-25}$ | 28.3 | 0.551 | 1.7 × 10$^{-3}$ |
| turn_propensity | 112.8 | 0.202 | 5.9 × 10$^{-20}$ | 24.7 | 0.448 | 5.7 × 10$^{-3}$ |
| molecular_weight | 108.2 | 0.193 | 4.1 × 10$^{-19}$ | 23.8 | 0.422 | 7.0 × 10$^{-3}$ |
| sheet_propensity | 108.7 | 0.194 | 3.6 × 10$^{-19}$ | 20.4 | 0.325 | 2.1 × 10$^{-2}$ |
| helix_propensity | 149.4 | 0.273 | 2.4 × 10$^{-27}$ | 17.6 | 0.245 | 4.9 × 10$^{-2}$ |
| instability_index | 103.9 | 0.185 | 2.8 × 10$^{-18}$ | 15.0 | 0.172 | 0.099 (n.s.) |
| aromaticity | 57.0 | 0.093 | 5.0 × 10$^{-9}$ | 11.8 | 0.079 | 0.226 (n.s.) |

**Table S2 — Retention-threshold sensitivity of the corrected screen (`code/52_threshold_sensitivity.py`, `results/52_threshold_sensitivity.csv`).** Hard-gate verdicts per candidate at retention thresholds {250, 400, 500, 600, 750} of 1001 frames, zinc gate fixed (pass rate ≥ 0.95). At the pre-specified 500-frame threshold: 12/14 UNSTABLE, 2/14 MARGINAL, 0/14 STABLE. Seven of fourteen candidates change verdict across the scan (all UNSTABLE↔MARGINAL except CHEMBL848, STABLE only at 250 frames); no candidate is STABLE at 500 frames or above. The archived `ctrl_tier` column is reproduced in 47/48 runs (single rounding boundary, §3.8).

**Table S3 — GaMD per-replica details (`results/gamd_v2/`, `code/42_gamd_analyse.py`, `code/43_gamd_reweight.py`).** Protocol per replica: 0.2 ns conventional preparation + 2 ns conventional MD + 0.4 ns boost preparation + 2 ns boost equilibration + 100 ns production (dual boost, igamd = 3, σ$_{0}$ = 0.25 kcal/mol for potential and dihedral; C-rescale NPT, 300 K; `nstcalcenergy = 1`). Reweighting diagnostics (all nine replicas fail the pre-specified criteria): $\beta\cdot\sigma_{\Delta V}$ 1.11–1.29 (ceiling 1.5); Kish effective sample size 0.15–3.7% of frames (floor 15%); cumulant-vs-exponential-average disagreement above 1 kcal/mol in 3/9 (up to 1.40). Interface-superposed ligand RMSD (Cα of the 24 E6AP LxxLL-interface residues; interface-region Cα RMSD in the global frame 8.1–18.6 Å): in the replicas that stayed at the interface (2/3 CHEMBL848, 2/3 CHEMBL1129, 1/3 LxxLL), means 6.01–6.07 Å (CHEMBL848), 9.23–11.58 Å (CHEMBL1129), 8.88 Å (LxxLL); the remaining replicas left the interface frame (mean RMSD 52.2–75.5 Å) but, with one exception, stayed in contact with the protein surface. Three-state decomposition (pose retained ≤ 4 Å / displaced but in contact / fully detached, % of production frames per replica): CHEMBL848 (8/8/1)/(92/92/77)/(0/0/21), CHEMBL1129 (0/0/0)/(100/99/100)/(0/1/0), LxxLL (25/0/0)/(75/100/100)/(0/0/0); sustained dissociation into solvent only in CHEMBL848 replica 3 (21% of frames), all other replicas ≤1%. Interface occupancy (aggregation convention of §3.9): per-replica means CHEMBL848 0.394/0.402/0.100, CHEMBL1129 0.428/0.247/0.368, LxxLL 0.829/0.823/0.814; highest-occupancy residues VAL53/LEU50/CYS51/LEU67/TYR70/VAL62 (0.69–0.71, CHEMBL848), ARG131/LEU50/CYS51/LEU67/GLN107/TYR70 (0.64–0.83, CHEMBL1129), TYR32/LEU50/CYS51/ARG131/TYR70/VAL53 (1.00, LxxLL) — all within the E6AP LxxLL interface.

