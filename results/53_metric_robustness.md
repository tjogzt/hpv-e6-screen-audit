# 53 — Clustering robustness to the sequence-distance metric

Re-clustered the 45 type representatives (longest per type) at k = 10 under k-mer containment distances (k = 3, 5) and compared with the published difflib clustering.

| Metric | ARI vs published | Taxonomy purity | Matrix correlation (r) with difflib distance |
|---|---|---|---|
| difflib (published) | 1.000 | 0.800 | 1.000 |
| k-mer containment (k=3) | 0.895 | 0.756 | 0.852 |
| k-mer containment (k=5) | 0.895 | 0.756 | 0.687 |

**Reading.** The k-mer clusterings agree with the published difflib clustering at ARI 0.90 for both k = 3 and k = 5, and taxonomy purity is 0.76 under both k-mer distances (0.80 for the published difflib clustering). The lineage conclusion is therefore insensitive to the choice between a text-ratio and an exact k-mer distance at lineage scale; the clustering is not a phylogenetic reconstruction (already stated in §5) and should not be read as one.
