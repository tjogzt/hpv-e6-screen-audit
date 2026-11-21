#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# 54_fig1_overview.R — Figure 1 (overview, Round-2 addition): the three-stage
# evidence structure of the study in one figure.
#   A. Data audit: 878 -> retain/exclude/review -> 45 types.
#   B. Pipeline audit: the 6+1 defect ledger of Table 1, with statuses.
#   C. Corrected screen: per-candidate median pose retention vs the two
#      control-calibrated lines (DMSO ceiling, LxxLL floor), 48-run batch 2.
#
# 输出：results/Fig1_overview.pdf
# 规范：cairo_pdf 直出目标尺寸；文字 7 pt（panel 标签 9 pt 加粗）；全英文；色盲友好调色板
#       （与 Fig4 一致：Zn 红 #B2182B / E6AP 蓝 #2166AC / p53 绿 #1B7837 / 灰 #8C8C8C / 紫 #762A83）。

set.seed(42)

AUDIT <- "/Users/taozhu/my researches/HPV_structure/hpv-e6-screen-audit"
OUT_PDF <- file.path(AUDIT, "results", "Fig1_overview.pdf")

col_red  <- "#B2182B"
col_blue <- "#2166AC"
col_grn  <- "#1B7837"
col_pur  <- "#762A83"
col_gray <- "#8C8C8C"

d <- read.csv(file.path(AUDIT, "results", "36_screen_full.csv"), stringsAsFactors = FALSE)
d$kept_frac <- as.numeric(d$kept_frac)
d$lig <- sub("_pose\\d+$", "", d$CHEMBL)
cand <- d[!d$lig %in% c("DMSO", "LxxLL_peptide"), ]
med <- aggregate(kept_frac ~ lig, data = cand, median)
tier_col <- function(x) ifelse(x <= 0.050, col_gray, ifelse(x >= 0.215, col_grn, col_blue))
med <- med[order(med$kept_frac), ]

cairo_pdf(OUT_PDF, width = 7.2, height = 3.7, pointsize = 7)
layout(matrix(1:3, nrow = 1), widths = c(1.12, 1.5, 1.0))
par(mar = c(2.2, 0.4, 2.4, 0.4), mgp = c(1.4, 0.3, 0), tck = -0.02)

# ---------------- Panel A: data audit ----------------
plot(NA, xlim = c(0, 10), ylim = c(0, 10), axes = FALSE, xlab = "", ylab = "")
mtext("A  Data audit", side = 3, line = 0.5, adj = 0, font = 2, cex = 9/7)

row_tag <- function(y, tag, txt, col) {
  rect(0.0, y - 0.55, 1.75, y + 0.55, col = adjustcolor(col, 0.14), border = col, lwd = 1)
  text(0.87, y, tag, cex = 0.85, font = 2, col = "#222222")
  for (i in seq_along(txt)) {
    text(2.0, y + (length(txt) + 1 - 2 * i) * 0.26, txt[i], adj = 0, cex = 0.82, col = "#222222")
  }
}

text(0.0, 9.9, "Source", adj = 0, font = 2, cex = 0.85, col = "#444444")
text(1.9, 9.9, "878 E6 records (50 types)", adj = 0, cex = 0.85, col = "#222222")
segments(0.0, 9.55, 9.9, 9.55, col = "#BBBBBB", lwd = 0.6)

row_tag(8.6, "retain", c("524 records, 45 types; 429 HR / 95 LR"), col_grn)
row_tag(7.1, "exclude", c("321 records: non-human 210; dual mismatch 95;", "accession-only 12, other 4"), col_red)
row_tag(5.6, "review", c("33 OS-missing records; 19 types, all in the", "retained set (sensitivity: Section 3.1)"), col_pur)
segments(0.0, 4.35, 9.9, 4.35, col = "#BBBBBB", lwd = 0.6)
text(0.0, 3.75, "Inferential", adj = 0, font = 2, cex = 0.85, col = "#444444")
text(1.9, 3.75, "unit = type (n = 45)", adj = 0, cex = 0.85, col = "#222222")
rect(0.0, 1.9, 9.9, 3.1, col = adjustcolor(col_blue, 0.10), border = col_blue, lwd = 1)
text(4.95, 2.65, "type-grouped CV | Kruskal-Wallis \u03b5\u00b2 | LOCO", cex = 0.82, col = "#222222")
text(4.95, 2.25, "risk labels are type-level attributes", cex = 0.8, col = "#444444")

# ---------------- Panel B: audit chain ----------------
plot(NA, xlim = c(0, 10), ylim = c(0, 10), axes = FALSE, xlab = "", ylab = "")
mtext("B  Pipeline audit (Table 1)", side = 3, line = 0.5, adj = 0, font = 2, cex = 9/7)

defects <- data.frame(
  id = 1:7,
  lab = c("start pose: undocked input\n(63-78 A centroid offset)",
          "ligand protonation / valence\n(aromatic ring mistyped)",
          "3/14 poses never engaged\n(9.2-10.5 A from receptor)",
          "dual-Zn gate unit error\n(2.8 A vs nm distances)",
          "non-bonded Zn model\n(Zn-S 9.97 A, fold lost)",
          "no controls in batch 1",
          "template mutations\n(F47R + 4C/4S set)"),
  status = c("fixed", "fixed", "fixed", "fixed", "fixed", "resolved", "declared"),
  stringsAsFactors = FALSE)
st_col <- c(fixed = col_grn, resolved = col_blue, declared = col_pur)
y <- seq(9.2, 1.0, length.out = 7)
for (i in seq_len(nrow(defects))) {
  text(0.0, y[i], sprintf("#%d", defects$id[i]), adj = 0, font = 2, cex = 1)
  text(0.6, y[i], defects$lab[i], adj = 0, cex = 0.82, col = "#222222")
  st <- defects$status[i]
  rect(8.4, y[i] - 0.38, 9.95, y[i] + 0.38,
       col = adjustcolor(st_col[[st]], 0.14), border = st_col[[st]], lwd = 1)
  text(9.18, y[i], st, cex = 0.85, col = "#222222")
}
arrows(0.05, 10.15, 9.9, 10.15, length = 0.08, lwd = 1)
text(4.9, 10.5, "none detectable by the archived pipeline itself", cex = 0.8, col = "#444444")

# ---------------- Panel C: corrected screen ----------------
plot(NA, xlim = c(0, 15.4), ylim = c(-0.2, 10.3), axes = FALSE, xlab = "", ylab = "")
mtext("C  Corrected screen (48 runs)", side = 3, line = 0.5, adj = 0, font = 2, cex = 9/7)

ys <- sqrt(med$kept_frac) * 10
for (i in seq_len(nrow(med))) {
  colr <- tier_col(med$kept_frac[i])
  rect(i - 0.42, 0, i + 0.42, ys[i], col = adjustcolor(colr, 0.55), border = colr, lwd = 0.8)
  text(i, -0.62, sub("CHEMBL", "", med$lig[i]), cex = 0.6, srt = 90, adj = 1)
}
abline(h = sqrt(0.050) * 10, col = col_gray, lty = 2, lwd = 1)
text(14.6, sqrt(0.050) * 10 + 0.3, "DMSO ceiling (0.05)", adj = 1, cex = 0.78, col = col_gray)
abline(h = sqrt(0.215) * 10, col = col_grn, lty = 2, lwd = 1)
text(14.6, sqrt(0.215) * 10 + 0.3, "LxxLL floor (0.215)", adj = 1, cex = 0.78, col = col_grn)
# controls
points(0.8, sqrt(0.003) * 10, pch = 18, cex = 1.1, col = col_gray)
text(1.05, sqrt(0.003) * 10 + 0.28, "DMSO", cex = 0.7, col = col_gray, adj = 0)
points(14.4, sqrt(0.570) * 10, pch = 17, cex = 1.1, col = col_grn)
text(14.15, sqrt(0.570) * 10 + 0.28, "LxxLL peptide", cex = 0.7, col = col_grn, adj = 1)
mtext("median retained fraction", side = 1, line = 1.5, cex = 0.9)
legend("topleft", legend = c("LxxLL-like (3)", "intermediate (4)", "DMSO-like (7)"),
       fill = adjustcolor(c(col_grn, col_blue, col_gray), 0.55),
       border = c(col_grn, col_blue, col_gray), bty = "n", cex = 0.78)
text(15.3, -0.62, "0/14 stable in 3/3 replicas (500-frame gate)", cex = 0.75, col = col_red, adj = 1)

dev.off()
cat("Fig1_overview.pdf written:", OUT_PDF, "\n")
