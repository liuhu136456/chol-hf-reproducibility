## Figure 2 standalone renderer (from fig2_only.R, path fixed for CHOL project)
res_d   <- "D:/CHOL_Acidosis_Study/results"
figdir  <- "D:/CHOL_Acidosis_Study/manuscript/figures"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

render <- function(name, w, h, expr) {
  for (dev in c("png", "pdf")) {
    if (dev == "png") {
      png(file.path(figdir, paste0(name, ".png")), width = w, height = h,
          units = "in", res = 300, family = "sans")
    } else {
      pdf(file.path(figdir, paste0(name, ".pdf")), width = w, height = h, family = "sans")
    }
    eval.parent(substitute(expr))
    dev.off()
  }
}
panel_label <- function(x, y, lab, cex = 1.15) {
  text(x, y, lab, font = 2, cex = cex, adj = c(0, 1))
}

## Figure 2: gene sets, pathway enrichment and key-gene differential expression
## ===========================================================================
hyp_genes <- readLines(file.path(res_d, "hypoxia_genes.txt"))
fer_genes <- readLines(file.path(res_d, "ferroptosis_core_genes.txt"))
inter     <- intersect(hyp_genes, fer_genes)
kegg      <- read.csv(file.path(res_d, "step1/step1_enrichKEGG.csv"))
go_bp     <- read.csv(file.path(res_d, "step1/step1_enrichGO_BP.csv"))
go_mf     <- read.csv(file.path(res_d, "step1/step1_enrichGO_MF.csv"))
dea       <- read.csv(file.path(res_d, "step1b/step1b_333genes_cross_cohort_summary_3cohorts.csv"))
dea_tcga  <- read.csv(file.path(res_d, "step1b/step1b_DEA_TCGA_core.csv"))
dea_emtab <- read.csv(file.path(res_d, "step1b/step1b_EMTAB_333_333genes.csv"))

render("fig2_genesets_enrichment_dea_v2", 10.5, 7.2, {
  layout(matrix(1:6, 2, 3, byrow = TRUE))
  par(oma = c(0.4, 0.4, 0.4, 0.4))

  ## A: Venn
  par(mar = c(2, 2, 3, 1))
  plot.new(); plot.window(xlim = c(0, 10), ylim = c(0, 10))
  col_a <- rgb(0, 0.45, 0.7, 0.35); col_b <- rgb(0.84, 0.37, 0, 0.35)
  th <- seq(0, 2 * pi, length.out = 200)
  cx1 <- 4.15; cx2 <- 5.85; cy <- 5; r1 <- 3.0; r2 <- 2.75
  polygon(cx1 + r1 * cos(th), cy + r1 * sin(th), col = col_a, border = "#0072B2", lwd = 1.5)
  polygon(cx2 + r2 * cos(th), cy + r2 * sin(th), col = col_b, border = "#D55E00", lwd = 1.5)
  text(cx1 - 1.55, cy, "Hypoxia\n200", cex = 0.85)
  text(cx2 + 1.55, cy, "Ferroptosis\n143", cex = 0.85)
  text((cx1 + cx2) / 2, cy, "10", cex = 0.9, font = 2)
  text((cx1 + cx2) / 2, 1.0, "Overlap: ATF3, CDKN1A, FOS, HMOX1, HSPA5,\nJUN, LDHA, MT1E, PDK1, PKLR", cex = 0.58)
  panel_label(0.1, 9.7, "A")
  mtext("Gene sets", side = 3, line = 0.3, cex = 0.75)

  ## B: KEGG bubble (10 overlapping genes)
  par(mar = c(4.0, 2.2, 3, 0.5))
  kegg8 <- head(kegg[order(kegg$p.adjust), ], 8)
  x <- -log10(kegg8$p.adjust)
  y <- rev(seq_along(x))
  plot(x, y, xlim = c(0, max(x) * 1.35), ylim = c(0.5, length(x) + 0.5),
       yaxt = "n", xlab = expression(-log[10](adjusted ~ italic(P))), ylab = "",
       pch = 21, bg = rgb(0.16, 0.42, 0.71, 0.75), col = "black",
       cex = 1 + 2.2 * (kegg8$Count / max(kegg8$Count)), cex.lab = 0.85)
  axis(2, at = y, labels = rev(kegg8$Description), las = 2, cex.axis = 0.5)
  grid(nx = NA, ny = NULL, lty = 2, col = "grey90")
  panel_label(0.15, length(x) + 0.5, "B", cex = 1.0)
  mtext("KEGG enrichment (10 overlapping genes)", side = 3, adj = 1, line = 0.6, cex = 0.75)

  ## C: GO BP bubble (10 overlapping genes)
  par(mar = c(4.0, 2.2, 3, 0.5))
  go8 <- head(go_bp[order(go_bp$p.adjust), ], 8)
  x <- -log10(go8$p.adjust)
  y <- rev(seq_along(x))
  plot(x, y, xlim = c(0, max(x) * 1.35), ylim = c(0.5, length(x) + 0.5),
       yaxt = "n", xlab = expression(-log[10](adjusted ~ italic(P))), ylab = "",
       pch = 21, bg = rgb(0.16, 0.42, 0.71, 0.75), col = "black",
       cex = 1 + 2.2 * (go8$Count / max(go8$Count)), cex.lab = 0.85)
  axis(2, at = y, labels = rev(go8$Description), las = 2, cex.axis = 0.5)
  grid(nx = NA, ny = NULL, lty = 2, col = "grey90")
  panel_label(0.15, length(x) + 0.5, "C", cex = 1.0)
  mtext("GO biological process (10 overlapping genes)", side = 3, adj = 1, line = 0.6, cex = 0.75)

  ## D: TCGA-CHOL volcano
  par(mar = c(3.8, 3.8, 3.2, 0.8))
  dt <- dea_tcga[!is.na(dea_tcga$log2FC), ]
  sig <- dt$FDR < 0.05
  plot(dt$log2FC, -log10(dt$FDR), pch = 21, col = "grey40",
       bg = ifelse(sig, "#D55E00", "grey85"), cex = 0.8,
       xlab = "log2 fold change (tumor vs non-tumoral)",
       ylab = expression(-log[10](FDR)), cex.lab = 0.75, cex.axis = 0.7)
  lab <- intersect(c("SLC2A1", "HIF1A", "CA9", "SLC7A11", "GPX4", "TF"), dt$Gene)
  for (g in lab) {
    rr <- dt[dt$Gene == g, ]
    text(rr$log2FC, -log10(rr$FDR) - 0.3, g, cex = 0.55, col = "black")
  }
  mtext("D", side = 3, adj = 0, line = 0.6, font = 2, cex = 1.0)
  mtext("TCGA-CHOL (333-gene union)", side = 3, adj = 1, line = 0.6, cex = 0.75)

  ## E: E-MTAB-6389 volcano (paired)
  par(mar = c(3.8, 3.8, 3.2, 0.8))
  de <- dea_emtab[!is.na(dea_emtab$median_diff), ]
  sig <- de$FDR < 0.05
  plot(de$median_diff, -log10(de$FDR), pch = 21, col = "grey40",
       bg = ifelse(sig, "#0072B2", "grey85"), cex = 0.8,
       xlab = "Median expression difference (tumor vs adjacent)",
       ylab = expression(-log[10](FDR)), cex.lab = 0.75, cex.axis = 0.7)
  lab <- intersect(c("SLC2A1", "HIF1A", "CA9", "SLC7A11", "GPX4", "TF"), de$Gene)
  for (g in lab) {
    rr <- de[de$Gene == g, ]
    text(rr$median_diff, -log10(rr$FDR) - 0.3, g, cex = 0.55, col = "black")
  }
  mtext("E", side = 3, adj = 0, line = 0.6, font = 2, cex = 1.0)
  mtext("E-MTAB-6389 (333-gene union, paired)", side = 3, adj = 1, line = 0.6, cex = 0.75)

  ## F: key-gene effect sizes
  par(mar = c(3.2, 6.5, 3, 1))
  genes_sel <- c("SLC2A1", "HIF1A", "CA9", "SLC7A11", "PFKFB3", "GPX4", "TF", "PCK1")
  dea_sel <- dea[dea$Gene %in% genes_sel, ]
  dea_sel <- dea_sel[match(genes_sel, dea_sel$Gene), ]
  plot.new(); plot.window(xlim = c(-7, 5.5), ylim = c(0.4, length(genes_sel) + 0.8))
  abline(v = 0, lty = 2, col = "grey55")
  yy <- rev(seq_along(genes_sel))
  for (i in seq_along(yy)) {
    g <- dea_sel[i, ]
    e1 <- g$EMTAB_effect; e2 <- g$TCGA_effect
    p1 <- g$EMTAB_FDR < 0.05; p2 <- g$TCGA_FDR < 0.05
    c1 <- if (p1) (if (e1 > 0) "#0072B2" else "#D55E00") else "grey60"
    c2 <- if (p2) (if (e2 > 0) "#0072B2" else "#D55E00") else "grey60"
    points(e1, yy[i] + 0.22, pch = 21, bg = c1, cex = 1.5)
    points(e2, yy[i] - 0.22, pch = 22, bg = c2, cex = 1.5)
    text(-6.5, yy[i], genes_sel[i], cex = 0.68, adj = 1)
  }
  axis(1, at = seq(-6, 6, by = 2), cex.axis = 0.7)
  mtext("Effect size (tumor vs non-tumoral)", side = 1, line = 2.2, cex = 0.7)
  text(-6.5, length(genes_sel) + 0.7, "Gene", cex = 0.68, font = 2, adj = 1)
  legend("bottomright", legend = c("E-MTAB-6389 median diff (circle)", "TCGA-CHOL log2FC (square)",
                                   "FDR < 0.05 (coloured)", "NS (grey)"),
         pch = c(21, 22, 15, 15), pt.bg = c("grey80", "grey80", "#0072B2", "grey60"),
         pt.cex = c(1.2, 1.2, 0.01, 0.01), cex = 0.52, bty = "n")
  mtext("F", side = 3, adj = 0, line = 0.6, font = 2, cex = 1.0)
  mtext("Key genes (tumor vs non-tumoral)", side = 3, adj = 1, line = 0.6, cex = 0.75)
})
