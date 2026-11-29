## Figures 1-3 and Supplementary Figure S1 (TIFF with LZW compression, PNG previews).
## Usage: Rscript R/04_figures.R <results_dir> <figures_dir>
suppressPackageStartupMessages({ library(ggplot2); library(grid); library(patchwork) })
args <- commandArgs(trailingOnly = TRUE)
res <- readRDS(file.path(args[1], "results.rds")); out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
COL <- c("MIMIC-IV" = "#0072B2", "eICU-CRD" = "#D55E00"); DB <- c(mimic = "MIMIC-IV", eicu = "eICU-CRD"); FONT <- "Arial"
save_fig <- function(p, name, w, h, dpi = 600) {
  for (dev in c("tiff", "png")) {
    if (dev == "tiff") ragg::agg_tiff(file.path(out, paste0(name, ".tiff")), width = w, height = h, units = "mm", res = dpi, compression = "lzw", background = "white")
    else ragg::agg_png(file.path(out, paste0(name, ".png")), width = w, height = h, units = "mm", res = 200, background = "white")
    if (is.function(p)) p() else print(p); invisible(dev.off()) } }
theme_r <- theme_classic(base_size = 8, base_family = FONT) +
  theme(axis.text = element_text(colour = "black"), axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35),
        legend.position = "top", legend.title = element_blank(), plot.tag = element_text(face = "bold", size = 10))

## Figure 1: cohort flow; arrowheads stop 1.3 mm before every box
fl <- res$flow; n <- function(s, st) fl$n[fl$source == s & fl$stage == st]; fmt <- function(x) format(x, big.mark = ",")
flow_fig <- function() {
  grid.newpage(); gap <- unit(1.3, "mm")
  box <- function(x, y, w, h, lab, bold = FALSE) { grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "black", lwd = 0.8))
    grid.text(lab, x, y, gp = gpar(fontfamily = FONT, fontsize = 7, fontface = if (bold) "bold" else "plain", lineheight = 1.1)) }
  av <- function(x, y0, y1) grid.lines(unit(c(x, x), "npc"), unit.c(unit(y0, "npc"), unit(y1, "npc") + gap),
    arrow = arrow(length = unit(1.6, "mm"), type = "closed"), gp = gpar(fill = "black", lwd = 0.8))
  ah <- function(x0, x1, y) grid.lines(unit.c(unit(x0, "npc"), unit(x1, "npc") - gap), unit(c(y, y), "npc"),
    arrow = arrow(length = unit(1.6, "mm"), type = "closed"), gp = gpar(fill = "black", lwd = 0.8))
  t0 <- c(mimic = "Time zero: first charted\nCVICU heart rate", eicu = "Time zero: unit\nadmission")
  for (k in 1:2) {
    s <- names(DB)[k]; ox <- (k - 1) * 0.5; xm <- ox + 0.145; xe <- ox + 0.385; wm <- 0.25; we <- 0.20; h <- 0.11
    grid.text(DB[[s]], ox + 0.25, 0.975, gp = gpar(fontfamily = FONT, fontsize = 9, fontface = "bold"))
    ys <- c(0.86, 0.62, 0.38)
    labs <- c(sprintf("First ICU stay after\nCABG, adults\nn = %s", fmt(n(s, "identified"))),
              sprintf("In ICU and hospital,\nalive at hour 6\nn = %s", fmt(n(s, "landmark"))),
              sprintf("Analytic cohort: FiO\u2082 charted\nin hours 0 to 2 and 3 to 6\nn = %s", fmt(n(s, "both_fio"))))
    for (i in 1:3) box(xm, ys[i], wm, h, labs[i], bold = i == 3)
    for (i in 1:2) av(xm, ys[i] - h / 2, ys[i + 1] + h / 2)
    box(xe, ys[1], we, 0.08, t0[[s]])
    ex <- c(sprintf("Left ICU, discharged or\ndied before hour 6:\nn = %s", fmt(n(s, "identified") - n(s, "landmark"))),
            sprintf("No FiO\u2082 in hours 0 to 2:\nn = %s\nNo FiO\u2082 in hours 3 to 6:\nn = %s", fmt(n(s, "landmark") - n(s, "initial_fio")), fmt(n(s, "initial_fio") - n(s, "both_fio"))))
    for (i in 1:2) { ym <- (ys[i] + ys[i + 1]) / 2; box(xe, ym, we, if (i == 2) 0.115 else 0.08, ex[i]); ah(xm, xe - we / 2, ym) }
    cp <- res$components[res$components$source == s, ]
    yb <- 0.10; xb <- c(ox + 0.09, ox + 0.27); wb <- 0.165
    grid.lines(unit(c(xm, xm), "npc"), unit(c(ys[3] - h / 2, 0.215), "npc"), gp = gpar(lwd = 0.8))
    grid.lines(unit(c(xb[1], xb[2]), "npc"), unit(c(0.215, 0.215), "npc"), gp = gpar(lwd = 0.8))
    lb <- c(sprintf("Primary outcome\nn = %s", fmt(cp$composite)), sprintf("No primary outcome\nn = %s", fmt(cp$n - cp$composite)))
    for (j in 1:2) { av(xb[j], 0.215, yb + 0.05); box(xb[j], yb, wb, 0.10, lb[j]) }
  } }
save_fig(flow_fig, "Figure1", 174, 110, dpi = 1000)

## Figure 2: (A) distribution of FiO2 in hours 3 to 6; (B) standardized risk by FiO2 band; (C) spline
ds <- res$distribution; ds$db <- factor(DB[ds$source], levels = DB)
ds$pct <- ave(ds$n, ds$source, FUN = function(v) 100 * v / sum(v))
pa <- ggplot(ds, aes(fio, pct, fill = db)) + geom_col(position = position_dodge(width = 4), width = 4, colour = NA) +
  scale_fill_manual(values = COL) + scale_x_continuous(breaks = seq(30, 100, 10)) +
  scale_y_continuous(limits = c(0, 60), breaks = seq(0, 60, 10), expand = c(0, 0)) +
  labs(x = "FiO\u2082 in hours 3 to 6, % (5-point bins)", y = "Patients, %") + theme_r
bd <- res$bands; bd$db <- factor(DB[bd$source], levels = DB)
bd$band <- factor(bd$band, levels = c("<=40", ">40-50", ">50-60", ">60"), labels = c("\u226440", ">40-50", ">50-60", ">60"))
pd <- position_dodge(0.5)
pb <- ggplot(bd, aes(band, 100 * std_risk, colour = db, shape = db, group = db)) +
  geom_errorbar(aes(ymin = 100 * std_lo, ymax = 100 * std_hi), width = 0.15, linewidth = 0.4, position = pd) + geom_point(size = 1.8, position = pd) +
  geom_text(aes(y = ifelse(source == "mimic", 100 * std_lo - 2.5, 100 * std_hi + 2.5), vjust = ifelse(source == "mimic", 1, 0),
                label = sprintf("%d/%d", events, n)), size = 1.9, family = FONT, position = pd, show.legend = FALSE) +
  scale_colour_manual(values = COL) + scale_shape_manual(values = c(16, 17)) +
  scale_y_continuous(limits = c(0, 70), breaks = seq(0, 70, 10), expand = c(0, 0)) +
  labs(x = "FiO\u2082 in hours 3 to 6, %", y = "Standardized primary outcome, %") + theme_r + theme(legend.position = "none")
cv <- res$curve; cv$db <- factor(DB[cv$source], levels = DB)
pc <- ggplot(cv, aes(fio, 100 * risk, colour = db, fill = db)) + geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.6) + scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
  scale_y_continuous(limits = c(0, 70), breaks = seq(0, 70, 10), expand = c(0, 0)) +
  labs(x = "FiO\u2082 in hours 3 to 6, %", y = "Standardized primary outcome, %") + theme_r + theme(legend.position = "none")
save_fig((pa + pb + pc) + plot_layout(widths = c(1.25, 1, 1)) + plot_annotation(tag_levels = "A"), "Figure2", 174, 72)

## Forest helper
forest <- function(df, pint = FALSE, xlab = "Adjusted OR (log scale)") {
  labs <- unique(df$label); df$y <- match(df$label, rev(labs))
  df$txt <- ifelse(is.na(df$effect), "Not applicable", sprintf("%.2f (%.2f to %.2f)%s", df$effect, df$lo, df$hi, ifelse(df$firth, "*", "")))
  lim <- c(min(0.7, min(df$lo, na.rm = TRUE) * 0.95), max(df$hi, na.rm = TRUE) * 1.1); yr <- c(0.5, length(labs) + 1.5)
  blank <- theme_void(base_family = FONT) + theme(plot.margin = margin(2, 1, 2, 1))
  hd <- function(s) annotate("text", x = 0, y = length(labs) + 1.0, label = s, hjust = 0, size = 2.6, fontface = "bold", family = FONT)
  lp <- ggplot(data.frame(y = seq_along(labs), l = rev(labs))) + geom_text(aes(0, y, label = l), hjust = 0, size = 2.4, family = FONT) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = yr, expand = c(0, 0)) + blank
  parts <- list(lp)
  for (k in names(DB)) {
    d <- df[df$source == k, ]
    miss <- setdiff(labs, d$label); if (length(miss)) d <- rbind(d, data.frame(source = k, label = miss, effect = NA, lo = NA, hi = NA, firth = FALSE,
      y = match(miss, rev(labs)), txt = "Not applicable", d[rep(1, length(miss)), setdiff(names(d), c("source", "label", "effect", "lo", "hi", "firth", "y", "txt")), drop = FALSE]))
    p <- ggplot(d[!is.na(d$effect), ], aes(effect, y)) + geom_hline(yintercept = seq_along(labs), colour = "grey93", linewidth = 0.3) +
      annotate("segment", x = 1, xend = 1, y = 0.5, yend = length(labs) + 0.5, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, linewidth = 0.4, colour = COL[DB[[k]]], orientation = "y") +
      geom_point(aes(shape = firth), size = 1.8, colour = COL[DB[[k]]], fill = "white") +
      scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
      scale_x_log10(limits = lim, breaks = c(0.75, 1, 1.5, 2)) + scale_y_continuous(limits = yr, expand = c(0, 0)) +
      annotate("text", x = sqrt(lim[1] * lim[2]), y = length(labs) + 1.0, label = DB[[k]], size = 2.8, fontface = "bold", family = FONT) +
      labs(x = xlab, y = NULL) + theme_r + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), plot.margin = margin(2, 2, 2, 2))
    tp <- ggplot(d) + geom_text(aes(0, y, label = txt), hjust = 0, size = 2.3, family = FONT) + hd("OR (95% CI)") +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = yr, expand = c(0, 0)) + blank
    parts <- c(parts, list(p, tp))
    if (pint) { d$pt <- ifelse(duplicated(d$variable), "", sprintf("%.2f", d$p_interaction)); d$yp <- ifelse(duplicated(d$variable), d$y, d$y - 0.5)
      parts <- c(parts, list(ggplot(d) + geom_text(aes(0, yp, label = pt), hjust = 0, size = 2.3, family = FONT) + hd("P int") +
        scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = yr, expand = c(0, 0)) + blank)) }
  }
  wrap_plots(parts, nrow = 1, widths = if (pint) c(1.4, 1.2, 1.0, 0.35, 1.2, 1.0, 0.35) else c(2.0, 1.25, 1.0, 1.25, 1.0))
}
lab <- c(primary = "Primary model (multiple imputation)", crude = "Unadjusted", baseline = "Age, sex and baseline FiO\u2082",
  original_set = "Reduced adjustment set", full_cc = "Primary set, complete cases", pao2 = "+ log PaO\u2082", peep_ett = "+ PEEP and endotracheal tube",
  spo2_97 = "SpO\u2082 \u226497%", ett36_0 = "No endotracheal tube, hours 3-6", ett36_1 = "Endotracheal tube, hours 3-6", hgb = "+ Haemoglobin",
  paired_rr = "Paired FiO\u2082 and SpO\u2082, + RR", hospital_fixed = "Hospital fixed effects", one_per_patient = "One encounter per patient",
  landmark96 = "Outcome at 96 h", case_mix = "Surgical case mix", lactate = "Lactate sample, + lactate")
cols <- c("source", "analysis", "status", "effect", "lo", "hi")
sv <- rbind(res$adjustment[, cols], res$sensitivity[!is.na(res$sensitivity$effect), cols]); sv$firth <- FALSE
sv <- sv[sv$analysis %in% names(lab), ]; sv$label <- lab[sv$analysis]; sv <- sv[order(match(sv$analysis, names(lab))), ]
save_fig(forest(sv[, c("source", "label", "effect", "lo", "hi", "firth")]), "Figure3", 174, 112)
sg <- res$subgroups; sg$firth <- sg$status == "penalized"
save_fig(forest(sg[, c("source", "label", "effect", "lo", "hi", "firth", "variable", "p_interaction")], pint = TRUE), "FigureS1", 174, 75)
cat("figures written\n")
