## Main and supplementary tables from the aggregate results.
## Usage: Rscript R/03_tables.R <results_dir> <tables_dir>
suppressPackageStartupMessages({ library(flextable); library(officer) })
args <- commandArgs(trailingOnly = TRUE)
res <- readRDS(file.path(args[1], "results.rds")); out <- args[2]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
DB <- c(mimic = "MIMIC-IV", eicu = "eICU-CRD")
f1 <- function(x, k = 1) formatC(x, format = "f", digits = k)
fn <- function(x) format(x, big.mark = ",")
fp <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
ci <- function(e, l, h, k = 2) sprintf("%s (%s to %s)", f1(e, k), f1(l, k), f1(h, k))
pct <- function(k, n) sprintf("%s/%s (%s)", fn(k), fn(n), f1(100 * k / n))
sub2 <- function(x) { x <- gsub("SpO2", "SpO\u2082", x); x <- gsub("FiO2", "FiO\u2082", x); x <- gsub("PaO2", "PaO\u2082", x); gsub("cmH2O", "cmH\u2082O", x) }
mkft <- function(df) { df[] <- lapply(df, function(v) if (is.character(v)) sub2(v) else v); flextable::flextable(df) }
hdr <- function(ft, values) flextable::set_header_labels(ft, values = lapply(values, sub2))
style <- function(ft, widths) {
  ft <- font(ft, fontname = "Times New Roman", part = "all"); ft <- fontsize(ft, size = 8, part = "all"); ft <- border_remove(ft)
  b <- fp_border(color = "black", width = 0.75)
  ft <- hline_top(ft, border = b, part = "header"); ft <- hline_bottom(ft, border = b, part = "header"); ft <- hline_bottom(ft, border = b, part = "body")
  ft <- align(ft, j = -1, align = "center", part = "all"); ft <- align(ft, j = 1, align = "left", part = "all")
  ft <- padding(ft, padding.top = 1, padding.bottom = 1, part = "all"); width(ft, width = widths)
}
g <- function(df, src, ...) { k <- list(...); r <- df[df$source == src, ]; for (nm in names(k)) r <- r[!is.na(r[[nm]]) & r[[nm]] == k[[nm]], ]; r }
est <- function(r) if (nrow(r) == 0) "Not applicable" else if (r$status != "ok") sprintf("Not estimated (%d events)", r$events) else ci(r$effect, r$lo, r$hi)

## Table 1 (observed values)
b <- res$baseline
cellv <- function(src, grp, v, type, k) { r <- g(b, src, group = grp, variable = v)
  if (nrow(r) == 0) return("NA")
  if (type == "n") return(sprintf("%s (%s)", fn(r$count), f1(100 * r$count / r$available)))
  s <- sprintf("%s (%s to %s)", f1(r$median, k), f1(r$q1, k), f1(r$q3, k)); if (r$available < r$n) s <- paste0(s, " [", fn(r$available), "]"); s }
rows <- list(list("Age, years", "age", "q", 0), list("Male sex", "male", "n"), list("Body mass index, kg/m2", "bmi", "q", 1),
  list("Chronic obstructive pulmonary disease", "copd", "n"), list("Diabetes mellitus", "diabetes", "n"),
  list("FiO2 hours 0 to 2, %", "fa", "q", 0), list("FiO2 hours 3 to 6, %", "fb", "q", 0), list("SpO2 hours 3 to 6, %", "sb", "q", 0),
  list("PaO2 hours 3 to 6, mmHg", "pao2", "q", 0), list("PEEP hours 3 to 6, cmH2O", "peep36", "q", 0),
  list("Heart rate hours 0 to 3, beats/min", "hr03", "q", 0), list("Mean arterial pressure hours 0 to 3, mmHg", "map03", "q", 0),
  list("Respiratory rate hours 0 to 3, breaths/min", "rr03", "q", 0), list("Creatinine, last value before hour 2, mg/dL", "cr", "q", 1),
  list("Haemoglobin, last value before hour 2, g/dL", "hgb", "q", 1), list("Peak lactate hours 0 to 3, mmol/L", "lact", "q", 1),
  list("Vasoactive infusion hours 0 to 3", "vaso", "n"), list("Invasive ventilation at hour 3", "vent3", "n"),
  list("Endotracheal tube in hours 3 to 6", "ett36", "n"), list("Planned admission (MIMIC-IV)", "planned", "n"),
  list("Concomitant valve procedure (MIMIC-IV)", "valve", "n"), list("Isolated CABG (eICU-CRD)", "alone", "n"), list("In-hospital death", "died", "n"))
t1 <- data.frame(Characteristic = vapply(rows, `[[`, "", 1))
for (src in names(DB)) for (grp in c("all", "event", "nonevent"))
  t1[[paste(src, grp)]] <- vapply(rows, function(r) cellv(src, grp, r[[2]], r[[3]], if (length(r) > 3) r[[4]] else 1), "")
t1$Characteristic <- gsub("kg/m2", "kg/m\u00b2", t1$Characteristic)
nn <- function(src, grp) b$n[b$source == src & b$group == grp][1]
lab1 <- c("Characteristic", unlist(lapply(names(DB), function(s) sprintf(c("All (n = %s)", "Primary outcome (n = %s)", "No primary outcome (n = %s)"),
  fn(c(nn(s, "all"), nn(s, "event"), nn(s, "nonevent")))))))
ft1 <- mkft(t1); ft1 <- hdr(ft1, setNames(as.list(lab1), names(t1)))
ft1 <- add_header_row(ft1, values = c("", DB), colwidths = c(1, 3, 3)); ft1 <- style(ft1, c(1.45, rep(0.8, 6)))

## Table 2: observed counts and adjusted estimates, side by side
cp <- res$components; mg <- res$margins; bd <- res$bands; sc <- res$secondary; dc <- res$discharge; sv <- res$sensitivity; pr <- res$primary
R <- list(); add <- function(l, fo, fa) R[[length(R) + 1]] <<- c(l, unlist(lapply(names(DB), function(s) c(fo(s), fa(s)))))
blank <- function(s) ""
add("Primary outcome", blank, blank)
add("All patients", function(s) { r <- g(cp, s); pct(r$composite, r$n) }, blank)
add("Still in the index ICU at 72 h", function(s) { r <- g(cp, s); pct(r$ongoing, r$n) }, blank)
add("In-hospital death by 72 h", function(s) { r <- g(cp, s); pct(r$dead72, r$n) }, blank)
add("Per 10 percentage points FiO2, hours 3 to 6", blank, blank)
add("Adjusted OR (primary model)", blank, function(s) { r <- g(pr, s); sprintf("%s; P %s", ci(r$effect, r$lo, r$hi), ifelse(r$p < 0.001, "<0.001", paste("=", fp(r$p)))) })
add("Standardized risk at FiO2 40% and 50%, %", blank, function(s) { r <- g(mg, s, measure = "risk_difference_pp"); sprintf("%s and %s", f1(100 * r$risk40), f1(100 * r$risk50)) })
add("Standardized risk difference, percentage points", blank, function(s) { r <- g(mg, s, measure = "risk_difference_pp"); ci(r$effect, r$lo, r$hi) })
add("Standardized risk ratio", blank, function(s) { r <- g(mg, s, measure = "risk_ratio"); ci(r$effect, r$lo, r$hi) })
add("FiO2 band, hours 3 to 6 (adjusted OR; standardized risk, %)", blank, blank)
for (bn in c("<=40", ">40-50", ">50-60", ">60")) {
  lb <- c("<=40" = "\u226440%", ">40-50" = ">40% to 50%", ">50-60" = ">50% to 60%", ">60" = ">60%")[[bn]]
  add(lb, function(s) { r <- g(bd, s, band = bn); pct(r$events, r$n) },
      function(s) { r <- g(bd, s, band = bn); sprintf("%s; %s", if (bn == "<=40") "1 (reference)" else ci(r$or, r$or_lo, r$or_hi), f1(100 * r$std_risk)) })
}
add("Sensitivity analyses, adjusted OR per 10 percentage points", blank, blank)
sens <- c(pao2 = "Adding log PaO2, hours 3 to 6", peep_ett = "Adding PEEP and endotracheal tube, hours 3 to 6", spo2_97 = "Patients with SpO2 \u226497%, hours 3 to 6",
          ett36_0 = "No endotracheal tube in hours 3 to 6", ett36_1 = "Endotracheal tube in hours 3 to 6")
for (a in names(sens)) add(sens[[a]], function(s) { r <- g(sv, s, analysis = a); if (a %in% c("pao2", "peep_ett")) "" else pct(r$events, r$n) },
                           function(s) est(g(sv, s, analysis = a)))
add("Secondary outcomes, adjusted per 10 percentage points", blank, blank)
add("Still in the index ICU at 72 h, OR", function(s) { r <- g(sc, s, analysis = "ongoing"); pct(r$events, r$n) },
    function(s) { r <- g(sc, s, analysis = "ongoing"); sprintf("%s; Holm P %s", est(r), fp(r$p_holm)) })
add("In-hospital death by 72 h, OR", function(s) { r <- g(sc, s, analysis = "dead72"); pct(r$events, r$n) }, function(s) "Not estimated")
add("All in-hospital deaths after hour 6, OR", function(s) { r <- g(sc, s, analysis = "died"); pct(r$events, r$n) },
    function(s) { r <- g(sc, s, analysis = "died"); sprintf("%s; Holm P %s", est(r), fp(r$p_holm)) })
add("Live discharge from the index ICU by day 7, HR", function(s) { r <- g(dc, s, model = "cs"); pct(r$events, r$n) },
    function(s) { r <- g(dc, s, model = "cs"); ci(r$effect, r$lo, r$hi) })
t2 <- as.data.frame(do.call(rbind, R), stringsAsFactors = FALSE); names(t2) <- c("Measure", "mo", "ma", "eo", "ea")
heads <- which(apply(t2[, -1], 1, function(v) all(v == "")))
ft2 <- mkft(t2); ft2 <- hdr(ft2, list(Measure = "", mo = "Events/patients (%)", ma = "Adjusted estimate (95% CI)", eo = "Events/patients (%)", ea = "Adjusted estimate (95% CI)"))
ft2 <- add_header_row(ft2, values = c("", DB), colwidths = c(1, 2, 2)); ft2 <- style(ft2, c(2.1, 1.0, 1.45, 1.0, 1.45)); ft2 <- bold(ft2, i = heads, j = 1)

## Table S2: all models
lab <- c(crude = "Unadjusted (complete cases)", baseline = "Age, sex and FiO2 hours 0 to 2 (complete cases)",
  original_set = "Reduced adjustment set* (complete cases)", full_cc_same_sample = "Reduced adjustment set*, patients with all primary covariates",
  full_cc = "Primary adjustment set (complete cases)", primary = "Primary adjustment set (multiple imputation; primary analysis)",
  pao2 = "+ log PaO2, hours 3 to 6", peep_ett = "+ PEEP and endotracheal tube, hours 3 to 6", spo2_97 = "SpO2 \u226497% in hours 3 to 6",
  ett36_0 = "No endotracheal tube in hours 3 to 6", ett36_1 = "Endotracheal tube in hours 3 to 6", hgb = "+ haemoglobin",
  paired_rr = "FiO2 and SpO2 from the same hours, + respiratory rate", hospital_fixed = "Hospital fixed effects (eICU-CRD)",
  one_per_patient = "One encounter per patient", landmark96 = "Outcome at 96 h", case_mix = "Surgical case mix",
  lactate = "Patients with lactate, + log2 lactate (MIMIC-IV)", above50 = "FiO2 >50% vs \u226450% (post hoc; OR for the contrast)")
cols <- c("source", "analysis", "n", "events", "status", "effect", "lo", "hi", "p")
allm <- rbind(res$adjustment[, cols], sv[!is.na(sv$effect) | sv$status != "ok", cols])
cellm <- function(s, a) { r <- allm[allm$source == s & allm$analysis == a, ]
  if (nrow(r) == 0) return(c("Not applicable", "", ""))
  if (r$status != "ok") return(c(sprintf("%s/%s", fn(r$events), fn(r$n)), "Not estimated", ""))
  c(sprintf("%s/%s", fn(r$events), fn(r$n)), ci(r$effect, r$lo, r$hi), fp(r$p)) }
s2 <- do.call(rbind, lapply(names(lab), function(a) c(lab[[a]], cellm("mimic", a), cellm("eicu", a))))
s2 <- as.data.frame(s2, stringsAsFactors = FALSE); names(s2) <- c("Analysis", "m1", "m2", "m3", "e1", "e2", "e3")
s2$Analysis <- gsub("log2 ", "log\u2082 ", s2$Analysis)
fts2 <- mkft(s2); fts2 <- hdr(fts2, list(Analysis = "Analysis", m1 = "Events/N", m2 = "OR (95% CI)", m3 = "P", e1 = "Events/N", e2 = "OR (95% CI)", e3 = "P"))
fts2 <- add_header_row(fts2, values = c("", DB), colwidths = c(1, 3, 3)); fts2 <- style(fts2, c(3.4, 0.9, 1.5, 0.7, 0.9, 1.5, 0.7))

## Table S3: selection
sl <- res$selection
s3rows <- list(c("Patients, n", "n", 0), c("Primary outcome, %", "risk", 100), c("Age, median, years", "age", 1),
  c("Male sex, %", "male", 100), c("Vasoactive infusion hours 0 to 3, %", "vaso", 100), c("Invasive ventilation at hour 3, %", "vent3", 100), c("In-hospital death, %", "died", 100))
s3 <- data.frame(Characteristic = vapply(s3rows, `[[`, "", 1))
for (s in names(DB)) for (inc in c(TRUE, FALSE)) { r <- sl[sl$source == s & sl$included == inc, ]
  s3[[paste(s, inc)]] <- vapply(s3rows, function(x) { v <- r[[x[2]]] * as.numeric(x[3]); if (x[2] %in% c("n", "age")) fn(round(r[[x[2]]])) else f1(v) }, "") }
fts3 <- mkft(s3); fts3 <- hdr(fts3, setNames(as.list(c("Characteristic", "Analysed", "Not analysed", "Analysed", "Not analysed")), names(s3)))
fts3 <- add_header_row(fts3, values = c("", DB), colwidths = c(1, 2, 2)); fts3 <- style(fts3, c(2.6, 1.2, 1.2, 1.2, 1.2))

## Table S4: subgroups
sg <- res$subgroups
s4 <- do.call(rbind, lapply(unique(sg$variable), function(v) do.call(rbind, lapply(0:1, function(lv)
  c(sg$label[sg$source == "mimic" & sg$variable == v][lv + 1], unlist(lapply(names(DB), function(s) { r <- sg[sg$source == s & sg$variable == v, ][lv + 1, ]
    c(sprintf("%s/%s", fn(r$events), fn(r$n)), est(r), if (lv == 0) fp(r$p_interaction) else "") })))))))
s4 <- as.data.frame(s4, stringsAsFactors = FALSE); names(s4) <- c("Subgroup", "m1", "m2", "m3", "e1", "e2", "e3")
fts4 <- mkft(s4); fts4 <- hdr(fts4, list(Subgroup = "Subgroup", m1 = "Events/N", m2 = "OR (95% CI)", m3 = "P for interaction", e1 = "Events/N", e2 = "OR (95% CI)", e3 = "P for interaction"))
fts4 <- add_header_row(fts4, values = c("", DB), colwidths = c(1, 3, 3)); fts4 <- style(fts4, c(2.0, 0.9, 1.5, 0.9, 0.9, 1.5, 0.9))

## Table S5: covariate availability
mi <- res$missing; lbl <- c(fa = "FiO2 hours 0 to 2", age = "Age", male = "Sex", bmi = "Body mass index", copd = "COPD", diabetes = "Diabetes mellitus",
  hr03 = "Heart rate hours 0 to 3", map03 = "Mean arterial pressure hours 0 to 3", sb = "SpO2 hours 3 to 6", vent3 = "Invasive ventilation at hour 3",
  vaso = "Vasoactive infusion hours 0 to 3", lcr = "Creatinine (last value from 24 h before to 2 h after time zero)", pao2 = "PaO2 hours 3 to 6 (sensitivity analysis)",
  peep36 = "PEEP hours 3 to 6 (sensitivity analysis)", hgb = "Haemoglobin (sensitivity analysis)")
s5 <- data.frame(Variable = unname(lbl[unique(mi$variable)]))
for (s in names(DB)) s5[[s]] <- vapply(unique(mi$variable), function(v) { r <- g(mi, s, variable = v); pct(r$available, r$n) }, "")
fts5 <- mkft(s5); fts5 <- hdr(fts5, list(Variable = "Variable", mimic = "MIMIC-IV, available/N (%)", eicu = "eICU-CRD, available/N (%)")); fts5 <- style(fts5, c(3.6, 1.8, 1.8))

## Table S6: discrimination and competing risk
di <- res$discrimination
s6 <- rbind(c("AUROC, primary covariates without FiO2 hours 3 to 6", vapply(names(DB), function(s) f1(g(di, s)$auc_cov, 3), "")),
  c("AUROC, primary covariates with FiO2 hours 3 to 6", vapply(names(DB), function(s) f1(g(di, s)$auc_fio, 3), "")),
  c("Difference in AUROC (95% CI); DeLong P", vapply(names(DB), function(s) { r <- g(di, s); sprintf("%s (%s to %s); P %s", f1(r$delta, 3), f1(r$lo, 3), f1(r$hi, 3), fp(r$p)) }, "")),
  c("Brier score without and with FiO2", vapply(names(DB), function(s) { r <- g(di, s); sprintf("%s and %s", f1(r$brier_cov, 3), f1(r$brier_fio, 3)) }, "")),
  c("Live ICU discharge by day 7: cause-specific HR (95% CI)", vapply(names(DB), function(s) { r <- g(dc, s, model = "cs"); ci(r$effect, r$lo, r$hi, 3) }, "")),
  c("Live ICU discharge by day 7: Fine-Gray subdistribution HR (95% CI)", vapply(names(DB), function(s) { r <- g(dc, s, model = "fg"); ci(r$effect, r$lo, r$hi, 3) }, "")),
  c("Live ICU discharges; ICU deaths (competing events)", vapply(names(DB), function(s) { r <- g(dc, s, model = "fg"); sprintf("%s; %s", fn(r$events), fn(r$competing)) }, "")))
s6 <- as.data.frame(s6, stringsAsFactors = FALSE); names(s6) <- c("Measure", "mimic", "eicu")
fts6 <- mkft(s6); fts6 <- hdr(fts6, list(Measure = "Measure", mimic = "MIMIC-IV", eicu = "eICU-CRD")); fts6 <- style(fts6, c(3.8, 1.8, 1.8))

tabs <- list(table1 = ft1, table2 = ft2, tableS2 = fts2, tableS3 = fts3, tableS4 = fts4, tableS5 = fts5, tableS6 = fts6)
saveRDS(tabs, file.path(out, "tables.rds")); write.csv(t1, file.path(out, "table1.csv"), row.names = FALSE); write.csv(t2, file.path(out, "table2.csv"), row.names = FALSE)
write.csv(s2, file.path(out, "tableS2.csv"), row.names = FALSE)
doc <- read_docx(); for (nm in names(tabs)) { doc <- body_add_par(doc, nm, style = "heading 2"); doc <- body_add_flextable(doc, tabs[[nm]]) }
print(doc, target = file.path(out, "tables.docx")); cat("tables written\n")
