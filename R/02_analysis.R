## All estimates for the manuscript from the private extracts (aggregate output only).
## Missing covariates are handled by multiple imputation (20 data sets, predictive
## mean matching); estimates are pooled with Rubin's rules.
## Exit status 3 if the primary criterion is not met in both databases.
## Usage: Rscript R/02_analysis.R <private_dir> <results_dir>

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "00_functions.R"))
suppressPackageStartupMessages({ library(survival); library(mice); library(pROC) })
args <- commandArgs(trailingOnly = TRUE)
private <- normalizePath(args[1], mustWork = TRUE); out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE); set.seed(20261129)
save_csv <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
con <- dbConnect(duckdb::duckdb())
raw <- lapply(c(mimic = "mimic", eicu = "eicu"), function(s) dbGetQuery(con, sprintf("select * from '%s'", file.path(private, paste0(s, ".parquet")))))
dbDisconnect(con, shutdown = TRUE)
BANDS <- c("<=40", ">40-50", ">50-60", ">60")
band <- function(v) factor(cut(v, c(-Inf, 40, 50, 60, Inf), labels = BANDS), levels = BANDS)

flow <- list(); samples <- list(); targets <- list(); primary <- list(); imps <- list(); timing <- list()
step <- function(src, stage, d) flow[[length(flow) + 1]] <<- data.frame(source = src, stage = stage, n = nrow(d))
for (src in names(raw)) {
  d <- raw[[src]]; stopifnot(!anyDuplicated(d$id)); d$pid <- as.character(d$pid)
  step(src, "identified", d)
  timing[[src]] <- data.frame(source = src, t(quantile(d$t0_delay, c(.25, .5, .75), na.rm = TRUE)))
  d <- d[d$dur > 360 & d$hospital_end > 360 & d$obs > 360, ]; step(src, "landmark", d)
  d$ongoing <- as.integer(d$dur > 4320)
  d$dead72 <- as.integer(d$died == 1 & d$obs <= 4320)
  d$primary <- as.integer(d$ongoing == 1 | d$dead72 == 1)
  d$at96 <- as.integer(d$dur > 5760 | (d$died == 1 & d$obs <= 5760))
  d$x <- d$fb / 10; d$band <- band(d$fb)
  bmi <- d$wt / (d$ht / 100)^2; if ("bmi_omr" %in% names(d)) bmi <- ifelse(is.na(bmi), d$bmi_omr, bmi)
  d$bmi <- ifelse(bmi > 12 & bmi < 70, bmi, NA)
  d$lcr <- log(d$cr); d$lpao2 <- log(d$pao2); d$llact <- log2(d$lact)
  targets[[src]] <- d
  d <- d[!is.na(d$fa), ]; step(src, "initial_fio", d)
  d <- d[!is.na(d$fb), ]; step(src, "both_fio", d)
  samples[[src]] <- d
  ## Multiple imputation of covariates (outcomes and exposure in the imputation model, not imputed)
  iv <- c("primary", "died", "at96", "x", COV[COV != "lcr"], "lcr", "lpao2", "peep36", "ett36", "rr03", "hgb")
  dat <- d[, iv]; meth <- mice::make.method(dat); meth[c("primary", "died", "at96", "x")] <- ""
  imp <- mice::mice(dat, m = M_IMP, method = meth, printFlag = FALSE, seed = 20261129)
  keepcols <- setdiff(names(d), iv)
  imps[[src]] <- lapply(seq_len(M_IMP), function(i) cbind(d[, keepcols], mice::complete(imp, i)))
  r <- fit_mi(imps[[src]], src, "primary", return_models = TRUE); primary[[src]] <- r$row
  attr(imps[[src]], "models") <- r$models
}
flow <- do.call(rbind, flow); primary <- do.call(rbind, primary); timing <- do.call(rbind, timing)
save_csv(flow, "flow"); save_csv(primary, "primary")
if (!all(primary$status == "ok" & primary$lo > 1 & primary$p < 0.05)) { message("Primary criterion not met."); quit(status = 3) }

res <- list(margins = list(), components = list(), bands = list(), secondary = list(), adjustment = list(), sensitivity = list(),
            curve = list(), selection = list(), baseline = list(), subgroups = list(), discharge = list(), discrimination = list(),
            distribution = list(), missing = list())
add <- function(slot, x) res[[slot]][[length(res[[slot]]) + 1]] <<- x

for (src in names(samples)) {
  d <- samples[[src]]; I <- imps[[src]]; ms <- attr(I, "models"); cl <- cluster_var(src)
  add("margins", cbind(source = src, margins_mi(ms)))
  add("components", data.frame(source = src, n = nrow(d), patients = length(unique(d$pid)), ongoing = sum(d$ongoing), dead72 = sum(d$dead72),
      both = sum(d$ongoing == 1 & d$dead72 == 1), composite = sum(d$primary), hospital_deaths = sum(d$died)))
  add("missing", data.frame(source = src, variable = c(COV, "pao2", "peep36", "hgb"),
      available = vapply(c(COV, "pao2", "peep36", "hgb"), function(v) sum(!is.na(d[[v]])), 0), n = nrow(d)))
  ## Distribution of the exposure (5-point bins centred on multiples of 5)
  bins <- 5 * round(d$fb / 5); tb <- table(factor(pmin(pmax(bins, 25), 100), levels = seq(25, 100, 5)))
  add("distribution", data.frame(source = src, fio = as.numeric(names(tb)), n = as.integer(tb)))
  ## Table 1 (observed values)
  for (grp in c("all", "event", "nonevent")) {
    f <- switch(grp, all = d, event = d[d$primary == 1, ], nonevent = d[d$primary == 0, ])
    for (v in c("age", "male", "bmi", "copd", "diabetes", "fa", "fb", "sb", "hr03", "map03", "rr03", "peep36", "pao2", "cr", "hgb", "lact",
                "vaso", "vent3", "ett36", if (src == "mimic") c("planned", "valve") else c("alone", "periop"), "died")) {
      a <- f[[v]][!is.na(f[[v]])]
      add("baseline", data.frame(source = src, group = grp, variable = v, n = nrow(f), available = length(a),
          q1 = unname(quantile(a, .25)), median = median(a), q3 = unname(quantile(a, .75)), mean = mean(a),
          count = if (all(a %in% 0:1)) sum(a) else NA))
    }
  }
  ## FiO2 bands: observed risk, adjusted OR against <=40% and standardized risk
  for (b in BANDS) { f <- d[d$band == b, ]; e <- exact_ci(sum(f$primary), nrow(f))
    add("bands", data.frame(source = src, band = b, n = nrow(f), events = sum(f$primary), risk = e[1], lo = e[2], hi = e[3])) }
  bm <- lapply(I, function(di) glm_cl(di, c("band", COV), "primary", cl))
  bcoef <- paste0("band", BANDS[-1])
  for (k in seq_along(BANDS)) {
    setter <- function(X) { X[, bcoef] <- 0; if (k > 1) X[, bcoef[k - 1]] <- 1; X }
    st <- lapply(bm, function(m) { s <- std_at(m, setter); c(s$p, sqrt(drop(t(s$g) %*% m$V %*% s$g))) })
    pr <- pool_logit(vapply(st, `[`, 0, 1), vapply(st, `[`, 0, 2))
    o <- if (k > 1) { r <- rubin(vapply(bm, function(m) coef(m$fit)[[bcoef[k - 1]]], 0), vapply(bm, function(m) m$V[bcoef[k - 1], bcoef[k - 1]], 0))
      c(exp(r[["est"]]), exp(r[["est"]] - Z * r[["se"]]), exp(r[["est"]] + Z * r[["se"]]), 2 * pnorm(-abs(r[["est"]] / r[["se"]]))) } else c(1, NA, NA, NA)
    res$bands[[length(res$bands) - length(BANDS) + k]] <- cbind(res$bands[[length(res$bands) - length(BANDS) + k]],
      std_risk = pr[["risk"]], std_lo = pr[["lo"]], std_hi = pr[["hi"]], or = o[1], or_lo = o[2], or_hi = o[3], or_p = o[4])
  }
  ## Contrast above 50% vs 50% or lower (post hoc, after inspection of the bands)
  for (i in seq_along(I)) I[[i]]$above50 <- as.integer(I[[i]]$fb > 50)
  add("sensitivity", fit_mi(I, src, "above50", term = "above50")$row)
  ## Secondary outcomes (Holm across three within database)
  sec <- do.call(rbind, lapply(c("ongoing", "dead72", "died"), function(y) fit_mi(I, src, y, y = y)$row))
  pp <- ifelse(is.na(sec$p), 1, sec$p); sec$p_holm <- ifelse(sec$status == "ok", p.adjust(pp, "holm"), NA); add("secondary", sec)
  ## Live discharge from the index ICU within 7 days: cause-specific Cox and Fine-Gray (ICU death as competing event)
  rhs <- paste(c("x", COV), collapse = " + ")
  cx <- lapply(I, function(di) { di$icu_death <- as.integer(di$died == 1 & di$obs <= di$dur + 60)
    di$time <- pmin(di$dur, 10080) - 360; di$live <- as.integer(di$dur <= 10080 & di$icu_death == 0)
    di$st <- factor(ifelse(di$live == 1, 1, ifelse(di$icu_death == 1 & di$dur <= 10080, 2, 0)), 0:2)
    a <- coxph(as.formula(paste("Surv(time, live) ~", rhs)), data = di, cluster = di[[cl]], ties = "efron")
    fg <- finegray(Surv(time, st) ~ ., data = di[, c("time", "st", "x", COV, cl)], etype = "1")
    b <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", rhs)), weights = fgwt, data = fg, cluster = fg[[cl]])
    list(cs = summary(a)$coefficients["x", c("coef", "robust se")], fg = summary(b)$coefficients["x", c("coef", "robust se")],
         live = sum(di$live), icu_death = sum(di$st == 2), med = median(di$dur) / 60) })
  for (type in c("cs", "fg")) { r <- rubin(vapply(cx, function(z) z[[type]][[1]], 0), vapply(cx, function(z) z[[type]][[2]]^2, 0))
    add("discharge", data.frame(source = src, model = type, n = nrow(d), events = cx[[1]]$live, competing = cx[[1]]$icu_death, median_h = cx[[1]]$med,
        effect = exp(r[["est"]]), lo = exp(r[["est"]] - Z * r[["se"]]), hi = exp(r[["est"]] + Z * r[["se"]]), p = 2 * pnorm(-abs(r[["est"]] / r[["se"]])))) }
  ## Sequential complete-case models (reported with model-specific N, as in the supplement)
  add("adjustment", fit_cc(d, src, "crude", cov = character(0)))
  add("adjustment", fit_cc(d, src, "baseline", cov = c("age", "male", "fa")))
  add("adjustment", fit_cc(d, src, "original_set", cov = BASE_V1))
  cc <- d[stats::complete.cases(d[, COV]), ]
  add("adjustment", fit_cc(cc, src, "full_cc_same_sample", cov = BASE_V1))
  add("adjustment", fit_cc(cc, src, "full_cc", cov = COV))
  add("adjustment", primary[primary$source == src, ])
  ## Sensitivity analyses on imputed data
  add("sensitivity", fit_mi(I, src, "pao2", cov = c(COV, "lpao2"))$row)
  add("sensitivity", fit_mi(I, src, "peep_ett", cov = c(COV, "peep36", "ett36"))$row)
  add("sensitivity", fit_mi(I, src, "spo2_97", keep = !is.na(d$sb) & d$sb <= 97)$row)
  for (v in 0:1) add("sensitivity", fit_mi(I, src, paste0("ett36_", v), cov = setdiff(COV, "vent3"), keep = d$ett36 == v)$row)
  add("sensitivity", fit_mi(I, src, "hgb", cov = c(COV, "hgb"))$row)
  pkeep <- !is.na(d$paired_a) & !is.na(d$paired_b) & !is.na(d$paired_sat)
  for (i in seq_along(I)) I[[i]]$xp <- I[[i]]$paired_b / 10
  pc <- c(setdiff(COV, c("fa", "sb")), "paired_a", "paired_sat", "rr03")
  add("sensitivity", fit_mi(I, src, "paired_rr", cov = pc, term = "xp", keep = pkeep)$row)
  if (src == "eicu") add("sensitivity", fit_mi(I, src, "hospital_fixed", fixed = TRUE)$row)
  one <- !duplicated(d$pid[order(d$pid, d$seq, d$id)])[order(order(d$pid, d$seq, d$id))]
  add("sensitivity", fit_mi(I, src, "one_per_patient", keep = one)$row)
  add("sensitivity", fit_mi(I, src, "landmark96", y = "at96")$row)
  if (src == "mimic") {
    add("sensitivity", fit_mi(I, src, "case_mix", cov = c(COV, "planned", "valve"))$row)
    add("sensitivity", fit_mi(I, src, "lactate", cov = c(COV, "llact"), keep = !is.na(d$lact))$row)
  } else add("sensitivity", fit_mi(I, src, "case_mix", keep = d$alone == 1 & d$periop == 1)$row)
  ## Restricted cubic spline (knots at the 10th, 50th and 90th percentiles of observed FiO2)
  ks <- unname(quantile(d$x, c(.1, .5, .9)))
  if (length(unique(ks)) == 3) {
    for (i in seq_along(I)) I[[i]]$bend <- rcs3(I[[i]]$x, ks)
    sp <- fit_mi(I, src, "nonlinear", cov = c(COV, "x"), term = "bend", return_models = TRUE)
    r <- sp$row; r$effect <- r$lo <- r$hi <- NA; r$knots <- paste(ks * 10, collapse = "/"); add("sensitivity", r)
    for (lev in seq(ks[1], ks[3], length.out = 51)) {
      st <- lapply(sp$models, function(m) { s <- std_at(m, function(X) { X[, "x"] <- lev; X[, "bend"] <- rcs3(lev, ks); X })
        c(s$p, sqrt(drop(t(s$g) %*% m$V %*% s$g))) })
      pr <- pool_logit(vapply(st, `[`, 0, 1), vapply(st, `[`, 0, 2))
      add("curve", data.frame(source = src, fio = lev * 10, risk = pr[["risk"]], lo = pr[["lo"]], hi = pr[["hi"]]))
    }
  }
  ## Discrimination: covariates alone vs covariates + FiO2 (DeLong difference pooled), Brier score
  dm <- lapply(I, function(di) { m0 <- glm(reformulate(COV, "primary"), data = di, family = binomial())
    m1 <- glm(reformulate(c("x", COV), "primary"), data = di, family = binomial())
    r0 <- pROC::roc(di$primary, fitted(m0), quiet = TRUE, direction = "<"); r1 <- pROC::roc(di$primary, fitted(m1), quiet = TRUE, direction = "<")
    t <- pROC::roc.test(r1, r0, method = "delong"); dif <- as.numeric(pROC::auc(r1) - pROC::auc(r0))
    c(a0 = as.numeric(pROC::auc(r0)), a1 = as.numeric(pROC::auc(r1)), dif = dif, vd = (dif / unname(t$statistic))^2,
      b0 = mean((fitted(m0) - di$primary)^2), b1 = mean((fitted(m1) - di$primary)^2)) })
  D <- do.call(rbind, dm); rd <- rubin(D[, "dif"], D[, "vd"])
  add("discrimination", data.frame(source = src, auc_cov = mean(D[, "a0"]), auc_fio = mean(D[, "a1"]), delta = rd[["est"]],
      lo = rd[["est"]] - Z * rd[["se"]], hi = rd[["est"]] + Z * rd[["se"]], p = 2 * pnorm(-abs(rd[["est"]] / rd[["se"]])),
      brier_cov = mean(D[, "b0"]), brier_fio = mean(D[, "b1"])))
  ## Selection audit: landmark patients with and without FiO2 in both windows
  t <- targets[[src]]; t$included <- t$id %in% d$id
  for (inc in c(TRUE, FALSE)) { f <- t[t$included == inc, ]
    add("selection", data.frame(source = src, included = inc, n = nrow(f), events = sum(f$primary), risk = mean(f$primary),
        age = median(f$age), male = mean(f$male), vent3 = mean(f$vent3), vaso = mean(f$vaso), died = mean(f$died))) }
  ## Subgroups with product-term interaction (pooled)
  for (i in seq_along(I)) I[[i]]$age70 <- as.integer(I[[i]]$age >= 70)
  sg <- list(vent3 = c("No ventilator at hour 3", "Ventilator at hour 3"), vaso = c("No vasoactive infusion", "Vasoactive infusion"),
             age70 = c("Age <70 y", "Age \u226570 y"), male = c("Female", "Male"))
  for (v in names(sg)) {
    cv <- setdiff(COV, v); it <- paste0("x:", v)
    fm <- lapply(I, function(di) glm_cl(di, c(paste0("x*", v), cv), "primary", cl))
    ri <- rubin(vapply(fm, function(m) coef(m$fit)[[it]], 0), vapply(fm, function(m) m$V[it, it], 0)); pint <- 2 * pnorm(-abs(ri[["est"]] / ri[["se"]]))
    for (lv in 0:1) { r <- fit_mi(I, src, paste0(v, "=", lv), cov = cv, keep = I[[1]][[v]] == lv)$row
      r$label <- sg[[v]][lv + 1]; r$variable <- v; r$p_interaction <- pint; add("subgroups", r) }
  }
}
tab <- lapply(res, bind_fill)
for (nm in names(tab)) if (!is.null(tab[[nm]])) save_csv(tab[[nm]], nm)
save_csv(timing, "timing")
saveRDS(c(list(flow = flow, primary = primary, timing = timing), tab), file.path(out, "results.rds"))
print(primary[, c("source", "n", "events", "effect", "lo", "hi", "p")])
