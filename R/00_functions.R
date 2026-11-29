## Shared helpers for the CABG early FiO2 analysis.
## Logistic models with cluster-robust variance (patient in MIMIC-IV, hospital in
## eICU-CRD; HC1 small-sample factor), pooling over multiply imputed data sets
## with Rubin's rules, marginal standardization and a three-knot restricted
## cubic spline.

suppressPackageStartupMessages({ library(DBI); library(duckdb); library(sandwich) })
## Reduced adjustment set (complete-case comparison only)
BASE_V1 <- c("age", "male", "fa", "hr", "sbp", "sb")
## Primary adjustment set: all measured before or at the start of the exposure window
COV <- c("fa", "age", "male", "bmi", "copd", "diabetes", "hr03", "map03", "sb", "vent3", "vaso", "lcr")
Z <- qnorm(0.975); MIN_EVENTS <- 30; MIN_SITES <- 15; M_IMP <- 20
cluster_var <- function(src) if (src == "mimic") "pid" else "site"

rubin <- function(q, u) { m <- length(q); qb <- mean(q); tv <- mean(u) + (1 + 1 / m) * stats::var(q); c(est = qb, se = sqrt(tv)) }

glm_cl <- function(f, rhs, y, cl) {
  fit <- tryCatch(glm(stats::reformulate(rhs, y), data = f, family = binomial(), control = glm.control(epsilon = 1e-11, maxit = 100)),
                  warning = function(w) NULL, error = function(e) NULL)
  if (is.null(fit) || !fit$converged) return(NULL)
  list(fit = fit, V = sandwich::vcovCL(fit, cluster = f[[cl]], type = "HC1", cadjust = TRUE))
}
usable <- function(f, cov) cov[vapply(cov, function(v) length(unique(f[[v]])) > 1, TRUE)]
row0 <- function(src, name, f, y, cl) data.frame(source = src, analysis = name, n = nrow(f), events = sum(f[[y]]),
  sites = length(unique(f$site)), clusters = length(unique(f[[cl]])), status = NA_character_, effect = NA_real_, lo = NA_real_,
  hi = NA_real_, p = NA_real_, stringsAsFactors = FALSE)
sparse <- function(row, src) min(row$events, row$n - row$events) < MIN_EVENTS || (src == "eicu" && row$sites < MIN_SITES)
fill <- function(row, est, se) { row$status <- "ok"; row$effect <- exp(est); row$lo <- exp(est - Z * se); row$hi <- exp(est + Z * se)
  row$p <- 2 * pnorm(-abs(est / se)); row }

## Complete-case fit (used for the sequential complete-case models)
fit_cc <- function(d, src, name, cov, y = "primary", term = "x") {
  cl <- cluster_var(src); f <- d[stats::complete.cases(d[, unique(c(term, y, "site", cl, cov)), drop = FALSE]), , drop = FALSE]
  row <- row0(src, name, f, y, cl); if (sparse(row, src)) { row$status <- "sparse"; return(row) }
  m <- glm_cl(f, c(term, usable(f, cov)), y, cl); if (is.null(m)) { row$status <- "unstable"; return(row) }
  fill(row, coef(m$fit)[[term]], sqrt(m$V[term, term]))
}

## Pooled fit over imputed data sets; `keep` is a logical vector over the analytic rows
fit_mi <- function(imps, src, name, cov = COV, y = "primary", term = "x", keep = NULL, fixed = FALSE, return_models = FALSE) {
  cl <- cluster_var(src); if (is.null(keep)) keep <- rep(TRUE, nrow(imps[[1]])); keep[is.na(keep)] <- FALSE
  f1 <- imps[[1]][keep & !is.na(imps[[1]][[term]]), ]
  if (fixed) { ok <- tapply(f1[[y]], f1$site, function(v) length(unique(v)) > 1); f1 <- f1[f1$site %in% names(ok)[ok], ] }
  row <- row0(src, name, f1, y, cl); if (sparse(row, src)) { row$status <- "sparse"; return(list(row = row)) }
  cv <- usable(f1, cov); rhs <- c(term, cv); if (fixed) rhs <- c(rhs, "factor(site)")
  ms <- lapply(imps, function(di) { f <- di[keep & !is.na(di[[term]]), ]; if (fixed) f <- f[f$site %in% f1$site, ]; m <- glm_cl(f, rhs, y, cl); if (!is.null(m)) m$data <- f; m })
  if (any(vapply(ms, is.null, TRUE))) { row$status <- "unstable"; return(list(row = row)) }
  r <- rubin(vapply(ms, function(m) coef(m$fit)[[term]], 0), vapply(ms, function(m) m$V[term, term], 0))
  out <- list(row = fill(row, r[["est"]], r[["se"]])); if (return_models) out$models <- ms; out
}

## Standardized risk with exposure set to a value for every patient: per imputation, then pooled on the logit scale
std_at <- function(m, setter) { X <- model.matrix(m$fit); b <- coef(m$fit); M <- setter(X); q <- plogis(drop(M %*% b))
  list(p = mean(q), g = colMeans(M * (q * (1 - q)))) }
pool_logit <- function(ps, ses) { r <- rubin(qlogis(ps), (ses / (ps * (1 - ps)))^2)
  c(risk = plogis(r[["est"]]), lo = plogis(r[["est"]] - Z * r[["se"]]), hi = plogis(r[["est"]] + Z * r[["se"]])) }
margins_mi <- function(ms, low = 40, high = 50) {
  set_x <- function(v) function(X) { X[, "x"] <- v / 10; X }
  per <- lapply(ms, function(m) { a <- std_at(m, set_x(low)); h <- std_at(m, set_x(high))
    g1 <- h$g - a$g; g2 <- h$g / h$p - a$g / a$p
    c(pa = a$p, sa = sqrt(drop(t(a$g) %*% m$V %*% a$g)), ph = h$p, sh = sqrt(drop(t(h$g) %*% m$V %*% h$g)),
      d = h$p - a$p, sd = sqrt(drop(t(g1) %*% m$V %*% g1)), lr = log(h$p / a$p), slr = sqrt(drop(t(g2) %*% m$V %*% g2))) })
  P <- do.call(rbind, per); ra <- pool_logit(P[, "pa"], P[, "sa"]); rh <- pool_logit(P[, "ph"], P[, "sh"])
  d <- rubin(P[, "d"], P[, "sd"]^2); l <- rubin(P[, "lr"], P[, "slr"]^2)
  rbind(data.frame(measure = "risk_difference_pp", risk40 = ra[["risk"]], risk50 = rh[["risk"]], effect = 100 * d[["est"]],
                   lo = 100 * (d[["est"]] - Z * d[["se"]]), hi = 100 * (d[["est"]] + Z * d[["se"]]), p = 2 * pnorm(-abs(d[["est"]] / d[["se"]]))),
        data.frame(measure = "risk_ratio", risk40 = ra[["risk"]], risk50 = rh[["risk"]], effect = exp(l[["est"]]),
                   lo = exp(l[["est"]] - Z * l[["se"]]), hi = exp(l[["est"]] + Z * l[["se"]]), p = 2 * pnorm(-abs(l[["est"]] / l[["se"]]))))
}

rcs3 <- function(x, k) { h <- function(z) pmax(z, 0)^3
  (h(x - k[1]) - (k[3] - k[1]) / (k[3] - k[2]) * h(x - k[2]) + (k[2] - k[1]) / (k[3] - k[2]) * h(x - k[3])) / (k[3] - k[1])^2 }

bind_fill <- function(l) { l <- Filter(Negate(is.null), l); cols <- unique(unlist(lapply(l, names)))
  do.call(rbind, lapply(l, function(x) { x[setdiff(cols, names(x))] <- NA; x[cols] })) }
exact_ci <- function(k, n) { ci <- binom.test(k, n)$conf.int; c(k / n, ci[1], ci[2]) }
