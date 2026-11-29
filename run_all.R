## Reproduces every table and figure from the original PhysioNet files.
## Usage: Rscript run_all.R <mimic_root> <eicu_root> <private_dir> [output_dir]
##   mimic_root  folder of MIMIC-IV v3.1 containing hosp/ and icu/
##   eicu_root   folder of eICU-CRD v2.0 containing the csv.gz tables
##   private_dir folder outside this repository for patient-level extracts
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript run_all.R <mimic_root> <eicu_root> <private_dir> [output_dir]")
out <- if (length(args) >= 4) args[4] else "output"
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
rs <- file.path(R.home("bin"), "Rscript")
step <- function(script, ...) {
  st <- system2(rs, c(shQuote(file.path(here, "R", script)), vapply(c(...), shQuote, "")))
  if (st == 3) { message("Primary criterion not met; later steps skipped."); quit(status = 3) }
  if (st != 0) stop(script, " failed")
}
if (!all(file.exists(file.path(args[3], c("mimic.parquet", "eicu.parquet")))))
  step("01_extract.R", args[1], args[2], args[3])
step("02_analysis.R", args[3], file.path(out, "results"))
step("03_tables.R", file.path(out, "results"), file.path(out, "tables"))
step("04_figures.R", file.path(out, "results"), file.path(out, "figures"))
pk <- c("DBI", "duckdb", "sandwich", "mice", "pROC", "survival", "ggplot2", "patchwork", "ragg", "flextable", "officer")
writeLines(c(R.version.string, sprintf("%s %s", pk, vapply(pk, function(x) as.character(packageVersion(x)), ""))),
           file.path(out, "sessionInfo.txt"))
