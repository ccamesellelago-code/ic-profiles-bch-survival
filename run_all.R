# =============================================================================
# run_all.R - runs the whole pipeline from the repository root
#   Simulated data (default):  Rscript run_all.R
#   LASA data:                  IC_DATA_SOURCE=lasa LASA_DIR=/path/to/objects Rscript run_all.R
#   Quick test (few simulations and replicates): IC_QUICK=1 Rscript run_all.R
# The full-pipeline bootstrap (04) takes hours with 2000 replicates; it is skipped unless IC_BOOT=1.
# =============================================================================

source_clean <- function(f) { cat("\n==== ", f, " ====\n"); sys.source(f, envir = new.env()) }
src <- Sys.getenv("IC_DATA_SOURCE", "simulated")

if (src == "simulated" && !file.exists("data/simulated/outcomes.rds")) source_clean("scripts/00_simulate_data.R")
if (src == "lasa") source_clean("scripts/00_prepare_lasa_data.R")
source_clean("scripts/01_lpa.R")

out_dir <- file.path("output", src)
for (r in c("reports/02_mortality.Rmd", "reports/03_disability.Rmd")) {
  cat("\n==== ", r, " ====\n")
  rmarkdown::render(r, output_dir = out_dir, knit_root_dir = getwd(), envir = new.env(), quiet = TRUE)
}
if (Sys.getenv("IC_BOOT", "0") == "1") source_clean("scripts/04_bootstrap_full_pipeline.R")
for (lang in c("en", "es")) { Sys.setenv(IC_LANG = lang); source_clean("scripts/05_figures.R") }
cat("\nDone. Results in", out_dir, "\n")
