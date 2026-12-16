# ============================================
# Lab 6 - Network dynamics
# run_all: runs every script in order (from the code/ folder)
# Authors: Brisa Cisneros, Ida Kallevik
# ============================================

# dotted names so the scripts do not overwrite them
.t_all <- Sys.time()
for (.scr in c("02_validation.R", "03_simulate_main.R", "04_replicates.R", "05_analysis.R",
               "06_m0_sweep.R", "07_figures.R", "08_tables.R")) {
  cat("\n=====", .scr, "=====\n")
  .t0 <- Sys.time()
  source(.scr, echo = FALSE)
  cat(.scr, "done in", round(as.numeric(difftime(Sys.time(), .t0, units = "mins")), 1), "min\n")
}
cat("\nTotal:", round(as.numeric(difftime(Sys.time(), .t_all, units = "mins")), 1), "min\n")
print(sessionInfo())
