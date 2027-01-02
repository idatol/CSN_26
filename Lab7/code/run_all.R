# Runs all scripts in the code folder, in order
for (.scr in c("02_task1.R", "03_task2.R", "05_extra.R", "05_checks.R")) {
  cat("\n=====", .scr, "=====\n")
  source(.scr, echo = FALSE)
}
