
for (.scr in c("02_task1.R", "03_task2.R", "04_sweep.R")) {
  cat("\n=====", .scr, "=====\n")
  source(.scr, echo = FALSE)
}
