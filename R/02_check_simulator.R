source(file.path(Sys.getenv("LFC_ROOT"), "R/config.R"))
source(file.path(ROOT, "R/lib_fit.R"))
set.seed(SEED)
W <- readRDS(file.path(WORK, "wpp.rds"))
n <- 5000
res <- list()

for (id in c("Sweden_F", "UnitedStates_M")) {
  lc0 <- NULL
  for (mn in MODELS) {
    p <- W[[id]]
    ag <- if (mn %in% c("CBD", "M7")) AGES_CBD else AGES
    t1 <- system.time(f <- fit_model(mn, p, 2000, ag, lc0))[3]
    if (mn == "LC") lc0 <- f
    t2 <- system.time(x <- fans(f, p, 15L, n))[3]
    for (j in c("fit", "actual")) {
      s <- simulate(f, nsim = n, h = 15, gc.order = f$gc_order, jumpchoice = j)$rates
      if (mn %in% c("CBD", "M7")) s <- -log(1 - s)
      q <- rowQuantiles(matrix(log(s), ncol = n), probs = c(.025, .5, .975))
      k <- if (j == "fit") "F1" else "F2"
      w <- q[, 3] - q[, 1]
      res[[length(res) + 1]] <- data.table(id, mn,
        jump = j, sec_fit = round(t1, 1), sec_fan = round(t2,
          1), width_ratio = round(mean((x[[paste0(k, "_u95")]] - x[[paste0(k, "_l95")]]) / w), 3),
        med_shift = round(max(abs(x[[paste0(k, "_med")]] - q[, 2]) / w),
          3), end_shift = round(max(abs(x[[paste0(k, "_l95")]] - q[, 1]) / w,
          abs(x[[paste0(k, "_u95")]] - q[, 3]) / w), 3)
      )
    }
  }
}

r <- rbindlist(res)
print(r)
fwrite(r, file.path(ROOT, "results",
  if (Sys.getenv("LFC_COHORT",
    "arima110") == "stmomo") "simulator_check_stmomo.csv" else "simulator_check.csv"))
stopifnot(all(abs(r$width_ratio - 1) < .03), all(r$med_shift < .06), all(r$end_shift < .12))
