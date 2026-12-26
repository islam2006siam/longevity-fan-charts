CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_fit.R"))
options(width = 190)
a <- commandArgs(TRUE)
stopifnot(Sys.getenv("LFC_COHORT") == "stmomo")
P <- readRDS(file.path(WORK, "wpp.rds"))
A <- readRDS(file.path(a[2], "archive_main_wpp.rds"))[model == "M7" & t == 2007 & h == 10]
out <- list()

for (i in c("France_F", "RepublicofKorea_F", "Canada_F", "France_M")) {
  p <- P[[i]]
  f <- fit_model("M7", p, 2007, 55:89)
  stopifnot(identical(f$gc_order, c(2, 0, 0)))
  r <- function(x) log(-log1p(-x))
  ag <- as.character(c(55, 60, 65, 70, 75, 80, 85, 89))
  obs <- log(p$D / p$E)
  fo <- suppressWarnings(forecast(f, h = 10, gc.order = c(2, 0, 0), gc.include.constant = TRUE))
  s10 <- r(fo$rates[, 10])
  names(s10) <- 55:89
  x <- readRDS(file.path(WORK, sprintf("parts/%s/wpp__%s__2007.rds", a[1], i)))
  stopifnot(identical(x$cohort, "stmomo"))
  n <- x$d[model == "M7" & h == 10]
  new <- setNames(n$F1_med / 1e4, n$age)
  o <- A[id == i]
  old <- setNames(o$F1_med / 1e4, o$age)
  g <- f$gc
  k <- which(is.finite(g))
  ar <- forecast::Arima(g[1:max(k)], order = c(2, 0, 0), include.constant = TRUE)
  co <- coef(ar)
  cat("\n", i, " ar1:", round(co[1], 3), " ar2:", round(co[2], 3), " mean:", round(co[3], 3),
    " largest inverse root:", round(max(Mod(1 / polyroot(c(1, -co[1], -co[2])))), 3), "\n")
  print(round(rbind(observed_2017 = obs[ag, "2017"], ours_ARIMA200 = new[ag], StMoMo_ARIMA200 = s10[ag],
    ours_saved_ARIMA110 = old[ag]),
  2))
  out[[i]] <- data.table(id = i, age = 55:89, observed = obs[as.character(55:89), "2017"],
    ours_200 = new[as.character(55:89)], stmomo_200 = s10[as.character(55:89)], ours_110 = old[as.character(55:89)])
}

o <- rbindlist(out)
fwrite(o, file.path(ROOT, "results/cohort_check_m7.csv"))

print(o[, .(largest_gap_ours_vs_StMoMo = round(max(abs(ours_200 - stmomo_200)), 3),
  mean_error_ARIMA200 = round(mean(ours_200 - observed),
    3), mean_error_ARIMA110 = round(mean(ours_110 -
    observed), 3), mean_error_ages_55_67_ARIMA200 = round(mean((ours_200 -
    observed)[age <= 67]), 3), mean_error_ages_55_67_ARIMA110 = round(mean((ours_110 - observed)[age <= 67]), 3)),
by = id])
