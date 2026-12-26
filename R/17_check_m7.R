CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_fit.R"))
options(width = 190)
P <- readRDS(file.path(WORK, "wpp.rds"))
A <- readRDS(file.path(WORK, "art/archive_main_wpp.rds"))[model == "M7" & t == 2007 & h == 10]

for (i in c("France_F", "RepublicofKorea_F", "Canada_F", "France_M")) {
  p <- P[[i]]
  f <- fit_model("M7", p, 2007, 55:89)
  r <- function(x) log(-log1p(-x))
  a <- as.character(c(55, 60, 65, 70, 75, 80, 85, 89))
  obs <- log(p$D / p$E)
  fit0 <- r(fitted(f, type = "rates"))[, "2007"]
  names(fit0) <- 55:89
  rm0 <- sqrt(mean((fit0 - obs[as.character(55:89), "2007"])^2))
  fo <- suppressWarnings(forecast(f, h = 10, gc.order = c(1, 1, 0), gc.include.constant = TRUE))
  s10 <- r(fo$rates[, 10])
  names(s10) <- 55:89
  fo0 <- suppressWarnings(forecast(f, h = 10, gc.order = c(0, 1, 0), gc.include.constant = FALSE))
  z10 <- r(fo0$rates[, 10])
  names(z10) <- 55:89
  m <- A[id == i]
  med <- setNames(m$F1_med / 1e4, m$age)
  g <- f$gc
  k <- which(is.finite(g))
  ar <- forecast::Arima(g[1:max(k)], order = c(1, 1, 0), include.constant = TRUE)
  cat("\n", i, " converged:", f$conv, " deviance/nobs:", round(f$deviance / f$nobs, 2),
    " rms misfit at 2007:", round(rm0, 3), " phi:", round(coef(ar)[1], 2), " drift:", round(coef(ar)[2],
      4), "\n")
  print(round(rbind(observed_2007 = obs[a, "2007"], fitted_2007 = fit0[a], observed_2017 = obs[a, "2017"],
    mine_2017 = med[a], StMoMo_2017 = s10[a], StMoMo_flat_cohort = z10[a]),
  2))
  OUT <- rbind(if (exists("OUT")) OUT,
    data.table(id = i, age = 55:89, observed_2017 = obs[as.character(55:89), "2017"],
      ours_2017 = med[as.character(55:89)], stmomo_2017 = s10[as.character(55:89)], stmomo_flat_cohort_2017 = z10[as.character(55:89)]))
  cat("last 8 cohort effects:", round(tail(g[k], 8), 2), " | kt1..3 mean yearly change:",
    round(rowMeans(diff(t(f$kt)) |> t()), 4), "\n")
}

fwrite(OUT, file.path(ROOT, "results/m7_check_stmomo.csv"))
print(OUT[, .(max_difference = round(max(abs(ours_2017 - stmomo_2017)), 4),
  max_error_M7 = round(max(abs(ours_2017 - observed_2017)), 2)),
by = id])
