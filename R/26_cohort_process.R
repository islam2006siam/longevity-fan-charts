CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
library(parallel)
options(width = 200, datatable.print.class = FALSE)
nw <- as.integer(commandArgs(TRUE)[1])
TB <- file.path(ROOT, "results")
D <- list(wpp = readRDS(file.path(WORK, "wpp.rds")), hmd = readRDS(file.path(WORK, "hmd.rds")))
J <- rbindlist(lapply(names(D), function(s) CJ(src = s, id = names(D[[s]]), t = ORIGINS_TEST)))

one <- function(i) {
  r <- J[i]
  p <- D[[r$src]][[r$id]]
  f <- tryCatch(fit_model("M7", p, r$t, AGES_CBD), error = function(e) NULL)
  if (is.null(f)) return(data.table(src = r$src, id = r$id, sex = p$sex, t = r$t, fit = FALSE))
  g <- f$gc
  last <- max(which(is.finite(g)))
  x <- g[1:last]
  sdg <- sd(x, na.rm = TRUE)
  a <- tryCatch(
    {
      m <- forecast::Arima(x, order = c(1, 1, 0), include.constant = TRUE)
      list(phi = coef(m)[["ar1"]], f10 = as.numeric(forecast::forecast(m, h = 15)$mean[c(5, 10, 15)]))
    },
    error = function(e) NULL
  )
  b <- tryCatch(
    {
      m <- forecast::Arima(x, order = c(2, 0, 0), include.constant = TRUE)
      co <- coef(m)
      list(ar1 = co[["ar1"]], ar2 = co[["ar2"]], mean = co[["intercept"]],
        root = max(Mod(1 / polyroot(c(1, -co[["ar1"]], -
          co[["ar2"]])))), f10 = as.numeric(forecast::forecast(m,
          h = 15)$mean[c(5, 10, 15)]))
    },
    error = function(e) conditionMessage(e)
  )
  data.table(
    src = r$src, id = r$id, sex = p$sex, t = r$t, fit = TRUE, g_last = g[last], g_sd = sdg, phi110 = if (is.null(a)) NA_real_ else a$phi, ok200 = is.list(b), why200 = if (is.list(b)) "" else b, ar1 = if (is.list(b)) b$ar1 else NA_real_, ar2 = if (is.list(b)) b$ar2 else NA_real_, mean200 = if (is.list(b)) b$mean else NA_real_, root200 = if (is.list(b)) b$root else NA_real_,
    g5_110 = if (is.null(a)) NA_real_ else a$f10[1], g10_110 = if (is.null(a)) NA_real_ else a$f10[2], g15_110 = if (is.null(a)) NA_real_ else a$f10[3], g5_200 = if (is.list(b)) b$f10[1] else NA_real_, g10_200 = if (is.list(b)) b$f10[2] else NA_real_, g15_200 = if (is.list(b)) b$f10[3] else NA_real_
  )
}

cl <- makeCluster(nw)
clusterExport(cl, c("D", "J", "CODE"))

invisible(clusterEvalQ(cl, {
  source(file.path(CODE, "config.R"))
  source(file.path(CODE, "lib_fit.R"))
  NULL
}))

R <- rbindlist(parLapplyLB(cl, seq_len(nrow(J)), one, chunk.size = 5), fill = TRUE)
stopCluster(cl)
fwrite(R, file.path(TB, "cohort_m7_process.csv"))
cat("M7 fits:", nrow(R), " converged:", sum(R$fit), " ARIMA(2,0,0) estimated:", sum(R$ok200, na.rm = TRUE),
  "\n")
R[, `:=`(move110 = (g10_110 - g_last) / g_sd, move200 = (g10_200 - g_last) / g_sd)]

S <- R[fit == TRUE, .(
  fits = .N, failed200 = sum(!ok200), phi110_median = median(phi110,
    na.rm = TRUE), phi110_above_0.9 = sum(phi110 > .9, na.rm = TRUE), root200_median = median(root200, na.rm = TRUE), root200_above_0.99 = sum(root200 > .99, na.rm = TRUE), sum_ar_median = median(ar1 + ar2, na.rm = TRUE),
  move110_median_abs = median(abs(move110), na.rm = TRUE), move200_median_abs = median(abs(move200),
    na.rm = TRUE), move_ratio_median = median(abs(move200) / abs(move110), na.rm = TRUE), corr_moves = cor(move110, move200, use = "complete.obs", method = "spearman")
), by = .(src, sex)]

fwrite(S, file.path(TB, "cohort_m7_process_summary.csv"))
print(S[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])

print(R[fit == TRUE & phi110 > .9,
  .(fits = .N, failed200 = sum(!ok200), root200_above_0.99 = sum(root200 > .99, na.rm = TRUE),
    move110_median_abs = round(median(abs(move110), na.rm = TRUE),
      2), move200_median_abs = round(median(abs(move200), na.rm = TRUE), 2)), by = .(src, sex)])
