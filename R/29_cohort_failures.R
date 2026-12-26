CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_fit.R"))
options(width = 220, datatable.print.class = FALSE)
nw <- as.integer(commandArgs(TRUE)[1])
AR <- file.path(WORK, "art")
TB <- file.path(ROOT, "results")
RUN <- list(UN = c("wpp", "coh"), HMD = c("hmd", "coh"), Early = c("hist", "cohearly"))

J <- rbindlist(lapply(names(RUN), function(s) {
  x <- fread(file.path(AR, sprintf("failures_%s_%s.csv", RUN[[s]][2], RUN[[s]][1])))
  x[model %in% c("PLAT", "M7"), .(set = s, src, id, t, model, why)]
}))

D <- setNames(lapply(unique(J$src), function(s) readRDS(file.path(WORK, paste0(s, ".rds")))), unique(J$src))

one <- function(i) {
  r <- J[i]
  p <- D[[r$src]][[r$id]]
  ag <- if (r$model == "M7") 55:89 else 50:89
  msg <- function(e) paste("ERROR", conditionMessage(e))
  f <- tryCatch(fit_model(r$model, p, r$t, ag), error = function(e) conditionMessage(e))
  if (is.character(f)) return(data.table(r, fit = f, stmomo = NA_character_, ours = NA_character_,
    arima110 = NA_character_, no_leading_na = NA_character_))
  g <- f$gc
  fin <- which(is.finite(g))
  last <- max(fin)
  ar <- function(x, od) tryCatch(
    {
      forecast::Arima(x, order = od, include.constant = TRUE)
      "ok"
    },
    error = msg
  )
  st <- tryCatch(
    {
      suppressWarnings(forecast(f, h = H, gc.order = c(2, 0, 0)))
      "ok"
    },
    error = msg
  )
  data.table(r, fit = "ok", stmomo = st, ours = ar(g[1:last], c(2, 0, 0)),
    arima110 = ar(g[1:last], c(1, 1, 0)), no_leading_na = ar(g[min(fin):last], c(2, 0, 0)))
}

library(parallel)
cl <- makeCluster(nw)
clusterExport(cl, c("J", "D", "CODE", "H"))

invisible(clusterEvalQ(cl, {
  source(file.path(CODE, "config.R"))
  source(file.path(CODE, "lib_fit.R"))
  NULL
}))

o <- rbindlist(parLapplyLB(cl, seq_len(nrow(J)), one, chunk.size = 1))
stopCluster(cl)
fwrite(o, file.path(TB, "cohort_failures_stmomo.csv"))
o[, same_message := sub("^ERROR ", "", stmomo) == why]

print(o[, .(
  failed = .N, model_fit_ok = sum(fit == "ok"), stmomo_fails_too = sum(grepl("^ERROR",
    stmomo)), stmomo_same_message = sum(same_message,
    na.rm = TRUE), stmomo_ok = sum(stmomo == "ok", na.rm = TRUE),
  ours_fails_again = sum(grepl("^ERROR", ours)), arima110_ok = sum(arima110 == "ok",
    na.rm = TRUE), ok_without_leading_na = sum(no_leading_na == "ok", na.rm = TRUE)
), by = .(set, model)])

print(o[fit != "ok" | stmomo == "ok" | !grepl("^ERROR", ours)])
