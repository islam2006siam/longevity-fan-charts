CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 190, datatable.print.class = FALSE, datatable.print.keys = FALSE)
TB <- file.path(ROOT, "results")
HS <- c(1, 5, 10, 15)
ME <- c("raw", "own", "all", "blend")
B <- 2000
WIN <- 25L
set.seed(SEED)
NM <- c(wpp = "UN data", hmd = "HMD")
k <- c("id", "model", "band", "t", "h")
af <- function(kind, tag, s, ext = "rds") file.path(WORK, sprintf("art/%s_%s_%s.%s", kind, tag, s, ext))
rd <- function(tag, s) readRDS(af("calib", tag, s))[fan == "F3" & level == 95 & t0cal == 1978 &
  method %in% ME & is.finite(q)]

full <- function(C) {
  ok <- C[, .N, by = k][N == length(ME)]
  C[ok, on = k][, N := NULL][]
}

boot <- function(g) {
  m <- nrow(g)
  b <- replicate(B, {
    i <- sample.int(m, m, TRUE)
    sum(g$x[i]) / sum(g$n[i])
  })
  c(sum(g$x) / sum(g$n), quantile(b, c(.025, .975)), m)
}

res <- list()
dif <- list()
info <- list()

for (s in names(NM)) {
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  BB <- rbindlist(lapply(P, function(x) data.table(id = x$id, block = x$block)))
  ny <- rbindlist(lapply(P,
    function(x) data.table(id = x$id, t = ORIGINS,
      years = sapply(ORIGINS, function(o) sum(x$years <= o & x$years >= 1950)))))
  same <- ny[years <= WIN]
  rw <- readRDS(af("raw", "win", s))[model %in% c("LC", "APC")][same, on = c("id", "t"), nomatch = NULL]
  rm0 <- readRDS(af("raw", "main", s))[model %in% c("LC", "APC")][same, on = c("id", "t"), nomatch = NULL]
  kk <- c("id", "model", "band", "t", "h", "fan", "level")
  setkeyv(rw, kk)
  setkeyv(rm0, kk)
  ident <- nrow(rw) > 0 && isTRUE(all.equal(rw[, c(kk, "n", "cov", "below", "above", "w", "is"),
    with = FALSE],
  rm0[, c(kk, "n", "cov", "below", "above", "w", "is"),
    with = FALSE], check.attributes = FALSE, tolerance = 0))
  cat(sprintf("%s: %d fits (population x origin) with %d or fewer years; Lee-Carter and APC results identical to the main run there: %s (%d rows)\n",
    s, nrow(same), WIN, if (nrow(same)) ident else "no such fit", nrow(rw)))
  stopifnot(nrow(same) == 0 || ident)
  nlim <- 0L
  if (nrow(same)) {
    ka <- c("id", "model", "t", "h", "age")
    aw <- readRDS(af("archive", "win", s))[model %in% c("LC", "APC")][same, on = c("id", "t"), nomatch = NULL]
    am <- readRDS(af("archive", "main", s))[model %in% c("LC", "APC")][same, on = c("id", "t"),
      nomatch = NULL]
    setkeyv(aw, ka)
    setkeyv(am, ka)
    lim <- c("y", grep("^F[123]_", names(aw), value = TRUE))
    stopifnot(nrow(aw) > 0, nrow(aw) == nrow(am), identical(aw[, ka, with = FALSE], am[, ka, with = FALSE]),
      sapply(lim, function(v) identical(aw[[v]], am[[v]])))
    nlim <- nrow(aw)
    cat(sprintf("%s: interval limits of these fits identical to the main run: TRUE (%d rows, %d columns)\n",
      s, nlim, length(lim)))
    rm(aw, am)
    gc()
  }
  fw <- fread(af("failures", "win", s, "csv"))
  fm <- fread(af("failures", "main", s, "csv"))
  cat(s, ": failed fits, window run", nrow(fw), "; main run, same three models",
    if (nrow(fm)) fm[model %in% c("LC", "APC", "CBD", "ALL"), .N] else 0, "\n")
  if (nrow(fw)) print(fw)
  V <- full(rd("win", s))
  M <- full(rd("main", s))[model %in% unique(V$model)]
  stopifnot(setequal(unique(V$model), c("LC", "APC", "CBD")))
  kv <- unique(V[, c(k, "n"), with = FALSE])
  km <- unique(M[, c(k, "n"), with = FALSE])
  both <- merge(kv, km, by = c(k, "n"))
  cat(sprintf("%s: cells window run %d, main run %d, shared with the same number of ages %d\n", s, nrow(kv),
    nrow(km), nrow(both)))
  both[, n := NULL]
  V <- V[both, on = k]
  M <- M[both, on = k]
  tu <- readRDS(af("tuning", "win", s))
  tm <- readRDS(af("tuning", "main", s))
  info[[s]] <- data.table(src = s, fits_same_window = nrow(same), failed_window = nrow(fw),
    cells_window = nrow(kv), cells_main = nrow(km), cells_shared = nrow(both), blend_weight_window = tu$lambda, blend_weight_main = tm$lambda, limit_rows_identical = nlim)
  sm <- function(C, lab) C[h %in% HS & method %in% c("raw", "all"),
    .(src = s, window = lab, n = sum(n), cov = sum(cov) / sum(n), width = sum(w) / sum(n),
      is = sum(is) / sum(n)), by = .(method, h)]
  res[[s]] <- rbind(sm(M, "all"), sm(V, "25"))
  W <- merge(dcast(M, id + model + band + t + h + n ~ method, value.var = "is")[,
    .(id, model, band, t, h, n, raw_a = raw, all_a = all)],
  dcast(V, id + model + band + t + h ~ method, value.var = "is")[,
    .(id, model, band, t, h, raw_w = raw, all_w = all)], by = k)
  W[BB, block := i.block, on = "id"]
  stopifnot(!anyNA(W$block), nrow(W) == nrow(both))
  CMP <- list("pool minus raw, all years" = quote(all_a - raw_a),
    "pool minus raw, 25 years" = quote(all_w - raw_w), "25 years minus all years, raw" = quote(raw_w -
      raw_a), "25 years minus all years, pool" = quote(all_w - all_a))
  dif[[s]] <- rbindlist(lapply(names(CMP), function(cn) rbindlist(lapply(HS, function(hh) {
    d <- W[h == hh]
    g <- d[, .(x = sum(eval(CMP[[cn]])), n = sum(n)), by = block]
    b <- boot(g)
    data.table(src = s, comparison = cn, h = hh, diff = b[1], lo = b[2], hi = b[3], blocks = b[4],
      n = sum(d$n))
  }))))
}

res <- rbindlist(res)
dif <- rbindlist(dif)
info <- rbindlist(info)
fwrite(res, file.path(TB, "window.csv"))
fwrite(dif, file.path(TB, "window_diff.csv"))
fwrite(info, file.path(TB, "window_info.csv"))
print(info)
print(dcast(res, src + window + method ~ h, value.var = c("cov", "width", "is"))[,
  lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
print(dcast(dif[, .(src, comparison, h,
  v = sprintf("%+.3f [%+.3f,%+.3f]%s", diff, lo, hi, fifelse(hi < 0, "*", fifelse(lo > 0, "!", ""))))],
src + comparison ~ h, value.var = "v"))
