CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 200, datatable.print.class = FALSE)
TB <- file.path(ROOT, "results")
HS <- c(1, 5, 10, 15)
cnt <- list()
cov <- list()

for (s in c("wpp", "hmd")) {
  R <- readRDS(file.path(WORK, sprintf("art/raw_main_%s.rds", s)))[level == 95 & fan == "F3"]
  te <- R[t %in% ORIGINS_TEST]
  F <- fread(file.path(WORK, sprintf("art/failures_main_%s.csv", s)))
  np <- uniqueN(R$id)
  cnt[[s]] <- data.table(src = s, pops = np, fits_attempted = np * 31 * 6, fits_failed = nrow(F),
    fits_failed_test = sum(F$t >= 1994), test_outcomes = sum(te$n), test_outcomes_noM7 = te[model != "M7",
      sum(n)], all_outcomes = sum(R$n), test_cells = nrow(te))
  print(te[, .(outcomes = sum(n)), by = model])
  te[, cv := (t + h) %in% 2020:2022]
  print(te[, .(last_target = max(t + h))])
  x <- merge(te[h >= 11, .(all = sum(cov) / sum(n)), by = model],
    te[h >= 11 & !cv, .(excl = sum(cov) / sum(n)), by = model])
  x[, `:=`(src = s, diff = excl - all)]
  cov[[s]] <- x
  print(x[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
  C <- readRDS(file.path(WORK, sprintf("art/calib_main_%s.rds", s)))[fan == "F3" & level == 95 &
    t0cal == 1978 & method %in% c("raw", "own", "all", "blend")]
  C[, cv := (t + h) %in% 2020:2022]
  print(C[h >= 11, .(all = round(sum(cov) / sum(n), 3), excl = round(sum(cov[!cv]) / sum(n[!cv]), 3)),
    by = method])
  d <- C[h %in% HS, .(width = sum(w) / sum(n), score = sum(is) / sum(n), below = sum(below) / sum(n),
    above = sum(above) / sum(n)),
  by = .(method, h)]
  d[, penalty := score - width]
  print(d[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
  fwrite(d, file.path(TB, sprintf("score_parts_%s.csv", s)))
  b <- te[, .(cov = sum(cov) / sum(n), below = sum(below) / sum(n), above = sum(above) / sum(n)),
    by = .(band = factor(band, c("50-64", "65-74", "75-89")), hb = hband(h))]
  print(dcast(b, band ~ hb, value.var = "cov")[,
    lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
}

cnt <- rbindlist(cnt)
print(cnt)
fwrite(cnt, file.path(TB, "counts.csv"))
fwrite(rbindlist(cov), file.path(TB, "covid.csv"))

for (s in c("wpp", "hmd")) {
  r <- rbindlist(lapply(1:12,
    function(i) readRDS(file.path(WORK,
      sprintf("steps/main_%s/calib_F3_95_1978_%02d.rds", s, i)))[grepl("^rand", method) |
      method %in% c("region", "all")][, .(is = sum(is), n = sum(n), na = sum(is.na(q)),
      cov = sum(cov)), by = .(method, hb = hband(h))]))
  r <- r[, .(is = sum(is) / sum(n), cov = sum(cov) / sum(n), na = sum(na)), by = .(method, hb)]
  print(merge(r[grepl("rand", method),
    .(rand_min = round(min(is), 3), rand_med = round(median(is), 3), rand_max = round(max(is), 3),
      cov_med = round(median(cov), 3)), by = hb],
  dcast(r[!grepl("rand", method)], hb ~ method, value.var = "is")[,
    .(hb, region = round(region, 3), all = round(all, 3))], by = "hb"))
  w <- merge(r[grepl("rand", method)], r[method == "region", .(hb, reg = is)], by = "hb")
  print(w[, .(draws_worse_than_region = sum(is > reg)), by = hb])
}
