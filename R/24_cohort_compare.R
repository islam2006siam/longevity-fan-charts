CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 230, datatable.print.class = FALSE, datatable.print.keys = FALSE, datatable.print.nrows = 300)
a <- commandArgs(TRUE)
OLD <- a[1]
AR <- file.path(WORK, "art")
TB <- file.path(ROOT, "results")
B <- 2000
HS <- c(1, 5, 10, 15)
ME <- c("raw", "own", "all", "blend")
NEWM <- c("PLAT", "M7")
RUN <- list(UN = list(src = "wpp", old = "main", new = "coh"),
  HMD = list(src = "hmd", old = "main", new = "coh"), Early = list(src = "hist", old = "early",
    new = "cohearly"), `Early, no war errors` = list(src = "hist", old = "nowar", new = "cohnowar"))
MS <- list(`six models` = MODELS, `without M7` = setdiff(MODELS, "M7"), PLAT = "PLAT", M7 = "M7")
k6 <- c("id", "sex", "model", "band", "t", "h")
meta <- function(s) rbindlist(lapply(readRDS(file.path(WORK, paste0(s, ".rds"))),
  function(x) data.table(id = x$id, sex = x$sex, block = x$block)))
fl <- function(k, r, v, ext = "rds") file.path(if (v == "old") OLD else AR,
  sprintf("%s_%s_%s.%s", k, r[[v]], r$src, ext))
rd <- function(k, r, v) readRDS(fl(k, r, v))

bt <- function(x, n, block) {
  g <- data.table(x = x, n = n, block = block)[, .(x = sum(x), n = sum(n)), keyby = block]
  k <- nrow(g)
  set.seed(SEED)
  b <- replicate(B, {
    i <- sample.int(k, k, TRUE)
    sum(g$x[i]) / sum(g$n[i])
  })
  list(v = sum(g$x) / sum(g$n), lo = unname(quantile(b, .025)), hi = unname(quantile(b, .975)))
}

stat <- function(W, m) {
  b <- bt(W[[paste0("cov_", m)]], W$n, W$block)
  list(cov = b$v, cov_lo = b$lo, cov_hi = b$hi, width = sum(W[[paste0("w_", m)]]) / sum(W$n),
    iscore = sum(W[[paste0("is_", m)]]) / sum(W$n), n = sum(W$n))
}

dstat <- function(W, m) {
  b <- bt(W[[paste0("is_", m)]] - W$is_raw, W$n, W$block)
  list(diff = b$v, lo = b$lo, hi = b$hi, pct = 100 * b$v / (sum(W$is_raw) / sum(W$n)))
}

RES <- DIF <- RAWM <- CNT <- CELLS <- POP <- TU <- FL <- list()

for (s in names(RUN)) {
  r <- RUN[[s]]
  M <- meta(r$src)
  main <- r$src != "hist"
  cat("\n", s, format(Sys.time(), "%H:%M"), "\n")
  tu <- list(old = rd("tuning", r, "old"), new = rd("tuning", r, "new"))
  TU[[s]] <- data.table(set = s, blend_weight_old = tu$old$lambda, blend_weight_new = tu$new$lambda,
    aci_rate_old = tu$old$gamma, aci_rate_new = tu$new$gamma)
  for (v in c("old", "new")) {
    f <- fl("failures", r, v, "csv")
    f <- if (file.exists(f) && file.size(f) > 0) fread(f)[model != "ALL"] else data.table(id = character(),
      t = integer(), model = character(), why = character())
    f[M, sex := i.sex, on = "id"]
    FL[[paste(s, v)]] <- f[, .(set = s, spec = v, id, sex, t, model, why)]
  }
  R <- lapply(c(old = "old", new = "new"), function(v) {
    x <- rd("raw", r, v)[fan == "F3" & level == 95]
    x[M, block := i.block, on = "id"]
    x
  })
  both <- merge(R$old[, ..k6], R$new[, ..k6], by = k6)
  for (v in c("old", "new")) for (cs in c("both", "own")) {
    x <- if (cs == "both") R[[v]][both, on = k6] else R[[v]]
    xt <- x[t %in% ORIGINS_TEST & h %in% HS]
    for (sx in c("all", "F", "M")) {
      y <- if (sx == "all") xt else xt[sex == sx]
      RAWM[[length(RAWM) + 1]] <- y[,
        {
          b <- bt(cov, n, block)
          .(set = s, spec = v, cells = cs, sexes = sx, coverage = b$v, lo = b$lo, hi = b$hi,
            width = sum(w) / sum(n), iscore = sum(is) / sum(n), below = sum(below) / sum(n), above = sum(above) / sum(n), n = sum(n), fits = uniqueN(paste(id,
              t)))
        },
        by = .(model, h)
      ]
    }
    for (pd in c("test period", "outcomes by 1993")) {
      y <- if (pd == "test period") x[t %in% ORIGINS_TEST] else x[t + h <= 1993]
      mm <- y[, .(is = sum(is) / sum(n)), by = .(sex, id, model)]
      mm[, med := median(is[model != "M7"]), by = .(sex, id)]
      CNT[[length(CNT) + 1]] <- mm[model == "M7",
        .(set = s, spec = v, cells = cs, period = pd, pops = .N, over_twice = sum(is > 2 * med),
          median_ratio = median(is / med)), by = sex]
    }
  }
  mets <- if (main) c("raw", "own", "region", "cluster", "nn5", "random", "all", "all_peers", "blend") else ME
  Wl <- lapply(c(old = "old", new = "new"), function(v) {
    x <- rd("calib", r, v)[fan == "F3" & level == 95 & t0cal == 1978 & method %in% mets]
    ok <- x[, .(g = all(is.finite(q) | method == "raw") & all(is.finite(is)) & .N == length(mets)),
      by = k6][g == TRUE]
    W <- dcast(x[method %in% ME][ok, on = k6], id + sex + model + band + t + h + n ~ method,
      value.var = c("is", "cov", "w"))
    W[M, block := i.block, on = "id"]
    stopifnot(W$t %in% ORIGINS_TEST)
    W
  })
  kb <- merge(Wl$old[, ..k6], Wl$new[, ..k6], by = k6)
  u <- merge(Wl$old[!model %in% NEWM], Wl$new[!model %in% NEWM], by = c(k6, "n"))
  stopifnot(nrow(u) == nrow(Wl$old[!model %in% NEWM]), nrow(u) == nrow(Wl$new[!model %in% NEWM]))
  for (m in c("raw", "own", "all")) for (q in c("is", "cov",
    "w")) stopifnot(isTRUE(all.equal(u[[paste0(q, "_", m, ".x")]], u[[paste0(q, "_", m, ".y")]])))
  cat("LC, APC, RH, CBD:", nrow(u),
    "cells; raw, own history and pool identical in both runs; blend identical:", isTRUE(all.equal(u$is_blend.x,
      u$is_blend.y)), "\n")
  CELLS[[s]] <- rbindlist(lapply(c("all", MODELS), function(m) {
    f <- function(x) if (m == "all") x else x[model == m]
    data.table(set = s, model = m, cells_old = nrow(f(Wl$old)), cells_new = nrow(f(Wl$new)),
      cells_both = nrow(f(kb)), outcomes_old = sum(f(Wl$old)$n), outcomes_new = sum(f(Wl$new)$n), outcomes_both = sum(f(Wl$old[kb,
        on = k6])$n))
  }))
  for (v in c("old", "new")) for (cs in c("both", "own")) {
    W <- if (cs == "both") Wl[[v]][kb, on = k6] else Wl[[v]]
    for (ms in names(MS)) {
      V <- W[model %in% MS[[ms]]]
      for (hh in c(99, HS)) {
        X <- if (hh == 99) V else V[h == hh]
        for (m in ME) RES[[length(RES) + 1]] <- c(list(set = s, spec = v, cells = cs, models = ms, h = hh,
          method = m),
        stat(X, m))
        for (m in ME[-1]) DIF[[length(DIF) + 1]] <- c(list(set = s, spec = v, cells = cs, models = ms, h = hh,
          method = m),
        dstat(X, m))
      }
      p <- V[, .(raw = sum(is_raw) / sum(n), own = sum(is_own) / sum(n), all = sum(is_all) / sum(n),
        blend = sum(is_blend) / sum(n)),
      by = .(id, sex)]
      POP[[length(POP) + 1]] <- p[,
        .(set = s, spec = v, cells = cs, models = ms, pops = .N, own_better = sum(own < raw),
          pool_better = sum(all < raw), blend_better = sum(blend < raw), median_ratio_pool = median(all / raw), worst_pool = max(all / raw), median_ratio_blend = median(blend / raw), worst_blend = max(blend / raw))]
    }
  }
  rm(R, Wl)
  gc()
}

RES <- rbindlist(RES)
DIF <- rbindlist(DIF)
RAWM <- rbindlist(RAWM)
CNT <- rbindlist(CNT)
CELLS <- rbindlist(CELLS)
POP <- rbindlist(POP)
TU <- rbindlist(TU)
FL <- rbindlist(FL)
FS <- FL[, .(failed = .N), by = .(set, spec, model, sex)]

for (k in c("RES", "DIF", "RAWM", "CNT", "CELLS", "POP", "TU", "FL", "FS")) fwrite(get(k),
  file.path(TB, sprintf("cohort_%s.csv",
    c(RES = "methods", DIF = "score_diff", RAWM = "raw_by_model", CNT = "m7_counts", CELLS = "cells",
      POP = "populations", TU = "tuning", FL = "failures", FS = "failures_summary")[k])))

f3 <- function(x) formatC(x, format = "f", digits = 3)
SP <- c(old = "ARIMA(1,1,0)", new = "ARIMA(2,0,0)")
print(TU)
print(dcast(FL[, .N, by = .(set, spec, model)], set + model ~ spec, value.var = "N", fill = 0))
print(dcast(FS[spec == "new"], set + model ~ sex, value.var = "failed", fill = 0))
print(FL[spec == "new" & model %in% NEWM, .N, by = .(set, why)])
print(CELLS)

print(dcast(RAWM[cells == "both" & model %in% NEWM & sexes == "all",
  .(set, model, spec = SP[spec], h,
    v = sprintf("%s [%s,%s] / %s / %s", f3(coverage), f3(lo), f3(hi), f3(width), f3(iscore)))],
set + model + spec ~ h, value.var = "v"))

print(dcast(RAWM[cells == "both" & model == "M7" & sexes != "all",
  .(set, sexes, spec = SP[spec], h, v = sprintf("%s / %s / %s", f3(coverage), f3(width), f3(iscore)))],
set + sexes + spec ~ h, value.var = "v"))
print(dcast(CNT[, .(set, cells, period, sex, spec = SP[spec],
  v = sprintf("%d of %d (median ratio %.2f)", over_twice, pops, median_ratio))],
set + cells + period + sex ~ spec, value.var = "v"))

for (ms in names(MS)) for (cs in c("both")) {
  print(dcast(RES[models == ms & cells == cs,
    .(set, method = factor(method, ME), spec = SP[spec], h,
      v = sprintf("%s / %s / %s", f3(cov), f3(width), f3(iscore)))],
  set + method + spec ~ h, value.var = "v"))
  print(dcast(DIF[models == ms & cells == cs,
    .(set, method = factor(method, ME), spec = SP[spec], h,
      v = sprintf("%+.3f [%+.3f,%+.3f] %+.0f%%%s", diff, lo, hi, pct,
        fifelse(hi < 0, " *", fifelse(lo > 0, " !", ""))))],
  set + method + spec ~ h, value.var = "v"))
}

print(POP[cells == "both",
  .(set, models, spec = SP[spec], pops, own_better, pool_better, blend_better,
    median_ratio_pool = round(median_ratio_pool, 2), worst_pool = round(worst_pool,
      2))][order(set, models, spec)])
