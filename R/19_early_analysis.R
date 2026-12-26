CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 200, datatable.print.class = FALSE, datatable.print.keys = FALSE)
TB <- file.path(ROOT, "results")
AR <- file.path(WORK, "art")
B <- 2000
HS <- c(1, 5, 10, 15)
ME <- c("raw", "own", "all", "blend")
M <- rbindlist(lapply(readRDS(file.path(WORK, "hist.rds")),
  function(x) data.table(id = x$id, sex = x$sex, block = x$block)))

bt <- function(d) {
  set.seed(SEED)
  g <- d[, .(x = sum(x), n = sum(n)), by = block]
  k <- nrow(g)
  b <- replicate(B, {
    i <- sample.int(k, k, TRUE)
    sum(g$x[i]) / sum(g$n[i])
  })
  list(v = sum(g$x) / sum(g$n), lo = quantile(b, .025), hi = quantile(b, .975))
}

res <- list()
dif <- list()
pat <- list()
rho <- list()

for (tag in c("early", "nowar")) {
  R <- readRDS(file.path(AR, sprintf("raw_%s_hist.rds", tag)))[fan == "F3" & level == 95]
  R[M, block := i.block, on = "id"]
  tu <- readRDS(file.path(AR, sprintf("tuning_%s_hist.rds", tag)))
  cat("\n", tag, " blend weight", tu$lambda, " failures",
    nrow(tryCatch(fread(file.path(AR, "failures_early_hist.csv")), error = function(e) data.table())), "\n")
  C <- readRDS(file.path(AR, sprintf("calib_%s_hist.rds", tag)))[fan == "F3" & level == 95 & t0cal == 1978 &
    method %in% ME]
  W <- dcast(C, id + sex + model + band + t + h + n ~ method, value.var = c("is", "cov", "w"))
  n0 <- nrow(W)
  W <- W[is.finite(is_raw) & is.finite(is_own) & is.finite(is_all) & is.finite(is_blend)]
  W[M, block := i.block, on = "id"]
  stopifnot(W$t %in% ORIGINS_TEST)
  cat("cells kept", nrow(W), "of", n0, "; outcomes", sum(W$n), "\n")
  for (ms in c("without M7", "six models")) {
    V <- if (ms == "six models") W else W[model != "M7"]
    for (hh in c(99, HS)) {
      X <- if (hh == 99) V else V[h == hh]
      for (m in ME) {
        b <- bt(X[, .(block, x = get(paste0("cov_", m)), n)])
        res[[length(res) + 1]] <- data.table(tag, models = ms, h = hh, method = m, cov = b$v, lo = b$lo,
          hi = b$hi, width = X[, sum(get(paste0("w_", m))) / sum(n)], iscore = X[,
            sum(get(paste0("is_", m))) / sum(n)], n = X[, sum(n)])
      }
      for (m in ME[-1]) {
        b <- bt(X[, .(block, x = get(paste0("is_", m)) - is_raw, n)])
        dif[[length(dif) + 1]] <- data.table(tag, models = ms, h = hh, method = m, diff = b$v, lo = b$lo,
          hi = b$hi, pct = 100 * b$v / X[, sum(is_raw) / sum(n)])
      }
    }
    E <- R[t + h <= 1993 & (ms == "six models" | model != "M7"), .(early = sum(cov) / sum(n)), by = id]
    for (m in c("all", "blend")) {
      p <- merge(E, V[, .(raw = sum(cov_raw) / sum(n), new = sum(get(paste0("cov_", m))) / sum(n),
        ratio = sum(get(paste0("is_", m))) / sum(is_raw)),
      by = .(id, block)],
      by = "id")
      r0 <- cor(p$early, p$ratio, method = "spearman")
      set.seed(SEED)
      bl <- unique(p$block)
      b <- replicate(B, {
        q <- rbindlist(lapply(sample(bl, length(bl), TRUE), function(i) p[block == i]))
        cor(q$early, q$ratio, method = "spearman")
      })
      rho[[length(rho) + 1]] <- data.table(tag, models = ms, method = m, rho = r0,
        lo = quantile(b, .025, na.rm = TRUE), hi = quantile(b, .975,
          na.rm = TRUE), low_n = sum(p$early <= .95), low_better = sum(p$early <= .95 & p$ratio < 1), high_n = sum(p$early > .95), high_better = sum(p$early > .95 & p$ratio < 1))
      pat[[length(pat) + 1]] <- p[, `:=`(tag = tag, models = ms, method = m)]
    }
  }
  if (tag == "early") {
    bm <- R[t %in% ORIGINS_TEST & h %in% HS, bt(.SD[, .(block, x = cov, n)]), by = .(model, h),
      .SDcols = c("block", "cov", "n")]
    fwrite(bm, file.path(TB, "early_raw_by_model.csv"))
    print(dcast(bm, factor(model, MODELS) ~ h, value.var = "v"))
  }
}

res <- rbindlist(res)
dif <- rbindlist(dif)
rho <- rbindlist(rho)
pat <- rbindlist(pat, use.names = TRUE)
for (k in c("res", "dif", "rho", "pat")) fwrite(get(k), file.path(TB, sprintf("early_%s.csv", k)))

for (g in c("early", "nowar")) for (ms in c("without M7", "six models")) {
  print(dcast(res[tag == g & models == ms,
    .(h, method, v = sprintf("%.3f [%.3f,%.3f] / %.3f / %.3f", cov, lo, hi, width, iscore))],
  factor(method, ME) ~ h, value.var = "v"))
  print(dcast(dif[tag == g & models == ms,
    .(h, method, v = sprintf("%+.3f [%+.3f,%+.3f] %+.1f%%", diff, lo, hi, pct))],
  factor(method, ME) ~ h, value.var = "v"))
  print(rho[tag == g & models == ms])
}

print(pat[tag == "early" & models == "without M7" & method == "all"][order(early)])
