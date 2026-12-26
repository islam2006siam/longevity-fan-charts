CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 200, datatable.print.class = FALSE, datatable.print.keys = FALSE)
TB <- file.path(ROOT, "results")
set.seed(SEED)
B <- 2000

boot <- function(d) {
  g <- d[, .(x = sum(x), n = sum(n)), by = block]
  k <- nrow(g)
  b <- replicate(B, {
    i <- sample.int(k, k, TRUE)
    sum(g$x[i]) / sum(g$n[i])
  })
  c(sum(g$x) / sum(g$n), quantile(b, c(.025, .975)), k)
}

for (s in c("wpp", "hmd")) {
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  M <- rbindlist(lapply(P,
    function(x) data.table(id = x$id, country = x$country, sex = x$sex, block = x$block, core = x$core)))
  R <- readRDS(file.path(WORK, sprintf("art/raw_main_%s.rds", s)))[fan == "F3" & level == 95]
  E <- R[t + h <= 1993]
  e <- E[, .(is = sum(is) / sum(n), cov = sum(cov) / sum(n)), by = .(sex, model)]
  print(dcast(e, model ~ sex, value.var = c("is", "cov"))[,
    lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
  mm <- E[, .(is = sum(is) / sum(n)), by = .(sex, id, model)]
  mm[, med := median(is[model != "M7"]), by = .(sex, id)]
  print(mm[model == "M7", .(pops = .N, M7_over_twice_the_others = sum(is > 2 * med),
    median_ratio = round(median(is / med), 2)),
  by = sex])
  C <- readRDS(file.path(WORK, sprintf("art/calib_main_%s.rds", s)))[fan == "F3" & level == 95 &
    t0cal == 1978 & method %in% c("raw", "all", "blend")]
  W <- dcast(C, id + sex + model + band + t + h + n ~ method, value.var = c("is", "cov"))
  W <- W[is.finite(is_all) & is.finite(is_blend) & is.finite(is_raw)]
  W[M, `:=`(block = i.block, country = i.country, core = i.core), on = "id"]
  f <- function(d, by, lab) {
    r <- rbindlist(lapply(c("all", "blend"), function(m) d[,
      {
        b <- boot(data.table(block, x = get(paste0("is_", m)) - is_raw, n))
        .(method = m, raw = sum(is_raw) / sum(n), diff = b[1], lo = b[2], hi = b[3], blocks = b[4])
      },
      by = by
    ]))
    r[, v := sprintf("%+.3f [%+.3f,%+.3f]", diff, lo, hi)]
    fwrite(r, file.path(TB, paste0("followup_", s, "_", lab, ".csv")))
    r
  }
  W[, hb := fifelse(h <= 5, "1-5", fifelse(h <= 10, "6-10", "11-15"))]
  W[, hb := factor(hb, c("1-5", "6-10", "11-15"))]
  print(dcast(f(W[model != "M7"], c("sex", "hb"), "sex"), method + sex ~ hb, value.var = "v"))
  W[, set := if (s == "wpp") fifelse(sex == "M" & country %in% DEV14, "14 development male",
    fifelse(sex == "M", "6 added male", "21 female")) else fifelse(core, paste("17 shared",
    sex), paste("12 extra", sex))]
  print(f(W[model != "M7"], "set", "set")[, .(set, method, blocks, v)])
  print(dcast(f(W, c("model", "hb"), "model")[method == "all"], model ~ hb, value.var = "v"))
  p <- merge(E[model != "M7", .(early = sum(cov) / sum(n)), by = id],
    W[model != "M7", .(raw = sum(cov_raw) / sum(n), pool = sum(cov_all) / sum(n),
      ratio = sum(is_all) / sum(is_raw)),
    by = .(id, sex)], by = "id")
  fwrite(p, file.path(TB, paste0("followup_", s, "_early.csv")))
  cat("without M7: rank correlation of score ratio pool/raw with coverage up to 1993:",
    round(cor(p$early, p$ratio, method = "spearman"),
      2), " and with coverage in the test period:", round(cor(p$raw, p$ratio, method = "spearman"), 2), "\n")
  print(p[, .(pops = .N, pool_better = sum(ratio < 1), median_ratio = round(median(ratio), 2),
    worst = round(max(ratio), 2), raw = round(mean(raw), 3), pool = round(mean(pool), 3)),
  by = .(test_raw_coverage = cut(raw, c(0, .85, .95, 1)))][order(test_raw_coverage)])
  print(p[, .(pops = .N, pool_better = sum(ratio < 1), median_ratio = round(median(ratio), 2)),
    by = .(coverage_to_1993 = cut(early, c(0, .9, .95, 1)))][order(coverage_to_1993)])
}
