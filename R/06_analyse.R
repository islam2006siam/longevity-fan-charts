options(width = 220, datatable.print.class = FALSE, datatable.print.keys = FALSE)
CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
tag <- commandArgs(TRUE)[1]
AR <- file.path(WORK, "art")
TB <- file.path(ROOT, "results")
set.seed(SEED)
B <- 2000

M <- rbindlist(lapply(c("wpp", "hmd"), function(s) {
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  rbindlist(lapply(P, function(x) data.table(src = s, id = x$id, country = x$country, sex = x$sex,
    region = x$region, block = x$block, core = x$core)))
}))

M[, dev := src == "wpp" & sex == "M" & country %in% DEV14]
rd <- function(k) rbindlist(lapply(c("wpp", "hmd"),
  function(s) readRDS(file.path(AR, sprintf("%s_%s_%s.rds", k, tag, s)))[, src := s]))
C <- rd("calib")[, ns := NULL]
C <- M[C, on = c("src", "id", "sex")]
A <- rd("raw")
A <- M[A, on = c("src", "id", "sex")]
SETS <- list(`UN, 14 development male` = quote(src == "wpp" & dev),
  `UN, 27 added` = quote(src == "wpp" &
    !dev), `UN, all 41` = quote(src == "wpp"), `HMD, 12 extra countries` = quote(src == "hmd" & !core), `HMD, all 58` = quote(src == "hmd"))

boot <- function(d, v) {
  g <- d[, .(x = sum(get(v)), n = sum(n)), by = block]
  k <- nrow(g)
  b <- replicate(B, {
    i <- sample.int(k, k, TRUE)
    sum(g$x[i]) / sum(g$n[i])
  })
  c(sd(b), quantile(b, c(.025, .975)))
}

HS <- c(1, 5, 10, 15)

r1 <- A[t %in% ORIGINS_TEST & level == 95 & h %in% HS,
  {
    b <- boot(.SD, "cov")
    .(coverage = sum(cov) / sum(n), se = b[1], below = sum(below) / sum(n), above = sum(above) / sum(n),
      width = sum(w) / sum(n), n = sum(n))
  },
  by = .(src, fan, model, h),
  .SDcols = c("block", "n", "cov", "below", "above", "w")
]

fwrite(r1, file.path(TB, "raw_by_model.csv"))
print(dcast(r1, src + model ~ fan + h, value.var = "coverage", fun.aggregate = function(x) round(x[1], 3)))
print(dcast(A[src == "wpp" & model == "LC" & level == 95 & t %in% ORIGINS_TEST,
  .(v = round(sum(cov) / sum(n), 3)), by = .(country, sex, fan)],
country ~ fan + sex, value.var = "v"))
MET <- c("raw", "own", "region", "cluster", "nn5", "random", "all", "all_peers", "blend")

common <- function(D) {
  k <- c("src", "id", "model", "band", "t", "h")
  ok <- D[method %in% MET, .(g = all(is.finite(q)) & .N == length(MET)), by = k][g == TRUE]
  D[method %in% MET][ok, on = k]
}

G <- C[fan == "F3" & level == 95 & t0cal == 1978]
K <- common(G)
cat("\ncells kept:", uniqueN(K[, .(src, id, model, band, t, h)]), "of",
  uniqueN(G[, .(src, id, model, band, t, h)]), "\n")
sm <- function(D) D[, .(cov = sum(cov) / sum(n), below = sum(below) / sum(n), above = sum(above) / sum(n),
  width = sum(w) / sum(n), iscore = sum(is) / sum(n), n = sum(n)),
by = .(h, method)]

diffs <- function(D, ref) {
  w <- dcast(D[, .(is = sum(is), n = sum(n)), by = .(id, block, model, band, t, h, method)], id + block +
    model + band + t + h + n ~ method, value.var = "is")
  rbindlist(lapply(setdiff(MET, ref), function(m) w[,
    {
      d <- data.table(block, x = get(m) - get(ref), n)
      b <- boot(d, "x")
      .(method = m, ref = ref, diff = sum(d$x) / sum(d$n), lo = b[2], hi = b[3])
    },
    by = h
  ]))
}

T2 <- list()
T3 <- list()

for (s in names(SETS)) {
  D <- K[eval(SETS[[s]])]
  D1 <- D[h %in% HS]
  T2[[s]] <- cbind(set = s, rbind(sm(D1), cbind(sm(copy(D)[, h := 99]))[, names(sm(D1)), with = FALSE]))
  T3[[s]] <- cbind(set = s, rbind(diffs(D1, "raw"), diffs(D1, "all"), diffs(copy(D)[, h := 99], "raw")), NULL)
}

T2 <- rbindlist(T2)
T3 <- rbindlist(T3)
fwrite(T2, file.path(TB, "methods_by_horizon.csv"))
fwrite(T3, file.path(TB, "score_differences.csv"))

for (s in names(SETS)) {
  print(dcast(T2[set == s, .(h, method, v = sprintf("%.3f/%.2f/%.3f", cov, width, iscore))],
    factor(method, MET) ~ h, value.var = "v"))
  print(dcast(T3[set == s & ref == "raw",
    .(h, method, v = sprintf("%+.3f [%+.3f,%+.3f]%s", diff, lo, hi,
      fifelse(hi < 0, "*", fifelse(lo > 0, "!", ""))))],
  factor(method, MET) ~ h, value.var = "v"))
}

print(T3[ref == "all" & method %in% c("own", "region", "cluster", "nn5", "blend", "all_peers") &
  h %in% c(5, 15), .(set, h, method, v = sprintf("%+.3f [%+.3f,%+.3f]", diff, lo, hi))][order(set, h)])
cc <- dcast(K[method %in% c("raw", "own", "all", "blend", "cluster"),
  .(cov = sum(cov) / sum(n), is = sum(is) / sum(n)), by = .(src, country, sex, core, method)],
src + country + sex + core ~ method, value.var = c("cov", "is"))
fwrite(cc, file.path(TB, "by_country.csv"))

print(cc[, .(pops = .N, all_better = sum(is_all < is_raw), own_better = sum(is_own < is_raw),
  blend_better = sum(is_blend < is_raw), median_ratio_all = round(median(is_all / is_raw),
    2), worst_all = round(max(is_all / is_raw), 2), raw_rng = paste(round(range(cov_raw),
    2), collapse = "-"), all_rng = paste(round(range(cov_all), 2), collapse = "-"), own_rng = paste(round(range(cov_own), 2), collapse = "-"), raw_absdev = round(mean(abs(cov_raw -
    .95)), 3), all_absdev = round(mean(abs(cov_all - .95)), 3), own_absdev = round(mean(abs(cov_own - .95)), 3), blend_absdev = round(mean(abs(cov_blend - .95)), 3)),
by = .(src, sex)])

print(cc[, .(src, country, sex, raw = round(cov_raw, 2), own = round(cov_own, 2), all = round(cov_all, 2),
  ratio = round(is_all / is_raw, 2))][order(src, sex, ratio)],
nrows = 120)
bm <- K[method %in% c("raw", "own", "all"), .(cov = sum(cov) / sum(n), is = sum(is) / sum(n)),
  by = .(src, model, h = hband(h), method)]
fwrite(bm, file.path(TB, "by_model.csv"))
print(dcast(dcast(bm, src + model + h ~ method, value.var = "is")[,
  .(src, model, h, r = round(all / raw, 2))],
src + model ~ h, value.var = "r"))
lv <- C[method %in% c("raw", "own", "all", "hier") & h %in% HS & t0cal == 1978,
  .(undefined = mean(!is.finite(q)), cov = sum(cov[is.finite(q)]) / sum(n[is.finite(q)]),
    width = sum(w[is.finite(q)]) / sum(n[is.finite(q)]), is = sum(is[is.finite(q)]) / sum(n[is.finite(q)])), by = .(src, sex, fan, level, method, h)]
fwrite(lv, file.path(TB, "levels_fans.csv"))

print(dcast(lv[fan == "F3",
  .(src, sex, level, method, h, v = sprintf("%.3f/%.2f/%.2f", cov, width, undefined))],
src + sex + level + method ~ h, value.var = "v"),
nrows = 80)

print(dcast(lv[level == 95 & method != "hier",
  .(src, sex, fan, method, h, v = sprintf("%.3f/%.3f", cov, is))],
src + sex + fan + method ~ h, value.var = "v"),
nrows = 60)

z <- C[fan == "F3" & level == 95 & method %in% c("raw", "own", "region", "all")]
k <- c("src", "id", "model", "band", "t", "h")
ok <- z[t0cal == 1990, .(g = all(is.finite(q)) & .N == 4), by = k][g == TRUE]
z <- z[ok, on = k]
print(dcast(z[h %in% HS, .(v = sprintf("%.3f/%.3f", sum(cov) / sum(n), sum(is) / sum(n))),
  by = .(src, t0cal, method, h)],
src + method + t0cal ~ h, value.var = "v"))
Q <- rd("aci")
Q <- M[Q, on = c("src", "id", "sex")]
aq <- Q[h %in% HS, .(defined = mean(def), cov = sum(cov[def]) / sum(n[def]), is = sum(is[def]) / sum(n[def]),
  alpha = mean(alpha)),
by = .(src, a1, gamma, h)]
fwrite(aq, file.path(TB, "aci_sensitivity.csv"))
print(dcast(aq[a1 == .05, .(src, gamma, h, v = sprintf("%.2f|%.3f/%.3f", defined, cov, is))], src + gamma ~ h,
  value.var = "v"))
print(dcast(aq[src == "wpp" & gamma %in% c(.02, .1), .(gamma, a1, h, v = sprintf("%.3f/a%.3f", cov, alpha))],
  gamma + a1 ~ h, value.var = "v"))

for (s in c("wpp", "hmd")) {
  u <- readRDS(file.path(AR, sprintf("tuning_%s_%s.rds", tag, s)))
  cat(s, "lambda", u$lambda, "gamma", u$gamma, "\n")
}

print(dcast(sm(K[src == "wpp" & !country %in% c("Hong Kong SAR", "Greece", "Taiwan") & h %in% HS &
  method %in% c("raw", "own", "region", "all")])[,
  .(h, method, v = sprintf("%.3f/%.3f", cov, iscore))],
method ~ h, value.var = "v"))

X <- K[model != "M7"]
T4 <- list()
T5 <- list()

for (s in names(SETS)) for (v in c("six models", "without M7")) {
  D <- (if (v == "six models") K else X)[eval(SETS[[s]])]
  D1 <- D[h %in% HS]
  D9 <- copy(D)[, h := 99]
  T4[[paste(s, v)]] <- cbind(set = s, models = v, rbind(sm(D1), sm(D9)))
  T5[[paste(s, v)]] <- cbind(set = s, models = v, rbind(diffs(D1, "raw"), diffs(D9, "raw"), diffs(D9, "own")))
}

T4 <- rbindlist(T4)
T5 <- rbindlist(T5)
fwrite(T4, file.path(TB, "methods_with_without_M7.csv"))
fwrite(T5, file.path(TB, "score_differences_with_without_M7.csv"))

print(dcast(T4[models == "without M7" & method %in% c("raw", "own", "region", "all", "blend"),
  .(set, h, method, v = sprintf("%.3f/%.3f", cov, iscore))],
set + factor(method, MET) ~ h, value.var = "v"),
nrows = 60)

print(dcast(T5[models == "without M7" & ref == "raw" & method %in% c("own", "region", "all", "blend"),
  .(set, h, method, v = sprintf("%+.3f [%+.3f,%+.3f]%s", diff, lo, hi,
    fifelse(hi < 0, "*", fifelse(lo > 0, "!", ""))))],
set + factor(method, MET) ~ h, value.var = "v"),
nrows = 60)

cc2 <- rbindlist(lapply(names(SETS), function(s) rbindlist(lapply(c("six models", "without M7"), function(v) {
  D <- (if (v == "six models") K else X)[eval(SETS[[s]])]
  w <- dcast(D[method %in% c("raw", "own", "all", "blend"), .(is = sum(is) / sum(n), cov = sum(cov) / sum(n)),
    by = .(id, sex, method)],
  id + sex ~ method, value.var = c("is", "cov"))
  w[, .(set = s, models = v, pops = .N, all_better = sum(is_all < is_raw), own_better = sum(is_own < is_raw),
    blend_better = sum(is_blend < is_raw), med_ratio_all = round(median(is_all / is_raw),
      2), worst_all = round(max(is_all / is_raw), 2), med_ratio_blend = round(median(is_blend / is_raw), 2), worst_blend = round(max(is_blend / is_raw), 2), cov_raw = round(mean(cov_raw), 3), cov_all = round(mean(cov_all), 3), cov_blend = round(mean(cov_blend), 3), dev_raw = round(mean(abs(cov_raw -
      .95)), 3), dev_all = round(mean(abs(cov_all - .95)), 3), dev_blend = round(mean(abs(cov_blend - .95)), 3))]
}))))

fwrite(cc2, file.path(TB, "countries_improved.csv"))
print(cc2)
m7 <- K[model == "M7" & method == "raw", .(is = sum(is) / sum(n)), by = .(src, sex, id)]
print(m7[, .(pops = .N, above2 = sum(is > 2)), by = .(src, sex)])
