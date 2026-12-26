CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_calib.R"))
source(file.path(CODE, "lib_fit.R"))
options(width = 200, datatable.print.class = FALSE)
P <- readRDS(file.path(WORK, "wpp.rds"))
lamb <- readRDS(file.path(WORK, "art/tuning_main_wpp.rds"))$lambda
HP <- 50L
NS <- 10000L
TB <- file.path(ROOT, "results")
ids <- names(P)[sapply(P, function(x) x$country %in% c("France", "United Kingdom", "Japan", "United States"))]
mods <- c("LC", "CBD")
A <- readRDS(file.path(WORK, "art/archive_main_wpp.rds"))[model %in% mods,
  .(id, sex, model, band, t, h, y = y / 1e4, l = F2_l95 / 1e4, u = F2_u95 / 1e4)][u > l]
A[, s := pmax(l - y, y - u) / (u - l)]

Qf <- function(m, i) {
  tt <- max(P[[i]]$years)
  x <- A[model == m & sex == P[[i]]$sex & t + h <= tt]
  qq <- function(s) {
    k <- kq(length(s), .95)
    if (is.na(k)) NA_real_ else sort(s)[k]
  }
  a <- x[, .(all = qq(s), n_all = .N), by = .(band, h)]
  b <- x[id == i, .(own = qq(s), n_own = .N), by = .(band, h)]
  z <- merge(a, b, by = c("band", "h"))
  z[, blend := lamb * own + (1 - lamb) * all]
  z
}

close90 <- function(L, ages) {
  x <- 80:89
  mu <- pmin(pmax(exp(L[match(x, ages), , drop = FALSE]), 1e-6), .9)
  lg <- log(mu / (1 - mu))
  sl <- colSums((x - mean(x)) * lg) / sum((x - mean(x))^2)
  ic <- colMeans(lg) - sl * mean(x)
  log(pmin(plogis(outer(rep(1, 21), ic) + outer(90:110, sl)), .9))
}

ann <- function(L, ages, sa, i) {
  K <- min(dim(L)[2], 110 - sa)
  S <- rep(1, dim(L)[3])
  a <- S
  e <- S * .5
  for (k in 1:K) {
    S <- S * exp(-exp(L[match(sa + k - 1, ages), k, ]))
    a <- a + S / (1 + i)^k
    e <- e + S
  }
  list(a = a, e = e)
}

out <- list()
qout <- list()

for (i in ids) for (m in mods) {
  p <- P[[i]]
  tt <- max(p$years)
  ag <- if (m == "CBD") 55:89 else 50:89
  set.seed(SEED + match(i, ids) * 10 + match(m, mods))
  f <- fit_model(m, p, tt, ag)
  R <- sim_paths(f, HP, NS)
  a <- as.character(ag)
  obs <- (p$D / p$E)[a, as.character(tt)]
  if (m == "CBD") R <- -log1p(-pmin(R, 1 - 1e-9))
  j0 <- R[, 1, 1]
  R <- R[, -1, , drop = FALSE] * (obs / j0)
  ages <- min(ag):110
  L <- array(NA_real_, c(length(ages), HP, NS))
  L[seq_along(ag), , ] <- log(R)
  for (h in 1:HP) L[match(90:110, ages), h, ] <- close90(L[, h, ], ages)
  rm(R)
  gc()
  q <- Qf(m, i)
  qout[[paste(i, m)]] <- cbind(id = i, model = m, q)
  res <- list(raw = L)
  for (v in c("all", "own", "blend")) {
    X <- L
    for (h in 1:HP) {
      hh <- min(h, 15L)
      qb <- setNames(q[h == hh][[v]], q[h == hh]$band)
      fc <- 1 + 2 * qb[band_of(pmin(ages, 89))]
      md <- rowMedians(L[, h, ])
      X[, h, ] <- md + (L[, h, ] - md) * as.vector(fc)
    }
    res[[v]] <- X
  }
  for (v in names(res)) for (r in c(.02, .04)) for (sa in c(65, 75)) {
    z <- ann(res[[v]], ages, sa, r)
    out[[length(out) + 1]] <- data.table(id = i, country = p$country, sex = p$sex, model = m, T = tt,
      method = v, rate = r, age = sa, mean = mean(z$a), median = median(z$a), q995 = quantile(z$a,
        .995), sd = sd(z$a), e = mean(z$e))
  }
  rm(L, res, X)
  gc()
  cat(format(Sys.time(), "%H:%M"), i, m, "done\n")
}

O <- rbindlist(out)
O[, stress := q995 - mean]

W <- merge(O[method != "raw"],
  O[method == "raw", .(id, model, rate, age, mean0 = mean, stress0 = stress, e0 = e,
    median0 = median)], by = c("id",
    "model", "rate", "age"))

W[, `:=`(dvalue_pct = 100 * (mean / mean0 - 1), dstress_pct = 100 * (stress / stress0 - 1),
  stress0_rel = 100 * stress0 / mean0, stress_rel = 100 * stress / mean)]
fwrite(W, file.path(TB, "pricing_alt.csv"))
fwrite(rbindlist(qout), file.path(TB, "pricing_q_alt.csv"))

for (v in c("all", "blend")) {
  print(W[method == v & age == 65 & rate == .02,
    .(country, sex, model, T, mean0 = round(mean0, 3), dvalue_pct = round(dvalue_pct, 2),
      stress_raw_pct_of_value = round(stress0_rel, 2), stress_cal = round(stress_rel,
        2), dstress_pct = round(dstress_pct))])
}

print(W[, .(value_min = round(min(dvalue_pct), 2), value_max = round(max(dvalue_pct), 2),
  stress_min = round(min(dstress_pct)), stress_median = round(median(dstress_pct)), stress_max = round(max(dstress_pct))),
by = method])
q <- rbindlist(qout)[band == "65-74" & h %in% c(1, 5, 10, 15)]
print(dcast(q, id + model ~ h, value.var = "all", fun.aggregate = function(x) round(x[1], 2)))
