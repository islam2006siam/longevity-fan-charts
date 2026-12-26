CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
AR <- file.path(WORK, "art")
TB <- file.path(ROOT, "results")
set.seed(SEED)
B <- 2000
SRC <- c("wpp", "hmd")

M <- rbindlist(lapply(SRC,
  function(s) rbindlist(lapply(readRDS(file.path(WORK, paste0(s, ".rds"))),
    function(x) data.table(src = s, id = x$id, country = x$country, sex = x$sex, block = x$block,
      core = x$core)))))

MET <- c("raw", "own", "region", "cluster", "nn5", "random", "all", "all_peers", "blend")
k <- c("src", "id", "model", "band", "t", "h")
G <- rbindlist(lapply(SRC,
  function(s) readRDS(file.path(AR, sprintf("calib_main_%s.rds", s)))[fan == "F3" & level == 95 &
    t0cal == 1978 & method %in% MET & model != "M7"][, src := s]))
ok <- G[, .(g = all(is.finite(q)) & .N == length(MET)), by = k][g == TRUE]
G <- G[ok, on = k][method %in% c("raw", "own", "all", "blend")]
sh <- intersect(M[src == "wpp"]$block, M[src == "hmd" & core == TRUE]$block)
stopifnot(length(sh) == 17)
W <- dcast(G, src + id + model + band + t + h + n ~ method, value.var = "is")
W <- M[, .(src, id, block, core)][W, on = c("src", "id")]

diffs <- function(D, hh, set) rbindlist(lapply(hh, function(i) {
  d <- if (i == 99) D else D[h == i]
  rbindlist(lapply(c("own", "all", "blend"), function(m) {
    g <- d[, .(x = sum(get(m) - raw), n = sum(n)), by = block]
    n0 <- nrow(g)
    b <- replicate(B, {
      j <- sample.int(n0, n0, TRUE)
      sum(g$x[j]) / sum(g$n[j])
    })
    data.table(set = set, h = i, method = m, raw = sum(d$raw) / sum(d$n), diff = sum(g$x) / sum(g$n),
      lo = quantile(b, .025), hi = quantile(b, .975), blocks = n0, pops = uniqueN(d$id))
  }))
}))

HS <- c(1, 5, 10, 15, 99)
S <- rbind(diffs(W[src == "hmd" & block %in% sh], HS, "HMD, 17 shared countries"),
  diffs(W[src == "wpp" & block %in% sh], HS,
    "UN, 17 shared countries"), diffs(W[src == "hmd" & core == FALSE], HS, "HMD, 12 extra countries"))
fwrite(S, file.path(TB, "shared_countries.csv"))
print(S[, .(set, h, method, v = sprintf("%.3f [%.3f, %.3f]", diff, lo, hi), blocks, pops)])
Z <- rbind(diffs(W[src == "wpp"], 1:15, "UN, all 41"), diffs(W[src == "hmd"], 1:15, "HMD, all 58"))
fwrite(Z, file.path(TB, "score_differences_every_horizon.csv"))
print(dcast(Z[method != "own", .(set, method, h, clear = hi < 0)], set + method ~ h, value.var = "clear"))
R <- rbindlist(lapply(SRC,
  function(s) readRDS(file.path(AR, sprintf("raw_main_%s.rds", s)))[fan == "F3" & level == 95 &
    t %in% ORIGINS_TEST][, src := s]))
P <- R[model != "M7" & h == 15, .(coverage_15 = sum(cov) / sum(n)), by = .(src, id)]
F <- R[id == "France_M" & model == "LC" & src == "wpp", sum(cov) / sum(n)]
N <- P[, .(what = "populations below 95% at fifteen years, five models", value = sum(coverage_15 < .95),
  of = .N),
by = src]
N <- rbind(N, data.table(src = "wpp",
  what = "coverage of the Lee-Carter intervals, men in France, all horizons", value = F, of = NA))
fwrite(N, file.path(TB, "text_values.csv"))
fwrite(P, file.path(TB, "coverage_by_population_h15.csv"))
print(N)
