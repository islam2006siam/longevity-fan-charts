CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
TB <- file.path(ROOT, "results")
AR <- file.path(WORK, "art")
SRC <- c("wpp", "hmd")
HS <- c(1, 5, 10, 15)
r <- function(x) fread(file.path(TB, paste0(x, ".csv")))
M <- rbindlist(lapply(SRC,
  function(s) rbindlist(lapply(readRDS(file.path(WORK, paste0(s, ".rds"))),
    function(x) data.table(src = s, id = x$id, country = x$country, sex = x$sex)))))
MET <- c("raw", "own", "region", "cluster", "nn5", "random", "all", "all_peers", "blend")
k <- c("src", "id", "model", "band", "t", "h")
G <- rbindlist(lapply(SRC,
  function(s) readRDS(file.path(AR, sprintf("calib_main_%s.rds", s)))[fan == "F3" & level == 95 &
    t0cal == 1978 & method %in% MET][, src := s]))
ok <- G[, .(g = all(is.finite(q)) & .N == length(MET)), by = k][g == TRUE][, g := NULL]
G <- G[ok, on = k][method %in% c("raw", "all", "blend")]
B <- G[h %in% HS, .(cov = sum(cov) / sum(n), width = sum(w) / sum(n)), by = .(src, model, method, h)]
fwrite(B, file.path(TB, "coverage_width_by_model.csv"))
R <- rbindlist(lapply(SRC,
  function(s) readRDS(file.path(AR, sprintf("raw_main_%s.rds", s)))[level == 95 & t %in% ORIGINS_TEST &
    h == 15 & fan %in% c("F1", "F3")][, src := s]))
R <- M[R, on = c("src", "id")]
X <- R[, .(cov = sum(cov) / sum(n)), by = .(src, fan, model, sex)]
fwrite(X, file.path(TB, "coverage_by_model_and_sex_h15.csv"))
O <- G[model != "M7" & h == 15, .(cov = sum(cov) / sum(n)), by = .(src, t, method)]
fwrite(O, file.path(TB, "coverage_h15_by_origin.csv"))
V <- unique(r("pricing_q")[h %in% HS, .(sex = sub(".*_", "", id), model, band, h, k = 1 + 2 * all)])
stopifnot(V[, .N, by = .(sex, model, band, h)][, all(N == 1)])
fwrite(V, file.path(TB, "pricing_factors.csv"))
C <- dcast(G[model != "M7" & method %in% c("raw", "all"), .(v = sum(cov) / sum(n)), by = .(src, id, method)],
  src + id ~ method, value.var = "v")
N <- C[, .(what = "populations whose coverage over all horizons the pool moves further from 95%, five models",
  value = sum(abs(all - .95) > abs(raw - .95)), of = .N),
by = src]
print(N)
fwrite(N, file.path(TB, "populations_further.csv"))
