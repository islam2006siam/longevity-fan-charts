CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 190, datatable.print.class = FALSE, datatable.print.keys = FALSE)
TB <- file.path(ROOT, "results")
HS <- c(1, 5, 10, 15)
B <- 2000
set.seed(SEED)
NM <- c(wpp = "UN data", hmd = "HMD")
k <- c("id", "model", "band", "t", "h")

bl <- function(s) {
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  rbindlist(lapply(P, function(x) data.table(id = x$id, block = x$block, country = x$country)))
}

boot <- function(d) {
  g <- d[, .(x = sum(x), n = sum(n)), by = block]
  m <- nrow(g)
  b <- replicate(B, {
    i <- sample.int(m, m, TRUE)
    sum(g$x[i]) / sum(g$n[i])
  })
  c(sum(g$x) / sum(g$n), quantile(b, c(.025, .975)))
}

lv <- list()
fn <- list()
s0 <- list()
pe <- list()
rn <- list()
ac <- list()
sm <- list()

for (s in c("wpp", "hmd")) {
  BB <- bl(s)
  C <- readRDS(file.path(WORK, sprintf("art/calib_main_%s.rds", s)))[model != "M7"]
  M <- C[fan == "F3" & level == 95 & t0cal == 1978 & method != "hier" & method != "region_peers"]
  ok <- M[, .(g = all(is.finite(q))), by = k][g == TRUE]
  M <- M[ok, on = k]
  W <- dcast(M, id + model + band + t + h + n ~ method, value.var = "is")
  W[BB, block := i.block, on = "id"]
  W[, hb := hband(h)]
  pe[[s]] <- rbindlist(lapply(c("region", "cluster", "nn5", "random", "all_peers"), function(m) W[,
    {
      b <- boot(data.table(block, x = get(m) - all, n))
      .(src = s, method = m, diff = b[1], lo = b[2], hi = b[3])
    },
    by = hb
  ]))
  R <- rbindlist(lapply(1:12,
    function(i) readRDS(file.path(WORK,
      sprintf("steps/main_%s/calib_F3_95_1978_%02d.rds", s, i)))[model != "M7" &
      (grepl("^rand", method) | method == "region")]))
  ok <- R[, .(g = all(is.finite(q))), by = k][g == TRUE]
  R <- R[ok, on = k][, .(is = sum(is) / sum(n)), by = .(method, hb = hband(h))]
  R[, reg := is[method == "region"], by = hb]
  rn[[s]] <- R[method != "region",
    .(src = s, region = reg[1], lo = min(is), med = median(is), hi = max(is), worse = sum(is > reg)), by = hb]
  rm(R)
  z <- C[fan == "F3" & t0cal == 1978 & method %in% c("raw", "own", "all", "hier") & h %in% HS]
  lv[[s]] <- z[, .(src = s, undef = mean(!is.finite(q)), cov = sum(cov[is.finite(q)]) / sum(n[is.finite(q)]),
    width = sum(w[is.finite(q)]) / sum(n[is.finite(q)])),
  by = .(level, method, h)]
  z <- C[level == 95 & t0cal == 1978 & method %in% c("raw", "own", "all") & h %in% HS & is.finite(q)]
  fn[[s]] <- z[, .(src = s, cov = sum(cov) / sum(n), is = sum(is) / sum(n)), by = .(fan, method, h)]
  z <- C[fan == "F3" & level == 95 & method %in% c("raw", "own", "all") & h %in% HS]
  ok <- z[, .(g = all(is.finite(q)) & uniqueN(t0cal) == 2), by = k][g == TRUE]
  s0[[s]] <- z[ok, on = k][, .(src = s, cov = sum(cov) / sum(n), is = sum(is) / sum(n), n = sum(n)),
    by = .(t0cal, method, h)]
  A <- readRDS(file.path(WORK, sprintf("art/aci_main_%s.rds", s)))[model != "M7" & h %in% HS]
  ac[[s]] <- A[, .(src = s, defined = mean(def), cov = sum(cov[def]) / sum(n[def]),
    is = sum(is[def]) / sum(n[def]), alpha = mean(alpha)),
  by = .(gamma, a1, h)]
  if (s == "wpp") sm[[1]] <- M[!id %in% c("HongKongSAR_M", "HongKongSAR_F", "Greece_M", "Greece_F",
    "Taiwan_F") &
    method %in% c("raw", "own", "all", "blend") & h %in% HS, .(cov = sum(cov) / sum(n),
    is = sum(is) / sum(n)), by = .(method, h)]
}

L <- lapply(list(peer = pe, random = rn, levels = lv, fans = fn, start = s0, aci = ac, smooth = sm),
  rbindlist)
for (i in names(L)) {
  fwrite(L[[i]], file.path(TB, paste0("supp_", i, ".csv")))
}
print(L$peer[, .(src, hb, method, v = sprintf("%+.3f [%+.3f,%+.3f]", diff, lo, hi))])
print(L$random)
print(dcast(L$smooth, method ~ h, value.var = c("cov", "is"))[,
  lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
