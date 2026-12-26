CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 190, datatable.print.class = FALSE, datatable.print.keys = FALSE)
TB <- file.path(ROOT, "results")
HS <- c(1, 5, 10, 15)
LV <- c(80, 90, 95)
B <- 2000
set.seed(SEED)
ME <- c("raw", "own", "all", "hier")
k <- c("id", "model", "band", "t", "h")
NM <- c(wpp = "UN data", hmd = "HMD")

bl <- function(s) {
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  rbindlist(lapply(P, function(x) data.table(id = x$id, block = x$block)))
}

boot <- function(d) {
  g <- d[, .(x = sum(x), n = sum(n)), by = block]
  m <- nrow(g)
  b <- replicate(B, {
    i <- sample.int(m, m, TRUE)
    sum(g$x[i]) / sum(g$n[i])
  })
  c(sum(g$x) / sum(g$n), quantile(b, c(.025, .975)), m)
}

res <- list()
dif <- list()
cel <- list()

for (s in names(NM)) {
  BB <- bl(s)
  C <- readRDS(file.path(WORK, sprintf("art/calib_main_%s.rds", s)))[model != "M7" & fan == "F3" &
    t0cal == 1978 & method %in% ME & h %in% HS]
  for (l in LV) {
    z <- C[level == l]
    ok <- z[, .(g = all(is.finite(q)) & .N == length(ME)), by = k]
    cat(sprintf("%s %d%%: cells with all four methods defined %d of %d\n", s, l, sum(ok$g), nrow(ok)))
    cel[[paste(s, l)]] <- data.table(src = s, level = l, cells_all_defined = sum(ok$g), cells = nrow(ok))
    z <- z[ok[g == TRUE], on = k]
    res[[paste(s, l)]] <- z[,
      .(src = s, level = l, cells = .N, n = sum(n), cov = sum(cov) / sum(n), width = sum(w) / sum(n),
        is = sum(is) / sum(n)), by = .(method, h)]
    W <- dcast(z, id + model + band + t + h + n ~ method, value.var = "is")
    W[BB, block := i.block, on = "id"]
    stopifnot(!anyNA(W$block))
    for (ref in c("raw", "all")) dif[[paste(s, l, ref)]] <- W[order(h),
      {
        b <- boot(data.table(block, x = hier - get(ref), n))
        .(src = s, level = l, ref = ref, diff = b[1], lo = b[2], hi = b[3], blocks = b[4], n = sum(n))
      },
      by = h
    ]
  }
}

res <- rbindlist(res)
dif <- rbindlist(dif)
fwrite(res, file.path(TB, "popweighted.csv"))
fwrite(dif, file.path(TB, "popweighted_diff.csv"))
fwrite(rbindlist(cel), file.path(TB, "popweighted_cells.csv"))
print(dcast(res, src + level + method ~ h, value.var = c("cov", "width", "is"))[,
  lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
print(dif[, .(src, level, ref, h, v = sprintf("%+.3f [%+.3f,%+.3f]", diff, lo, hi), blocks)])
