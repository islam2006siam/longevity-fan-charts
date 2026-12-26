CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 190, datatable.print.class = FALSE, datatable.print.keys = FALSE)
TB <- file.path(ROOT, "results")
HS <- c(1, 5, 10, 15)
ME <- c("raw", "own", "all", "blend")
B <- 2000
w <- commandArgs(TRUE)[1]
set.seed(SEED)
rd <- function(tag, s) readRDS(file.path(WORK, sprintf("art/calib_%s_%s.rds", tag, s)))[fan == "F3" &
  level == 95 & t0cal == 1978 & method %in% ME & is.finite(q)]

bl <- function(s) {
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  rbindlist(lapply(P, function(x) data.table(id = x$id, block = x$block)))
}

full <- function(C) {
  k <- c("id", "model", "band", "t", "h")
  ok <- C[, .N, by = k][N == length(ME)]
  C[ok, on = k][, N := NULL][]
}

cmp <- function(C, BB) {
  W <- dcast(C, id + model + band + t + h + n ~ method, value.var = "is")
  W[BB, block := i.block, on = "id"]
  rbindlist(lapply(c("own", "all", "blend"), function(m) W[h %in% HS,
    {
      g <- .SD[, .(x = sum(get(m) - raw), n = sum(n)), by = block]
      kk <- nrow(g)
      b <- replicate(B, {
        i <- sample.int(kk, kk, TRUE)
        sum(g$x[i]) / sum(g$n[i])
      })
      .(method = m, diff = sum(g$x) / sum(g$n), lo = quantile(b, .025), hi = quantile(b, .975))
    },
    by = h
  ]))
}

sm <- function(C, by) C[h %in% HS,
  .(n = sum(n), cov = sum(cov) / sum(n), width = sum(w) / sum(n), is = sum(is) / sum(n)), by = c(by, "method",
    "h")]

if (w == "ages") {
  M <- full(rd("main", "wpp"))
  BB <- bl("wpp")
  o <- list()
  dd <- list()
  for (g in c("age30", "age95")) {
    C <- full(rd(g, "wpp"))
    ms <- unique(C$model)
    K <- intersect(unique(C[, paste(id, model, t, h)]), unique(M[, paste(id, model, t, h)]))
    C <- C[paste(id, model, t, h) %in% K]
    M0 <- M[paste(id, model, t, h) %in% K]
    lab <- c(age30 = "Ages 30--89", age95 = "Ages 50--95")[g]
    o[[g]] <- rbind(sm(C, NULL)[, set := lab],
      sm(M0, NULL)[, set := paste0("Ages 50--89, same models (", paste(ms, collapse = ", "), ")")])
    o[[g]][, grp := g]
    dd[[g]] <- rbind(cmp(C, BB)[, set := lab], cmp(M0, BB)[, set := "main"])[, grp := g]
    z <- sm(C, c("band"))
    fwrite(z[, grp := g], file.path(TB, paste0("ages_", g, "_band.csv")))
    print(dcast(z, band + method ~ h, value.var = c("cov", "is"))[,
      lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
    z <- sm(C, "model")
    print(dcast(z, model + method ~ h, value.var = "cov")[,
      lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
  }
  o <- rbindlist(o, use.names = TRUE)
  dd <- rbindlist(dd, use.names = TRUE)
  fwrite(o, file.path(TB, "ages.csv"))
  fwrite(dd, file.path(TB, "ages_diff.csv"))
  print(dcast(o, grp + set + method ~ h, value.var = c("cov", "is"))[,
    lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
  print(dd[, .(grp, set, h, method, v = sprintf("%+.3f [%+.3f,%+.3f]", diff, lo, hi))])
}

if (w == "vint") {
  V <- full(rd("vint", "hmd2022"))
  M <- full(rd("main", "hmd"))[model %in% unique(V$model)]
  k <- c("id", "model", "band", "t", "h")
  kv <- unique(V[, c(k, "n"), with = FALSE])
  km <- unique(M[, c(k, "n"), with = FALSE])
  both <- merge(kv, km, by = c(k, "n"))
  cat("cells 2022", nrow(kv), " 2026", nrow(km), " shared with equal number of ages", nrow(both), "\n")
  both[, n := NULL]
  V <- V[both, on = k]
  M <- M[both, on = k]
  BB <- bl("hmd")
  o <- rbind(sm(V, NULL)[, set := "2022"], sm(M, NULL)[, set := "2026"])
  dd <- rbind(cmp(V, BB)[, set := "2022"], cmp(M, BB)[, set := "2026"])
  fwrite(o, file.path(TB, "vintage_calib.csv"))
  fwrite(dd, file.path(TB, "vintage_calib_diff.csv"))
  print(dcast(o, set + method ~ h, value.var = c("cov", "is", "n"))[,
    lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
  print(dd[, .(set, h, method, v = sprintf("%+.3f [%+.3f,%+.3f]", diff, lo, hi))])
  print(range(V$t + V$h))
}
