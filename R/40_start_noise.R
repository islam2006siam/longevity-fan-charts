CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
setDTthreads(4)
TB <- file.path(ROOT, "results")
PP <- Sys.getenv("LFC_PATHS")
SV <- Sys.getenv("LFC_SAVED", PP)
B <- 2000
HS <- c(1, 5, 10, 15)
z <- qnorm(.975)
f <- 1e4
k5 <- c("id", "model", "t", "h", "age")
kc <- c("id", "sex", "model", "band", "t", "h")
LV <- list()
DF <- list()

for (s in c("wpp", "hmd")) {
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  M <- rbindlist(lapply(P, function(p) data.table(id = p$id, block = p$block)))
  N <- rbindlist(lapply(P, function(p) {
    i <- as.character(ORIGINS_TEST)
    D <- p$D[, i, drop = FALSE]
    data.table(id = p$id, age = rep(as.integer(rownames(D)), ncol(D)), t = rep(as.integer(i), each = nrow(D)),
      D0 = pmax(as.vector(D), .5))
  }))
  rm(P)
  A <- readRDS(file.path(PP, sprintf("par_archive_main_%s.rds", s)))[t %in% ORIGINS_TEST & model != "M7",
    .(id, sex, model, band, t, h, age, y, F3_l95, F3_u95, F4_l95, F4_med, F4_u95)]
  invisible(gc())
  A <- merge(A, readRDS(file.path(SV, sprintf("archive_main_%s.rds", s)))[t %in% ORIGINS_TEST & model != "M7",
    .(id, model, t, h, age, F3_med)],
  by = k5)
  invisible(gc())
  A <- merge(A, N, by = c("id", "age", "t"))
  invisible(gc())
  y <- A$y / f
  C <- list()
  for (v in c("F3", "F4")) for (st in 0:1) {
    l <- A[[paste0(v, "_l95")]] / f
    u <- A[[paste0(v, "_u95")]] / f
    m <- A[[paste0(v, "_med")]] / f
    if (st) {
      l <- m - sqrt((m - l)^2 + z^2 / A$D0)
      u <- m + sqrt((u - m)^2 + z^2 / A$D0)
    }
    C[[length(C) + 1]] <- data.table(A[, .(id, sex, model, band, t, h)], is = (u - l) + 40 * pmax(l - y, 0) +
      40 * pmax(y - u, 0), cv = y >= l & y <= u)[, .(is = sum(is), cov = sum(cv),
      n = .N), by = kc][, m := paste0("raw", sub("F", "", v), if (st) "s" else "")]
  }
  rm(A, y, l, u, m)
  invisible(gc())
  C <- rbindlist(C)
  LV[[s]] <- C[h %in% HS, .(src = s, cov = sum(cov) / sum(n), n = sum(n)), by = .(version = m, h)]
  K <- readRDS(file.path(SV, sprintf("calib_main_%s.rds", s)))[fan == "F3" & level == 95 & t0cal == 1978 &
    model != "M7" & method %in% c("own", "all", "blend") & is.finite(q), .(id, sex, model, band, t, h, is,
    cov, n, m = method)]
  Z <- rbind(C, K, use.names = TRUE)
  rm(C, K)
  Z[, g := .N, by = kc]
  W <- dcast(Z[g == 7], id + sex + model + band + t + h + n ~ m, value.var = "is")
  rm(Z)
  invisible(gc())
  W[M, block := i.block, on = "id"]
  stopifnot(!anyNA(W))
  for (hh in c(HS, 99)) {
    V <- W[hh == 99 | h == hh]
    bl <- unique(V$block)
    set.seed(SEED)
    IX <- matrix(sample.int(length(bl), length(bl) * B, TRUE), ncol = B)
    for (p in list(c("all", "raw3s"), c("blend", "raw3s"), c("all", "raw4s"), c("blend", "raw4s"))) {
      v <- V[, .(x = sum(get(p[1]) - get(p[2])), n = sum(n)), by = block][match(bl, block)]
      b <- colSums(matrix(v$x[IX], ncol = B)) / colSums(matrix(v$n[IX], ncol = B))
      DF[[length(DF) + 1]] <- data.table(src = s, h = hh, a = p[1], b = p[2], diff = sum(v$x) / sum(v$n),
        lo = quantile(b, .025), hi = quantile(b, .975))
    }
  }
  rm(W)
  invisible(gc())
}

fwrite(rbindlist(LV), file.path(TB, "start_noise_levels.csv"))
fwrite(rbindlist(DF), file.path(TB, "start_noise_differences.csv"))
