CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
setDTthreads(4)
TB <- file.path(ROOT, "results")
PP <- Sys.getenv("LFC_PATHS")
SV <- Sys.getenv("LFC_SAVED", PP)
B <- 2000
HS <- c(1, 5, 10, 15, 99)
MET <- c("raw", "own", "region", "cluster", "nn5", "random", "all", "all_peers", "blend")
kk <- c("id", "sex", "model", "band", "t", "h")
R <- list()

for (s in c("wpp", "hmd")) {
  M <- rbindlist(lapply(readRDS(file.path(WORK, paste0(s, ".rds"))),
    function(x) data.table(id = x$id, block = x$block)))
  C3 <- readRDS(file.path(SV, sprintf("calib_main_%s.rds", s)))[fan == "F3" & level == 95 & t0cal == 1978 &
    model != "M7" & method %in% MET]
  ok <- C3[, .(g = all(is.finite(q)) & .N == length(MET)), by = kk][g == TRUE][, g := NULL]
  C4 <- readRDS(file.path(PP, sprintf("par_calib_main_%s.rds", s)))[method == "raw" & model != "M7"]
  Z <- rbind(C3[method %in% c("raw", "blend"),
    .(id, sex, model, band, t, h, n, is, m = ifelse(method == "raw", "raw3", "blend"))],
  C4[, .(id, sex, model, band, t, h, n, is, m = "raw4")])
  rm(C3, C4)
  invisible(gc())
  Z <- Z[ok, on = kk, nomatch = NULL]
  W <- dcast(Z, id + sex + model + band + t + h + n ~ m, value.var = "is")
  stopifnot(nrow(W) == nrow(ok), !anyNA(W))
  W[M, block := i.block, on = "id"]
  for (md in c("LC", "APC", "RH", "PLAT", "CBD")) for (hh in HS) {
    V <- W[model == md & (hh == 99 | h == hh)]
    bl <- unique(V$block)
    set.seed(SEED)
    IX <- matrix(sample.int(length(bl), length(bl) * B, TRUE), ncol = B)
    for (o in c("raw3", "raw4")) {
      v <- V[, .(x = sum(blend - get(o)), n = sum(n)), by = block][match(bl, block)]
      b <- colSums(matrix(v$x[IX], ncol = B)) / colSums(matrix(v$n[IX], ncol = B))
      R[[length(R) + 1]] <- data.table(src = s, model = md, original = o, h = hh, diff = sum(v$x) / sum(v$n),
        lo = quantile(b, .025), hi = quantile(b, .975))
    }
  }
  rm(Z, W)
  invisible(gc())
}

R <- rbindlist(R)
fwrite(R, file.path(TB, "blend_by_model.csv"))
