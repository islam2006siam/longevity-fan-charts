CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_calib.R"))
PP <- Sys.getenv("LFC_PATHS")
SV <- Sys.getenv("LFC_SAVED", PP)
TB <- file.path(ROOT, "results")
a <- commandArgs(TRUE)
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
sv <- function(k, g, s) file.path(SV, sprintf("%s_%s_%s.rds", k, g, s))
pf <- function(k, g, s) file.path(PP, sprintf("par_%s_%s_%s.rds", k, g, s))
SRC <- list(c("main", "wpp"), c("main", "hmd"), c("early", "hist"))

if (a[1] == "archive") {
  tag <- a[2]
  s <- a[3]
  f <- list.files(file.path(PP, paste0("parts_par_", tag)), pattern = paste0("^", s, "__.*rds$"),
    full.names = TRUE)
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  stopifnot(length(f) == length(P) * length(ORIGINS))
  n <- strsplit(sub("\\.rds$", "", basename(f)), "__")
  L <- lapply(f, readRDS)
  inf <- rbindlist(lapply(L, `[[`, "info"))
  fail <- rbindlist(lapply(L, `[[`, "fail"), fill = TRUE)
  keep <- c("model", "h", "age", "y",
    paste0("F4_", c("l95", "l90", "l80", "u80", "u90", "u95", "med", "pit")))
  say(s, "fits", nrow(inf), "failed", nrow(fail), "; versions 1-3 identical to the saved run:", sum(inf$same),
    "; cohort process kept at its point estimates:", sum(inf$cohort_ok %in% FALSE), "of", sum(!is.na(inf$cohort_ok)))
  fwrite(inf, file.path(TB, sprintf("par_fits_%s.csv", s)))
  stopifnot(all(inf$same))
  D <- rbindlist(lapply(seq_along(f), function(i) {
    d <- L[[i]]$d
    if (is.null(d) || !nrow(d)) NULL else d[, ..keep][, `:=`(id = n[[i]][2], t = as.integer(n[[i]][3]))]
  }))
  rm(L)
  invisible(gc())
  A <- readRDS(sv("archive", tag, s))[, .(id, sex, model, band, t, h, age, y3 = y, F3_l95, F3_u95)]
  k <- c("id", "model", "t", "h", "age")
  n0 <- nrow(A)
  A <- merge(A, D, by = k)
  stopifnot(nrow(A) == n0, nrow(D) == n0, A$y == A$y3)
  A[, y3 := NULL]
  saveRDS(A, pf("archive", tag, s))
  say("archive", tag, s, nrow(A))
  quit(status = 0)
}

two_block <- function(X, origins) {
  X <- X[is.finite(y) & u > l]
  X[, w := u - l]
  X[, `:=`(lo = (l - y) / w, up = (y - u) / w)]
  setkey(X, band, h)
  R <- list()
  z <- 0L
  qq <- function(x) {
    n <- length(x)
    k <- kq(n, .975)
    if (is.na(k)) NA_real_ else sort(x, partial = k)[k]
  }
  for (b in unique(X$band)) for (hh in sort(unique(X$h))) {
    V <- X[.(b, hh)]
    for (tt in origins) {
      e <- V[t <= tt - hh]
      g <- V[t == tt]
      if (!nrow(e) || !nrow(g)) next
      ql <- qq(e$lo)
      qu <- qq(e$up)
      L <- g$l - ql * g$w
      U <- g$u + qu * g$w
      z <- z + 1L
      R[[z]] <- data.table(id = g$id, y = g$y, L, U)[,
        .(n = .N, cov = sum(y >= L & y <= U), below = sum(y < L), above = sum(y > U), w = sum(U - L),
          is = sum(iscore(L, U, y,
            .05))), by = id][, `:=`(band = b, t = tt, h = hh, method = "two", q = if (is.finite(ql + qu)) 0 else NA_real_)]
    }
  }
  rbindlist(R)[, `:=`(sex = X$sex[1], model = X$model[1])]
}

doit <- function(j) {
  A <- readRDS(file.path(TMP, sprintf("in_%s_%s.rds", j$sex, j$model)))
  x <- function(v) A[, .(id, sex, model, band, t, h, age, y = y / 1e4, l = get(paste0(v, "_l95")) / 1e4,
    u = get(paste0(v, "_u95")) / 1e4)]
  if (j$what == "tune") return(calib_block(x("F4")[t + h <= 1993], sets, .95, 1980:1992,
    lambda = seq(0, 1, .1), random = FALSE)[grepl("blend", method)])
  if (j$what == "two3") return(two_block(x("F3"), ORIGINS_TEST)[, fan := "F3"])
  if (j$what == "two4") return(two_block(x("F4"), ORIGINS_TEST)[, fan := "F4"])
  calib_block(x("F4"), sets, .95, ORIGINS_TEST, lambda = LAM, random = FALSE)[,
    fan := "F4"][grepl("^blend", method), method := "blend"][]
}

if (a[1] == "tune") {
  library(parallel)
  tag <- a[2]
  s <- a[3]
  nw <- as.integer(a[4])
  A <- readRDS(pf("archive", tag, s))
  sets <- readRDS(file.path(SV, sprintf("sets_%s.rds", s)))
  TMP <- file.path(PP, "partmp", s)
  dir.create(TMP, FALSE, TRUE)
  stopifnot(dir.exists(TMP))
  ic <- function(k, v) {
    l <- paste0(k, "_l", v)
    u <- paste0(k, "_u", v)
    A[, .(fan = k, level = v, n = .N, cov = sum(y >= get(l) & y <= get(u)), below = sum(y < get(l)),
      above = sum(y > get(u)), w = sum(get(u) -
        get(l)) / 1e4, is = sum(iscore(get(l), get(u), y, 1 - v / 100)) / 1e4),
    by = .(id, sex, model, band, t, h)]
  }
  saveRDS(rbindlist(lapply(LEVELS, function(v) ic("F4", v))), pf("raw", tag, s))
  J <- CJ(sex = c("M", "F"), model = unique(A$model))
  for (i in seq_len(nrow(J))) {
    cn <- gzfile(file.path(TMP, sprintf("in_%s_%s.rds", J$sex[i], J$model[i])), "wb", compression = 1)
    saveRDS(A[sex == J$sex[i] & model == J$model[i]], cn)
    close(cn)
  }
  rm(A)
  invisible(gc())
  say(s, "inputs ready")
  cl <- makeCluster(nw)
  LAM <- NULL
  clusterExport(cl, c("CODE", "sets", "TMP", "two_block", "LAM"))
  invisible(clusterEvalQ(cl, {
    source(file.path(CODE, "config.R"))
    source(file.path(CODE, "lib_calib.R"))
    setDTthreads(1)
    tools::psnice(value = 10)
    NULL
  }))
  go <- function(w) parLapplyLB(cl,
    lapply(seq_len(nrow(J)),
      function(i) list(sex = J$sex[i], model = J$model[i], what = w)), doit, chunk.size = 1)
  tn <- rbindlist(go("tune"))
  tn[, ok := all(is.finite(q)), by = .(id, model, band, t, h)]
  tt <- tn[ok == TRUE, .(is = sum(is) / sum(n), n = sum(n)), by = method]
  LAM <- as.numeric(sub("blend", "", tt[which.min(is)]$method))
  print(tt)
  say("weight on own history from version 4:", LAM, "; saved weight from version 3:",
    readRDS(sv("tuning", tag, s))$lambda)
  saveRDS(list(lambda = LAM, tune = tt), pf("tuning", tag, s))
  clusterExport(cl, "LAM")
  Z <- rbindlist(c(go("calib"), go("two3"), go("two4")), use.names = TRUE, fill = TRUE)
  stopCluster(cl)
  saveRDS(Z, pf("calib", tag, s))
  unlink(TMP, recursive = TRUE)
  say("calibrated", tag, s, nrow(Z))
  quit(status = 0)
}

B <- 2000
HS <- c(1, 5, 10, 15)
options(width = 220, datatable.print.nrows = 400, datatable.print.class = FALSE)
NM <- c(wpp = "UN", hmd = "HMD", hist = "Earlier period")
kk <- c("id", "sex", "model", "band", "t", "h")
MET <- c("raw", "own", "region", "cluster", "nn5", "random", "all", "all_peers", "blend")
only <- if (length(a) > 1) a[2] else names(NM)
lev <- list()
dif <- list()
rw <- list()
chk <- list()

for (S in SRC) {
  tag <- S[1]
  s <- S[2]
  if (!s %in% only) next
  M <- rbindlist(lapply(readRDS(file.path(WORK, paste0(s, ".rds"))),
    function(x) data.table(id = x$id, block = x$block)))
  C3 <- readRDS(sv("calib", tag, s))[fan == "F3" & level == 95 & t0cal == 1978]
  C4 <- readRDS(pf("calib", tag, s))
  SM <- if (tag == "main") MET else c("raw", "own", "all", "blend")
  ok <- C3[method %in% SM, .(g = all(is.finite(q)) & .N == length(SM)), by = kk][g == TRUE][, g := NULL]
  ms <- c("raw", "own", "region", "all", "blend", "hier", "two")
  nc <- c(kk, "n", "fan", "method", "cov", "below", "above", "w", "is", "q")
  Z <- rbind(C3[method %in% ms, ..nc], C4[method %in% ms, ..nc])
  Z <- Z[ok, on = kk, nomatch = NULL]
  Z[M, block := i.block, on = "id"]
  Z[, m := paste0(method, sub("F", "", fan))]
  bad <- Z[!is.finite(q), .N, by = m]
  if (nrow(bad)) {
    print(bad)
  }
  W <- dcast(Z, id + block + sex + model + band + t + h + n ~ m, value.var = "is")
  stopifnot(nrow(W) == nrow(ok))
  chk[[s]] <- data.table(src = s, cells = nrow(W), pairs = sum(W$n))
  R3 <- readRDS(sv("raw", tag, s))[level == 95 & t %in% ORIGINS_TEST]
  R4 <- readRDS(pf("raw", tag, s))[level == 95 & t %in% ORIGINS_TEST]
  RR <- rbind(R3, R4[, names(R3), with = FALSE])
  RR[M, block := i.block, on = "id"]
  for (g in c("five models", "six models")) {
    sel <- function(X) if (g == "five models") X[model != "M7"] else X
    ZZ <- sel(Z)
    WW <- sel(W)
    r0 <- sel(RR)
    for (hh in c(HS, 99)) {
      X <- if (hh == 99) ZZ else ZZ[h == hh]
      lev[[length(lev) + 1]] <- X[is.finite(is),
        .(src = s, models = g, hor = hh, cov = sum(cov) / sum(n), below = sum(below) / sum(n),
          above = sum(above) / sum(n), width = sum(w) / sum(n), score = sum(is) / sum(n), n = sum(n)), by = m]
      rw[[length(rw) + 1]] <- (if (hh == 99) r0 else r0[h == hh])[,
        .(src = s, models = g, hor = hh, cov = sum(cov) / sum(n), below = sum(below) / sum(n),
          above = sum(above) / sum(n), width = sum(w) / sum(n), score = sum(is) / sum(n), n = sum(n)), by = fan]
      V <- if (hh == 99) WW else WW[h == hh]
      bl <- unique(V$block)
      set.seed(SEED)
      IX <- matrix(sample.int(length(bl), length(bl) * B, TRUE), ncol = B)
      for (p in list(c("raw4", "raw3"), c("own4", "raw4"), c("all4", "raw4"), c("blend4", "raw4"),
        c("hier4", "raw4"), c("region4", "raw4"), c("all3", "raw4"), c("blend3", "raw4"), c("all4",
          "all3"), c("blend4", "blend3"), c("two3", "all3"), c("two4", "all4"), c("two4", "raw4"), c("two3", "raw3"), c("all3", "raw3"), c("blend3", "raw3"))) {
        v <- V[is.finite(get(p[1])) & is.finite(get(p[2])),
          .(x = sum(get(p[1]) - get(p[2])), n = sum(n), r = sum(get(p[2]))), by = block]
        if (!nrow(v)) next
        v <- v[match(bl, block)]
        stopifnot(!anyNA(v$n))
        b <- colSums(matrix(v$x[IX], ncol = B)) / colSums(matrix(v$n[IX], ncol = B))
        dif[[length(dif) + 1]] <- data.table(src = s, models = g, hor = hh, method = p[1], ref = p[2],
          diff = sum(v$x) / sum(v$n), lo = quantile(b, .025), hi = quantile(b,
            .975), pct = 100 * sum(v$x) / sum(v$r), blocks = nrow(v))
      }
    }
  }
  rm(C3, C4, Z, W, RR)
  invisible(gc())
}

lev <- rbindlist(lev)
dif <- rbindlist(dif)
rw <- rbindlist(rw)
fwrite(lev, file.path(TB, "par_levels.csv"))
fwrite(dif, file.path(TB, "par_differences.csv"))
fwrite(rw, file.path(TB, "par_raw_versions.csv"))
print(rbindlist(chk))
f <- function(x, d = 3) formatC(x, digits = d, format = "f")
print(dcast(rw[, .(src, models, fan, hor,
  v = paste0(f(cov), " (", f(below), "/", f(above), ") ", f(width, 2), " ", f(score, 2)))],
src + models + fan ~ hor, value.var = "v"))
print(dcast(lev[, .(src, models, m, hor, v = paste0(f(cov), "/", f(score)))], src + models + m ~ hor,
  value.var = "v"))
print(dcast(dif[, .(src, models, method, ref, hor,
  v = sprintf("%+.3f [%+.3f,%+.3f]%s", diff, lo, hi, ifelse(lo > 0 | hi < 0, "*", "")))],
src + models + method + ref ~ hor, value.var = "v"))
