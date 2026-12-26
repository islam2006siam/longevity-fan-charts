CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
suppressMessages(library(matrixStats))
PP <- Sys.getenv("LFC_PATHS")
SV <- Sys.getenv("LFC_SAVED", PP)
TB <- file.path(ROOT, "results")
a <- commandArgs(TRUE)
ME <- c("own", "all", "blend")
RATES <- c(.02, .04)

annuity <- function(logm, i) {
  S <- exp(-colCumsums(exp(logm)))
  colSums(S * (1 + i)^-(1:nrow(S)))
}

one <- function(g) {
  x <- strsplit(sub("\\.rds$", "", basename(g)), "__")[[1]]
  p <- P[[x[2]]]
  t0 <- as.integer(x[3])
  Dg <- readRDS(g)
  set.seed(SEED + match(x[2], names(P)) * 1000L + t0)
  out <- list()
  for (mn in names(Dg)) for (sa in c(65L, 75L)) {
    ag <- as.character(sa + 0:14)
    yr <- as.character(t0 + 1:15)
    if (!all(yr %in% colnames(p$D))) next
    mo <- (p$D / p$E)[cbind(ag, yr)]
    if (any(!is.finite(mo)) || any(mo <= 0)) next
    E0 <- p$E[ag, as.character(t0)]
    V <- lapply(Dg[[mn]][[as.character(sa)]], function(m) m / 1e4)
    noise <- function(m) log(pmax(matrix(rpois(length(m), pmin(exp(m) * E0, 1e9)), nrow(m)), .5) / E0)
    V <- list(v2 = V$v2, v4 = V$v4, v3 = noise(V$v2), v4n = noise(V$v4))
    obs <- sapply(RATES, function(i) annuity(matrix(log(mo), ncol = 1), i))
    m0 <- sapply(RATES, function(i) median(annuity(V$v2, i)))
    for (b in names(V)) {
      L <- V[[b]]
      md <- rowMedians(L)
      q <- QF[.(if (b %in% c("v2", "v3")) "F3" else "F4", x[2], mn, t0, 1:15, band_of(as.integer(ag)))]
      for (me in c("raw", ME)) {
        fc <- if (me == "raw") rep(1, 15) else 1 + 2 * q[[me]]
        if (anyNA(fc)) next
        X <- md + (L - md) * fc
        for (r in seq_along(RATES)) {
          v <- annuity(X, RATES[r])
          z <- quantile(v, c(.005, .025, .5, .975, .995), names = FALSE)
          out[[length(out) + 1]] <- list(id = x[2], t = t0, model = mn, age = sa, rate = RATES[r], base = b,
            method = me, med0 = m0[r], obs = obs[r], mean = mean(v), q005 = z[1], l = z[2], med = z[3], u = z[4], q995 = z[5])
        }
      }
    }
  }
  rbindlist(out)
}

if (a[1] == "run") {
  library(parallel)
  s <- a[2]
  nw <- as.integer(a[3])
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  q3 <- readRDS(file.path(SV, sprintf("calib_main_%s.rds", s)))[fan == "F3" & level == 95 & t0cal == 1978 &
    method %in% ME, .(fan, id, model, t, h, band, method, q)]
  q4 <- readRDS(file.path(PP, sprintf("par_calib_main_%s.rds", s)))[fan == "F4" & method %in% ME,
    .(fan, id, model, t, h, band, method, q)]
  QF <- dcast(rbind(q3, q4), fan + id + model + t + h + band ~ method, value.var = "q")
  setkey(QF, fan, id, model, t, h, band)
  stopifnot(!anyDuplicated(QF, by = key(QF)))
  f <- list.files(file.path(PP, "paths_main"), pattern = paste0("^", s, "__.*rds$"), full.names = TRUE)
  stopifnot(length(f) == length(P) * length(ORIGINS_TEST))
  cl <- makeCluster(nw)
  clusterExport(cl, c("P", "QF", "ME", "RATES", "annuity", "CODE"))
  invisible(clusterEvalQ(cl, {
    source(file.path(CODE, "config.R"))
    suppressMessages(library(matrixStats))
    setDTthreads(1)
    tools::psnice(value = 10)
    NULL
  }))
  O <- rbindlist(parLapplyLB(cl, f, one, chunk.size = 5))
  stopCluster(cl)
  saveRDS(O, file.path(PP, sprintf("annuity_%s.rds", s)))
  cat("annuity", s, nrow(O), "\n")
  quit(status = 0)
}

B <- 2000
options(width = 220, datatable.print.nrows = 400, datatable.print.class = FALSE)
lev <- list()
dif <- list()
n0 <- list()

for (s in c("wpp", "hmd")) {
  O <- readRDS(file.path(PP, sprintf("annuity_%s.rds", s)))
  M <- rbindlist(lapply(readRDS(file.path(WORK, paste0(s, ".rds"))),
    function(x) data.table(id = x$id, sex = x$sex, block = x$block)))
  O <- M[O, on = "id"]
  k <- c("id", "sex", "block", "t", "model", "age", "rate")
  O[, g := .N, by = k]
  O[, full := g == 16]
  n0[[s]] <- O[method == "raw" & base == "v2" & rate == .02,
    .(src = s, forecasts = .N, used = sum(full), countries = uniqueN(block)), by = age]
  O <- O[full == TRUE][, g := NULL]
  O[, `:=`(L = 100 * l / med0, U = 100 * u / med0, Y = 100 * obs / med0, cov = obs >= l & obs <= u,
    below = obs < l, above = obs > u, above995 = obs > q995, below005 = obs < q005, margin = 100 * (q995 -
      mean) / med0, err = 100 * (obs - med) / med0)]
  O[, `:=`(w = U - L, is = (U - L) + 40 * pmax(L - Y, 0) + 40 * pmax(Y - U, 0),
    m = paste0(method, "_", base))]
  G <- list("five models" = quote(model != "M7"), "six models" = quote(TRUE), LC = quote(model == "LC"),
    APC = quote(model == "APC"), RH = quote(model == "RH"), PLAT = quote(model == "PLAT"), CBD = quote(model == "CBD"), M7 = quote(model == "M7"), "five models, men" = quote(model != "M7" &
      sex == "M"), "five models, women" = quote(model != "M7" & sex == "F"))
  for (g in names(G)) for (sa in c(65, 75)) for (r in RATES) {
    X <- O[eval(G[[g]]) & age == sa & rate == r]
    if (!nrow(X)) next
    lev[[length(lev) + 1]] <- X[,
      .(src = s, set = g, age = sa, rate = r, cov = mean(cov), below = mean(below), above = mean(above),
        above995 = mean(above995), below005 = mean(below005), width = mean(w), score = mean(is), margin = mean(margin), err = mean(err), n = .N), by = .(base, method)]
    W <- dcast(X, id + block + t + model ~ m, value.var = "is")
    bl <- unique(W$block)
    set.seed(SEED)
    IX <- matrix(sample.int(length(bl), length(bl) * B, TRUE), ncol = B)
    for (p in list(c("own_v2", "raw_v2"), c("all_v2", "raw_v2"), c("blend_v2", "raw_v2"),
      c("raw_v4", "raw_v2"), c("own_v4", "raw_v4"), c("all_v4", "raw_v4"), c("blend_v4",
        "raw_v4"), c("all_v2", "raw_v4"), c("blend_v2", "raw_v4"), c("all_v4", "raw_v2"), c("blend_v4", "raw_v2"), c("all_v3", "raw_v3"), c("blend_v3", "raw_v3"), c("all_v4n", "raw_v4n"), c("blend_v4n", "raw_v4n"))) {
      v <- W[, .(x = sum(get(p[1]) - get(p[2])), n = .N, y = sum(get(p[2]))), by = block][match(bl, block)]
      b <- colSums(matrix(v$x[IX], ncol = B)) / colSums(matrix(v$n[IX], ncol = B))
      dif[[length(dif) + 1]] <- data.table(src = s, set = g, age = sa, rate = r, method = p[1], ref = p[2],
        diff = sum(v$x) / sum(v$n), lo = quantile(b, .025), hi = quantile(b,
          .975), pct = 100 * sum(v$x) / sum(v$y), blocks = nrow(v))
    }
    if (g == "five models") for (mm in unique(X$m)) {
      v <- X[m == mm, .(x = sum(cov), a = sum(above), n = .N), by = block][match(bl, block)]
      nb <- colSums(matrix(v$n[IX], ncol = B))
      dif[[length(dif) + 1]] <- data.table(src = s, set = g, age = sa, rate = r, method = mm,
        ref = "COVERAGE", diff = sum(v$x) / sum(v$n), lo = quantile(colSums(matrix(v$x[IX], ncol = B)) / nb,
          .025), hi = quantile(colSums(matrix(v$x[IX], ncol = B)) / nb, .975), pct = NA, blocks = nrow(v))
    }
  }
}

lev <- rbindlist(lev)
dif <- rbindlist(dif)
fwrite(lev, file.path(TB, "annuity_levels.csv"))
fwrite(dif, file.path(TB, "annuity_differences.csv"))
print(rbindlist(n0))
r3 <- function(D) D[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)]
print(r3(lev[set == "five models" & age == 65 & rate == .02]))
print(r3(dif[set == "five models" & age == 65 & rate == .02]))
print(r3(lev[base %in% c("v2", "v4") & rate == .02 & !(set == "five models" & age == 65)]))
print(r3(dif[set %in% c("five models", "six models") & !(age == 65 & rate == .02 & set == "five models") &
  ref != "COVERAGE"]))
