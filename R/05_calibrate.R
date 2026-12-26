CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_calib.R"))
library(parallel)
a <- commandArgs(TRUE)
tag <- a[1]
src <- a[2]
nw <- as.integer(a[3])
AR <- file.path(WORK, "art")
SD <- file.path(WORK, "steps", paste(tag, src, sep = "_"))
dir.create(AR, FALSE)
dir.create(SD, FALSE, TRUE)
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
af <- function(k) file.path(AR, sprintf("%s_%s_%s.rds", k, tag, src))

put <- function(x, f) {
  saveRDS(x, paste0(f, ".tmp"))
  stopifnot(file.rename(paste0(f, ".tmp"), f))
}

P <- readRDS(file.path(WORK, paste0(src, ".rds")))
meta <- rbindlist(lapply(P,
  function(x) data.table(id = x$id, country = x$country, sex = x$sex, region = x$region, block = x$block,
    core = x$core)))
jf <- file.path(SD, "jobs.rds")
setf <- file.path(AR, sprintf("sets_%s.rds", src))

if (!file.exists(af("raw")) || !file.exists(af("archive"))) {
  f <- list.files(file.path(WORK, "parts", tag), pattern = paste0("^", src, "__.*rds$"), full.names = TRUE)
  stopifnot(length(f) == nrow(meta) * length(ORIGINS))
  n <- strsplit(sub("\\.rds$", "", basename(f)), "__")
  L <- lapply(f, readRDS)
  fail <- rbindlist(lapply(L, `[[`, "fail"), fill = TRUE)
  fwrite(fail, file.path(AR, sprintf("failures_%s_%s.csv", tag, src)))
  D <- rbindlist(lapply(seq_along(f), function(i) {
    d <- L[[i]]$d
    if (is.null(d) || !nrow(d)) NULL else {
      d[, `:=`(id = n[[i]][2], t = as.integer(n[[i]][3]))]
      d
    }
  }))
  rm(L)
  gc()
  D <- D[!is.na(y)]
  D[, band := band_of(age)]
  D[meta, sex := i.sex, on = "id"]
  put(D, af("archive"))
  say(src, "rows", nrow(D), "fits", uniqueN(D[, .(id, t, model)]), "failures", nrow(fail))
  raw <- rbindlist(lapply(c("F1", "F2", "F3"), function(k) rbindlist(lapply(LEVELS, function(v) {
    l <- paste0(k, "_l", v)
    u <- paste0(k, "_u", v)
    D[, .(fan = k, level = v, n = .N, cov = sum(y >= get(l) & y <= get(u)), below = sum(y < get(l)),
      above = sum(y > get(u)), w = sum(get(u) -
        get(l)) / 1e4, is = sum(iscore(get(l), get(u), y, 1 - v / 100)) / 1e4),
    by = .(id, sex, model, band, t, h)]
  }))))
  put(raw, af("raw"))
  rm(raw)
}

sets <- peer_sets(meta, P, 1980:2008, seed = SEED)
if (file.exists(setf)) stopifnot(isTRUE(all.equal(sets, readRDS(setf)))) else put(sets, setf)

if (!file.exists(jf)) {
  if (!exists("D", inherits = FALSE)) D <- readRDS(af("archive"))
  jobs <- CJ(sx = c("M", "F"), m = unique(D$model))
  for (i in seq_len(nrow(jobs))) put(D[sex == jobs$sx[i] & model == jobs$m[i]],
    file.path(SD, sprintf("in_%02d.rds", i)))
  put(jobs, jf)
}

jobs <- readRDS(jf)
if (exists("D", inherits = FALSE)) rm(D)
gc()
say("inputs split into", nrow(jobs), "pieces")

doit <- function(i, s) {
  o <- file.path(SD, sprintf("%s_%02d.rds", s$name, i))
  if (file.exists(o)) return(i)
  d <- readRDS(file.path(SD, sprintf("in_%02d.rds", i)))
  k <- s$fan
  v <- s$level
  x <- d[, .(id, sex, model, band, t, h, age, y = y / 1e4, l = get(paste0(k, "_l", v)) / 1e4,
    u = get(paste0(k, "_u", v)) / 1e4)]
  rm(d)
  r <- switch(s$do,
    tune = calib_block(x[t + h <= 1993], sets, .95, 1980:1992, lambda = s$lambda,
      random = FALSE)[grepl("blend", method)],
    acitune = aci_block(x[t + h <= 1993], .95, s$gam, t_out = 1980:1992),
    aci = aci_block(x, .95, s$gam, a1 = c(.01, .05, .2)),
    calib = calib_block(x, sets, v / 100, ORIGINS_TEST, lambda = s$lambda, random = s$rnd, t0cal = s$t0)[,
      `:=`(fan = k, level = v, t0cal = s$t0)]
  )
  saveRDS(r, paste0(o, ".tmp"))
  stopifnot(file.rename(paste0(o, ".tmp"), o))
  rm(x, r)
  gc()
  i
}

cl <- makeCluster(nw)
clusterExport(cl, c("CODE", "SD", "sets"))

invisible(clusterEvalQ(cl, {
  source(file.path(CODE, "config.R"))
  source(file.path(CODE, "lib_calib.R"))
  setDTthreads(1)
  NULL
}))

pieces <- function(name) lapply(seq_len(nrow(jobs)),
  function(i) readRDS(file.path(SD, sprintf("%s_%02d.rds", name, i))))

step <- function(name, do, fan = "F3", level = 95, ...) {
  s <- list(name = name, do = do, fan = fan, level = level, ...)
  invisible(clusterApplyLB(cl, seq_len(nrow(jobs)), doit, s = s))
  say("step", name, "done")
}

GR <- seq(0, 1, .1)
GAM <- c(.005, .01, .02, .05, .1)
step("tune", "tune", lambda = GR)
tune <- rbindlist(pieces("tune"))
tune[, ok := all(is.finite(q)), by = .(id, model, band, t, h)]
tt <- tune[ok == TRUE, .(is = sum(is) / sum(n), n = sum(n)), by = method]
lam <- as.numeric(sub("blend", "", tt[which.min(is)]$method))
rm(tune)
print(tt)
step("acitune", "acitune", gam = GAM)
gt <- rbindlist(pieces("acitune"))[def == TRUE, .(cov = sum(cov) / sum(n), is = sum(is) / sum(n), n = sum(n)),
  by = gamma]
gam <- gt[which.min(is)]$gamma
print(gt)
new <- list(lambda = lam, gamma = gam, tune = tt, aci = gt)

if (file.exists(af("tuning"))) {
  old <- readRDS(af("tuning"))
  e <- all.equal(old, new, check.attributes = FALSE)
  say("same tuning as the saved earlier run:", paste(e, collapse = "; "))
  stopifnot(isTRUE(e))
} else put(new, af("tuning"))

if (!file.exists(af("aci"))) {
  step("aci", "aci", gam = GAM)
  put(rbindlist(pieces("aci")), af("aci"))
}

RUNS <- list(list("F3", 95, TRUE, 1978), list("F3", 90, FALSE, 1978), list("F3", 80, FALSE, 1978),
  list("F1", 95, FALSE, 1978), list("F2", 95, FALSE, 1978), list("F3", 95, FALSE, 1990))
nmr <- function(r) sprintf("calib_%s_%d_%d", r[[1]], r[[2]], r[[4]])
for (r in RUNS) step(nmr(r), "calib", fan = r[[1]], level = r[[2]], lambda = lam, rnd = r[[3]], t0 = r[[4]])
stopCluster(cl)
KEY <- c("id", "sex", "model", "band", "t", "h", "fan", "level", "t0cal")

C <- rbindlist(lapply(RUNS, function(r) rbindlist(lapply(pieces(nmr(r)), function(x) {
  x[grepl("^blend", method), method := "blend"]
  if (!r[[3]]) return(x[method %in% c("raw", "own", "region", "all", "hier") & h %in% c(1, 5, 10, 15)])
  z <- x[grepl("^rand", method)]
  z <- z[, .(method = "random", bad = sum(is.na(q)), q = mean(q), ns = mean(ns), n = n[1], cov = mean(cov),
    below = mean(below), above = mean(above), w = mean(w), is = mean(is)),
  by = KEY]
  z[bad > 0, q := NA_real_]
  z[, bad := NULL]
  rbind(x[!grepl("^rand", method)], z, use.names = TRUE)
}))), use.names = TRUE)

put(C, af("calib"))
cat("DONE calibrate", tag, src, nrow(C), "\n")
