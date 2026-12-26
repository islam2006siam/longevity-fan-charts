CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_fit.R"))
source(file.path(CODE, "lib_calib.R"))
library(parallel)
options(width = 230, datatable.print.class = FALSE)
stopifnot(Sys.getenv("LFC_COHORT", "arima110") == "arima110", !nzchar(Sys.getenv("LFC_WINDOW")))
a <- commandArgs(TRUE)
nw <- if (length(a)) as.integer(a[1]) else 4L
TB <- file.path(ROOT, "results")
CA <- file.path(WORK, "m7slope")
dir.create(CA, FALSE, TRUE)
T0S <- c(2000L, 2007L)
AG <- AGES_CBD
OTH <- setdiff(MODELS, "M7")
B <- 2000L
NM <- c(wpp = "UN", hmd = "HMD")
D <- list(wpp = readRDS(file.path(WORK, "wpp.rds")), hmd = readRDS(file.path(WORK, "hmd.rds")))
meta <- rbindlist(lapply(names(D),
  function(s) rbindlist(lapply(D[[s]],
    function(x) data.table(src = s, id = x$id, sex = x$sex, block = x$block)))))
JOB <- rbindlist(lapply(names(D), function(s) CJ(src = s, id = names(D[[s]]), t = T0S)))
JOB[, seed := SEED + 25e6 + match(src, names(D)) * 1e6 + match(id, sort(unique(JOB$id))) * 1e3 + (t - 1900)]
JOB[, file := file.path(CA, sprintf("%s__%s__%d.rds", src, id, t))]

fit_nc <- function(p, origin, ages) {
  yf <- fit_years(p, origin)
  if (length(yf) < MIN_FIT_YEARS) stop("too few fitting years")
  sd <- central2initial(structure(list(Dxt = p$D, Ext = p$E, ages = p$ages, years = p$years, type = "central",
    series = p$sex, label = p$id),
  class = "StMoMoData"))
  m <- StMoMo(link = "logit", staticAgeFun = FALSE, periodAgeFun = m7(link = "logit")$periodAgeFun)
  f <- suppressWarnings(StMoMo::fit(m, data = sd, ages.fit = ages, years.fit = yf,
    wxt = genWeightMat(ages, yf, clip = 3), verbose = FALSE))
  if (isTRUE(f$fail) || (!is.null(f$conv) && !isTRUE(f$conv))) stop("no convergence")
  if (any(!is.finite(f$kt))) stop("non-finite parameters")
  f
}

toint <- function(x) {
  x <- x[!is.na(y), .(h, age, y, l = F3_l95, u = F3_u95, med = F3_med)]
  v <- c("y", "l", "u", "med")
  x[, (v) := lapply(.SD, function(z) as.integer(round(z * 1e4))), .SDcols = v]
  x
}

one <- function(k) {
  r <- JOB[k]
  if (file.exists(r$file)) return(1L)
  p <- D[[r$src]][[r$id]]
  f <- tryCatch(fit_model("M7", p, r$t, AG), error = function(e) conditionMessage(e))
  if (is.character(f)) {
    saveRDS(list(row = NULL, fail = f), r$file)
    return(1L)
  }
  g <- f$gc
  fin <- which(is.finite(g))
  last <- max(fin)
  k1 <- f$kt[1, ]
  n <- length(k1)
  stopifnot(length(fin) >= 10, all(diff(fin) == 1), n >= 15, is.null(f$ax))
  row <- data.table(
    src = r$src, id = r$id, t = r$t, fit_years = n, first_fit_year = f$years[1], first_fitted_cohort = f$cohorts[fin[1]], last_fitted_cohort = f$cohorts[last], gc_last = g[last], gc_tenth_from_last = g[last -
      9],
    slope10 = (g[last] - g[last - 9]) / 9, k1_last15 = (k1[n] - k1[n - 14]) / 14, k1_all = (k1[n] -
      k1[1]) / (n - 1), gc_sd = sd(g[fin])
  )
  nc <- tryCatch(
    {
      m <- fit_nc(p, r$t, AG)
      set.seed(r$seed)
      toint(fans(m, p, H, NSIM, LEVELS))
    },
    error = function(e) conditionMessage(e)
  )
  tmp <- paste0(r$file, ".tmp")
  saveRDS(list(row = row, gc = data.table(src = r$src, id = r$id, t = r$t, cohort = f$cohorts[fin],
    gc = g[fin]),
  nc = nc),
  tmp)
  file.rename(tmp, r$file)
  1L
}

todo <- which(!file.exists(JOB$file))
cat(sprintf("%d fits, %d to do, %d workers, %s\n", nrow(JOB), length(todo), nw, format(Sys.time())))

if (length(todo)) {
  cl <- makeCluster(nw)
  clusterExport(cl, c("D", "JOB", "CODE", "AG", "fit_nc", "toint"))
  invisible(clusterEvalQ(cl, {
    source(file.path(CODE, "config.R"))
    source(file.path(CODE, "lib_fit.R"))
    NULL
  }))
  invisible(parLapplyLB(cl, todo, one, chunk.size = 1))
  stopCluster(cl)
}

L <- lapply(JOB$file, readRDS)
nofit <- sapply(L, function(x) is.null(x$row))
if (any(nofit)) {
  print(cbind(JOB[nofit, .(src, id, t)], why = sapply(L[nofit], `[[`, "fail")))
}
S <- rbindlist(lapply(L[!nofit], `[[`, "row"))
GC <- rbindlist(lapply(L[!nofit], `[[`, "gc"))
ncfail <- sapply(L[!nofit], function(x) is.character(x$nc))
NC <- rbindlist(lapply(which(!nofit)[!ncfail], function(i) cbind(JOB[i, .(src, id, t)], L[[i]]$nc)))
rm(L)

ARC <- rbindlist(lapply(names(D), function(s) {
  z <- readRDS(file.path(WORK, sprintf("art/archive_main_%s.rds", s)))
  z <- z[t %in% T0S & age %in% AG, .(id, t, model, h, age, y, l = F3_l95, u = F3_u95, med = F3_med)]
  z[, src := s]
  gc()
  z
}))

has <- unique(ARC[model == "M7", .(src, id, t)])
out <- JOB[!has, on = .(src, id, t), .(src, id, t)]
cat(sprintf("\npopulation-origins: %d, with a saved M7 forecast: %d\n", nrow(JOB), nrow(has)))
if (nrow(out)) {
  print(out)
}
S <- S[has, on = .(src, id, t), nomatch = NULL]
stopifnot(nrow(S) == nrow(has))
S[meta, `:=`(sex = i.sex, block = i.block), on = .(src, id)]
S[, abs_slope10 := abs(slope10)]
ARC <- ARC[S[, .(src, id, t, last = last_fitted_cohort)], on = .(src, id, t), nomatch = NULL]
ARC[, `:=`(cohort = t + h - age, fitc = (t + h - age) <= last)]
ms <- function(d) d[, .(n = .N, score = mean(iscore(l, u, y, .05)) / 1e4, cov = mean(y >= l & y <= u),
  width = mean(u - l) / 1e4, me = mean(y - med) / 1e4, mae = mean(abs(y - med)) / 1e4)]
CE <- c("all", "fitted", "projected")

pick <- function(d, cn) switch(cn,
  all = d,
  fitted = d[fitc == TRUE],
  projected = d[fitc == FALSE]
)

SC <- rbindlist(lapply(CE, function(cn) pick(ARC, cn)[, ms(.SD), by = .(src, id, t, model)][, cells := cn]))
stopifnot(SC[, uniqueN(n), by = .(src, id, t, cells)]$V1 == 1)
R <- SC[, .(m7_score = score[model == "M7"], median_others = median(score[model != "M7"]),
  n_others = sum(model != "M7"), n_cells = n[model == "M7"]),
by = .(src, id, t, cells)]
stopifnot(R$n_others >= 3)
R[, ratio := m7_score / median_others]
print(R[cells == "all", .N, by = .(src, t, n_others)][order(src, t, n_others)])
W <- dcast(R, src + id + t ~ cells, value.var = c("ratio", "n_cells"))
S <- merge(S, W, by = c("src", "id", "t"), all.x = TRUE)
setnames(S, "ratio_all", "ratio")
S[, breakdown := ratio > 2]

bcor <- function(d, xv, yv) {
  d <- d[is.finite(get(xv)) & is.finite(get(yv))]
  bl <- sort(unique(d$block))
  k <- length(bl)
  ix <- split(seq_len(nrow(d)), factor(d$block, bl))
  x <- d[[xv]]
  y <- d[[yv]]
  set.seed(SEED)
  b <- replicate(B, {
    i <- unlist(ix[sample.int(k, k, TRUE)], use.names = FALSE)
    suppressWarnings(cor(x[i], y[i], method = "spearman"))
  })
  data.table(x = xv, y = yv, est = cor(x, y, method = "spearman"), lo = quantile(b, .025, na.rm = TRUE),
    hi = quantile(b, .975, na.rm = TRUE), pops = nrow(d), countries = k, resamples_undefined = sum(is.na(b)))
}

V <- list(
  c("all", "abs_slope10", "ratio"), c("F", "abs_slope10", "ratio"), c("M", "abs_slope10", "ratio"), c("all",
    "slope10", "ratio"), c("all", "abs_slope10", "ratio_fitted"),
  c("all", "abs_slope10", "ratio_projected"), c("all", "k1_last15", "ratio"), c("all", "k1_all",
    "ratio"), c("F", "slope10", "ratio"), c("M", "slope10", "ratio")
)

C2 <- rbindlist(lapply(names(D),
  function(s) rbindlist(lapply(T0S, function(tt) rbindlist(lapply(V, function(v) {
    d <- S[src == s & t == tt]
    if (v[1] != "all") d <- d[sex == v[1]]
    cbind(src = s, t = tt, group = v[1], bcor(d, v[2], v[3]))
  }))))))

E <- ARC[model == "M7" & fitc == TRUE]
E[GC, gc := i.gc, on = .(src, id, t, cohort)]
stopifnot(!anyNA(E$gc))
E[, err := (y - med) / 1e4]
E3 <- E[, .(n_fitted_cells = .N, cor_err_gc = cor(err, gc),
  cor_err_gc_rank = cor(err, gc, method = "spearman")),
by = .(src, id, t)]
S <- merge(S, E3, by = c("src", "id", "t"), all.x = TRUE)
E[S, breakdown := i.breakdown, on = .(src, id, t)]

S3 <- merge(S[!is.na(cor_err_gc),
  .(pops = .N, median = median(cor_err_gc), q25 = quantile(cor_err_gc, .25), q75 = quantile(cor_err_gc, .75),
    min = min(cor_err_gc), max = max(cor_err_gc), share_negative = mean(cor_err_gc < 0), median_rank = median(cor_err_gc_rank)), by = .(src, t, breakdown)],
E[, .(cells = .N, pooled = cor(err, gc), pooled_rank = cor(err, gc, method = "spearman")),
  by = .(src, t, breakdown)],
by = c("src", "t", "breakdown")
)

cat(sprintf("\nmodel without the cohort term: %d fitted and projected, %d failed\n", sum(!ncfail),
  sum(ncfail)))
NC <- NC[S[, .(src, id, t, last = last_fitted_cohort)], on = .(src, id, t), nomatch = NULL]
NC[, `:=`(cohort = t + h - age, fitc = (t + h - age) <= last)]
M7 <- ARC[model == "M7"]
x <- merge(M7[, .(src, id, t, h, age, y)], NC[, .(src, id, t, h, age, y2 = y)],
  by = c("src", "id", "t", "h", "age"))
stopifnot(nrow(x) == nrow(NC),
  nrow(x) == nrow(M7[NC[, unique(.SD), .SDcols = c("src", "id", "t")], on = .(src, id, t),
    nomatch = NULL]), x$y == x$y2)
P4 <- rbindlist(lapply(CE,
  function(cn) rbind(pick(M7, cn)[, ms(.SD), by = .(src, id, t)][, model := "M7"],
    pick(NC, cn)[, ms(.SD), by = .(src, id, t)][, model := "no cohort term"])[, cells := cn]))
P4 <- P4[NC[, unique(.SD), .SDcols = c("src", "id", "t")], on = .(src, id, t), nomatch = NULL]
P4[R, median_others := i.median_others, on = .(src, id, t, cells)]
P4[, ratio := score / median_others]
P4[S, `:=`(breakdown = i.breakdown, sex = i.sex), on = .(src, id, t)]
P4[, mm := fifelse(model == "M7", "m7", "nc")]
w4 <- dcast(P4, src + id + t + cells + breakdown ~ mm, value.var = c("score", "cov", "me", "mae", "ratio"))

S4 <- w4[, .(
  pops = .N, mae_m7 = mean(mae_m7), mae_nc = mean(mae_nc), median_mae_m7 = median(mae_m7), median_mae_nc = median(mae_nc), nc_lower_mae = sum(mae_nc < mae_m7), me_m7 = mean(me_m7), me_nc = mean(me_nc), cov_m7 = mean(cov_m7), cov_nc = mean(cov_nc),
  median_score_m7 = median(score_m7), median_score_nc = median(score_nc), nc_lower_score = sum(score_nc < score_m7), median_ratio_m7 = median(ratio_m7), median_ratio_nc = median(ratio_nc), m7_over_twice = sum(ratio_m7 > 2), nc_over_twice = sum(ratio_nc > 2)
), by = .(src, t, cells, breakdown)]

a4 <- w4[cells == "all", .(src, id, t, nc_score = score_nc, nc_cov = cov_nc, nc_me = me_nc, nc_mae = mae_nc,
  nc_ratio = ratio_nc, m7_score = score_m7, m7_cov = cov_m7, m7_me = me_m7, m7_mae = mae_m7)]
S <- merge(S, a4, by = c("src", "id", "t"), all.x = TRUE)
for (z in list(S, C2, S3, S4, P4)) z[, src := unname(NM[src])]
P4[, mm := NULL]
setcolorder(S, c("src", "id", "sex", "block", "t"))
fwrite(S[order(src, t, id)], file.path(TB, "m7_slope_populations.csv"))
fwrite(C2, file.path(TB, "m7_slope_correlation.csv"))
fwrite(S3[order(src, t, breakdown)], file.path(TB, "m7_slope_error_cohort.csv"))
fwrite(S4[order(src, t, cells, breakdown)], file.path(TB, "m7_slope_no_cohort.csv"))
fwrite(P4[order(src, t, id, cells, model)], file.path(TB, "m7_slope_no_cohort_populations.csv"))
r3 <- function(z) z[, lapply(.SD, function(v) if (is.double(v)) round(v, 3) else v)]
print(r3(S[, .(pops = .N, breakdown = sum(breakdown), slope10 = median(slope10),
  abs_slope10 = median(abs_slope10), slope_positive = sum(slope10 > 0), k1_last15 = median(k1_last15), k1_all = median(k1_all), ratio = median(ratio)),
by = .(src, t, sex)][order(src, t, sex)]))
print(r3(S[, .(pops = .N, slope10 = median(slope10), abs_slope10 = median(abs_slope10),
  slope_positive = sum(slope10 > 0), min_abs = min(abs_slope10), max_abs = max(abs_slope10), k1_last15 = median(k1_last15), k1_all = median(k1_all), ratio = median(ratio)),
by = .(src, t, sex, breakdown)][order(src, t, sex, breakdown)]))
print(r3(C2[order(x, y, group, src, t)]))
print(r3(S3[order(src, t, breakdown)]))
print(r3(S4[order(cells, src, t, breakdown)]))
