CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
a <- commandArgs(TRUE)
tag <- a[1]
srcs <- strsplit(a[2], ",")[[1]]
mods <- strsplit(a[3], ",")[[1]]
lo <- as.integer(a[4])
hi <- as.integer(a[5])
nw <- as.integer(a[6])
org <- if (length(a) >= 7) eval(parse(text = a[7])) else ORIGINS
dir.create(OUT <- file.path(WORK, "parts", tag), recursive = TRUE, showWarnings = FALSE)
D <- setNames(lapply(srcs, function(s) readRDS(file.path(WORK, paste0(s, ".rds")))), srcs)
J <- rbindlist(lapply(srcs, function(s) CJ(src = s, id = names(D[[s]]), t = org)))
J[, file := file.path(OUT, sprintf("%s__%s__%d.rds", src, id, t))]
J[, k := .I]
J[, seed := SEED + (match(src, c("wpp", "hmd", "hmd2022", "hist")) * 1e6 + match(id, sort(unique(id))) * 1e3 +
  (t - 1900)) %% 2e9]
todo <- J[!file.exists(file)]
todo <- todo[order(t %% 7, k)]
cat(sprintf("%s: %d jobs, %d to do, %d workers, cohort process %s, fitting window %s, %s\n", tag, nrow(J),
  nrow(todo), nw, Sys.getenv("LFC_COHORT", "arima110"), if (nzchar(Sys.getenv("LFC_WINDOW"))) paste("last",
    Sys.getenv("LFC_WINDOW"), "years") else "all years", format(Sys.time())))

run1 <- function(i) {
  r <- todo[i]
  p <- D[[r$src]][[r$id]]
  set.seed(r$seed)
  res <- list()
  fail <- list()
  lc0 <- NULL
  if (sum(p$years <= r$t) < MIN_FIT_YEARS) {
    saveRDS(list(d = NULL,
      fail = data.table(src = r$src, id = r$id, t = r$t, model = "ALL", why = "too few fitting years")),
    r$file)
    return(1)
  }
  if (is.na(sum(log(p$D[as.character(lo:hi), ] / p$E[as.character(lo:hi), ]))) ||
    any(p$D[as.character(lo:hi), ] <= 0)) {
    saveRDS(list(d = NULL,
      fail = data.table(src = r$src, id = r$id, t = r$t, model = "ALL", why = "zero cells in age range")),
    r$file)
    return(1)
  }
  for (mn in union("LC", mods)) {
    ag <- if (mn %in% c("CBD", "M7")) max(lo, 55):hi else lo:hi
    if (mn == "LC" && !("LC" %in% mods) && !("RH" %in% mods)) next
    x <- tryCatch(
      {
        f <- fit_model(mn, p, r$t, ag, lc0)
        if (mn == "LC") lc0 <- f
        if (mn %in% mods) fans(f, p, H, NSIM, LEVELS) else NULL
      },
      error = function(e) conditionMessage(e)
    )
    if (is.character(x)) fail[[mn]] <- data.table(src = r$src, id = r$id, t = r$t, model = mn,
      why = x) else if (!is.null(x)) {
      v <- setdiff(names(x), c("h", "age", grep("_pit$", names(x), value = TRUE)))
      x[, (v) := lapply(.SD, function(z) as.integer(round(z * 1e4))), .SDcols = v]
      w <- grep("_pit$", names(x), value = TRUE)
      x[, (w) := lapply(.SD, function(z) as.integer(round(z * 1e4))), .SDcols = w]
      res[[mn]] <- cbind(model = mn, x)
    }
  }
  tmp <- paste0(r$file, ".tmp")
  saveRDS(list(d = rbindlist(res), fail = rbindlist(fail), cohort = Sys.getenv("LFC_COHORT", "arima110"),
    window = Sys.getenv("LFC_WINDOW", "")),
  tmp)
  file.rename(tmp, r$file)
  1
}

if (nrow(todo)) {
  library(parallel)
  cl <- makeCluster(nw)
  clusterExport(cl, c("D", "todo", "mods", "lo", "hi", "CODE"))
  invisible(clusterEvalQ(cl, {
    source(file.path(CODE, "config.R"))
    source(file.path(CODE, "lib_fit.R"))
    NULL
  }))
  ch <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / (nw * 12)))
  for (cc in ch) {
    parLapplyLB(cl, cc, run1, chunk.size = 1)
    cat(sprintf("%s  %d / %d\n", format(Sys.time(), "%H:%M"), max(cc), nrow(todo)))
  }
  stopCluster(cl)
}

cat("DONE", tag, sum(file.exists(J$file)), "of", nrow(J), "\n")
