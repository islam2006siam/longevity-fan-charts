CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_fit.R"))
source(file.path(CODE, "lib_par.R"))
suppressMessages(library(digest))
stopifnot(!nzchar(Sys.getenv("LFC_COHORT")), !nzchar(Sys.getenv("LFC_WINDOW")))
a <- commandArgs(TRUE)
tag <- a[2]
hd <- file.path(WORK, "hash")
dir.create(hd, FALSE, TRUE)
F13 <- c("y", as.vector(outer(c("l95", "l90", "l80", "u80", "u90", "u95", "med", "pit"), c("F1", "F2", "F3"),
  function(x, y) paste0(y, "_", x))))
HS <- function(x) digest(writeBin(unlist(lapply(x, as.integer), use.names = FALSE), raw()), "md5",
  serialize = FALSE)

if (a[1] == "hash") {
  A <- readRDS(a[4])
  stopifnot(F13 %in% names(A))
  setkey(A, id, t, model, h, age)
  Z <- A[, .(rows = .N, hash = HS(.SD)), by = .(id, t, model), .SDcols = c("h", "age", F13)]
  saveRDS(Z, file.path(hd, sprintf("%s_%s.rds", tag, a[3])))
  cat("hash", tag, a[3], nrow(Z), "fits\n")
  quit(status = 0)
}

srcs <- strsplit(a[3], ",")[[1]]
nw <- as.integer(a[4])
org <- if (length(a) >= 5) eval(parse(text = a[5])) else ORIGINS
only <- if (length(a) >= 6) a[6] else srcs
mods <- MODELS
lo <- 50L
hi <- 89L
PP <- Sys.getenv("LFC_PATHS")
stopifnot(nzchar(PP))
OUT <- file.path(PP, paste0("parts_par_", tag))
DG <- file.path(PP, paste0("paths_", tag))
dir.create(OUT, FALSE, TRUE)
dir.create(DG, FALSE, TRUE)
D <- setNames(lapply(srcs, function(s) readRDS(file.path(WORK, paste0(s, ".rds")))), srcs)
HA <- rbindlist(lapply(srcs, function(s) readRDS(file.path(hd, sprintf("%s_%s.rds", tag, s)))[, src := s]))
setkey(HA, src, id, t, model)
J <- rbindlist(lapply(srcs, function(s) CJ(src = s, id = names(D[[s]]), t = org)))
J[, `:=`(file = file.path(OUT, sprintf("%s__%s__%d.rds", src, id, t)),
  dfile = file.path(DG, sprintf("%s__%s__%d.rds", src, id, t)), k = .I)]
J[, seed := SEED + (match(src, c("wpp", "hmd", "hmd2022", "hist")) * 1e6 + match(id, sort(unique(id))) * 1e3 +
  (t - 1900)) %% 2e9]
J <- J[src %in% only]
todo <- J[!file.exists(file)]
todo <- todo[order(t %% 7, k)]
cat(sprintf("%s: %d jobs, %d to do, %d workers, %s\n", tag, nrow(J), nrow(todo), nw, format(Sys.time())))

run1 <- function(i) {
  r <- todo[i]
  p <- D[[r$src]][[r$id]]
  set.seed(r$seed)
  res <- list()
  fail <- list()
  inf <- list()
  dg <- list()
  lc0 <- NULL
  ko <- function(m, w) data.table(src = r$src, id = r$id, t = r$t, model = m, why = w)
  fin <- function(o) {
    tmp <- paste0(r$file, ".tmp")
    saveRDS(o, tmp)
    file.rename(tmp, r$file)
  }
  if (sum(p$years <= r$t) < MIN_FIT_YEARS) {
    fin(list(d = NULL, fail = ko("ALL", "too few fitting years")))
    return(1)
  }
  if (is.na(sum(log(p$D[as.character(lo:hi), ] / p$E[as.character(lo:hi), ]))) ||
    any(p$D[as.character(lo:hi), ] <= 0)) {
    fin(list(d = NULL, fail = ko("ALL", "zero cells in age range")))
    return(1)
  }
  for (mn in mods) {
    ag <- if (mn %in% c("CBD", "M7")) max(lo, 55):hi else lo:hi
    x <- tryCatch(
      {
        f <- fit_model(mn, p, r$t, ag, lc0)
        if (mn == "LC") lc0 <- f
        fans_par(f, p, H, NSIM, LEVELS, seed4 = as.integer((r$seed * 10 + match(mn, mods)) %% 2e9),
          diag_ages = if (r$src != "hist" && r$t %in% ORIGINS_TEST) c(65L, 75L))
      },
      error = function(e) conditionMessage(e)
    )
    gc(FALSE)
    if (is.character(x) && grepl("allocat|memory", x)) return(0)
    if (is.character(x)) fail[[mn]] <- ko(mn, x) else {
      d <- x$d
      v <- setdiff(names(d), c("h", "age"))
      d[, (v) := lapply(.SD, function(z) as.integer(round(z * 1e4))), .SDcols = v]
      d <- d[!is.na(y)]
      setkey(d, h, age)
      hs <- if (nrow(d)) HS(d[, c("h", "age", F13), with = FALSE]) else NA
      ref <- HA[.(r$src, r$id, r$t, mn)]$hash
      same <- identical(as.character(hs), as.character(ref))
      inf[[mn]] <- cbind(ko(mn, "")[, why := NULL], x$info, rows = nrow(d), same = same)
      if (nrow(d)) res[[mn]] <- cbind(model = mn,
        if (same && !nzchar(Sys.getenv("LFC_KEEPALL"))) d[,
          c("h", "age", "y", grep("^F4_", names(d), value = TRUE)), with = FALSE] else d)
      if (!is.null(x$diag)) dg[[mn]] <- x$diag
    }
  }
  if (length(dg)) {
    tmp <- paste0(r$dfile, ".tmp")
    saveRDS(dg, tmp)
    file.rename(tmp, r$dfile)
  }
  fin(list(d = rbindlist(res, fill = TRUE), fail = rbindlist(fail), info = rbindlist(inf)))
  1
}

if (nrow(todo)) {
  library(parallel)
  cl <- makeCluster(nw)
  clusterExport(cl, c("D", "HA", "todo", "mods", "lo", "hi", "CODE", "F13", "HS"))
  invisible(clusterEvalQ(cl, {
    source(file.path(CODE, "config.R"))
    source(file.path(CODE, "lib_fit.R"))
    source(file.path(CODE, "lib_par.R"))
    library(digest)
    setDTthreads(1)
    tools::psnice(value = 10)
    NULL
  }))
  ch <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / (nw * 12)))
  for (cc in ch) {
    parLapplyLB(cl, cc, run1, chunk.size = 1)
    ff <- todo[cc]$file
    ff <- ff[file.exists(ff)]
    inf <- rbindlist(lapply(ff, function(g) readRDS(g)$info), fill = TRUE)
    if (length(ff) < length(cc)) cat("jobs to repeat (memory):", length(cc) - length(ff), "\n")
    cat(sprintf("%s  %d / %d   fits %d, identical to the saved run %d\n", format(Sys.time(), "%H:%M:%S"),
      max(cc), nrow(todo), nrow(inf), sum(inf$same)))
    if (nrow(inf) && !all(inf$same)) {
      print(inf[same == FALSE][1:min(.N, 10)])
      stopCluster(cl)
      stop("versions 1-3 do not reproduce the saved run")
    }
  }
  stopCluster(cl)
}

cat(if (all(file.exists(J$file))) "DONE" else "NOT COMPLETE", tag, sum(file.exists(J$file)), "of", nrow(J),
  format(Sys.time()), "\n")
