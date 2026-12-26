CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_calib.R"))
options(width = 200, datatable.print.class = FALSE)
OLD <- commandArgs(TRUE)[1]
TB <- file.path(ROOT, "results")
OR <- c(1994L, 2001L, 2008L)
NEWM <- c("PLAT", "M7")
HS <- c(1, 5, 10, 15)
k <- c("src", "id", "model", "t", "h", "age")
v <- c("y", "F3_l95", "F3_u95")

parts <- function(tag, want) rbindlist(lapply(list.files(file.path(WORK, "parts", tag),
  pattern = sprintf("__(%s)\\.rds$", paste(OR, collapse = "|")), full.names = TRUE),
function(f) {
  x <- readRDS(f)
  stopifnot(identical(x$cohort, want))
  n <- strsplit(sub("\\.rds$", "", basename(f)), "__")[[1]]
  d <- x$d
  if (is.null(d) || !nrow(d)) NULL else d[!is.na(y), c("model", "h", "age", v), with = FALSE][,
    `:=`(src = n[1], id = n[2], t = as.integer(n[3]))]
}))

S <- rbindlist(lapply(c("wpp", "hmd"),
  function(s) readRDS(file.path(OLD, sprintf("archive_main_%s.rds", s)))[t %in% OR & model %in% NEWM,
    c("id", "model", "t", "h", "age", v), with = FALSE][, src := s]))
L <- list(saved = S, rerun = parts("mc110", "arima110"), new = parts("coh", "stmomo"))
for (i in names(L)) setnames(L[[i]], v, paste0(v, "_", i))
X <- Reduce(function(a, b) merge(a, b, by = k), L)
stopifnot(X$y_saved == X$y_rerun, X$y_saved == X$y_new)
cat("outcomes in all three runs:", nrow(X), "of", nrow(S), "in the saved run\n")

z <- function(D) rbindlist(lapply(names(L), function(i) {
  l <- D[[paste0("F3_l95_", i)]]
  u <- D[[paste0("F3_u95_", i)]]
  y <- D$y_saved
  data.table(run = i, coverage = mean(y >= l & y <= u), width = mean(u - l) / 1e4,
    iscore = mean(iscore(l, u, y, .05)) / 1e4, n = nrow(D))
}))

r <- rbind(X[h %in% HS, z(.SD), by = .(src, model, h)], X[, z(.SD), by = .(src, model)][, h := 99])
w <- dcast(r, src + model + h + n ~ run, value.var = c("coverage", "width", "iscore"))

for (q in c("coverage", "width", "iscore")) {
  w[, (paste0(q, "_noise")) := get(paste0(q, "_rerun")) - get(paste0(q, "_saved"))]
  w[, (paste0(q, "_process")) := get(paste0(q, "_new")) - get(paste0(q, "_rerun"))]
}

fwrite(w, file.path(TB, "cohort_noise.csv"))
print(w[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)][order(src, model, h),
  .(src, model, h, n, coverage_saved, coverage_rerun, coverage_new, width_saved, width_rerun, width_new,
    iscore_saved, iscore_rerun, iscore_new)])
cat("\nlargest absolute difference, rerun with the current process minus saved run (simulation noise): coverage",
  round(max(abs(w$coverage_noise)), 4), " width", round(max(abs(w$width_noise)),
    4), " score", round(max(abs(w$iscore_noise)), 4), "; relative width", round(max(abs(w$width_noise / w$width_saved)), 4), " relative score", round(max(abs(w$iscore_noise / w$iscore_saved)), 4), "\n")
cat("largest absolute difference, new process minus rerun with the current process (same random numbers): coverage",
  round(max(abs(w$coverage_process)), 4), " width", round(max(abs(w$width_process)),
    4), " score", round(max(abs(w$iscore_process)), 4), "\n")
