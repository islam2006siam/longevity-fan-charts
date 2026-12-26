CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_calib.R"))
options(width = 200, datatable.print.class = FALSE)
a <- commandArgs(TRUE)
tag <- a[1]
src <- a[2]
old <- a[3]
OLD <- a[4]
AR <- file.path(WORK, "art")
dir.create(AR, FALSE)
NEW <- c("PLAT", "M7")
af <- function(k, g = tag) file.path(AR, sprintf("%s_%s_%s.rds", k, g, src))

put <- function(x, f) {
  saveRDS(x, paste0(f, ".tmp"))
  stopifnot(file.rename(paste0(f, ".tmp"), f))
}

P <- readRDS(file.path(WORK, paste0(src, ".rds")))
meta <- rbindlist(lapply(P, function(x) data.table(id = x$id, sex = x$sex)))
f <- list.files(file.path(WORK, "parts", tag), pattern = paste0("^", src, "__.*rds$"), full.names = TRUE)
stopifnot(length(f) == nrow(meta) * length(ORIGINS))
n <- strsplit(sub("\\.rds$", "", basename(f)), "__")
L <- lapply(f, readRDS)
stopifnot(sapply(L, function(x) identical(x$cohort, "stmomo")))
fail <- rbindlist(lapply(L, `[[`, "fail"), fill = TRUE)

D <- rbindlist(lapply(seq_along(f), function(i) {
  d <- L[[i]]$d
  if (is.null(d) || !nrow(d)) NULL else {
    d[, `:=`(id = n[[i]][2], t = as.integer(n[[i]][3]))]
    d
  }
}))

rm(L)
gc()
stopifnot(D$model %in% NEW)
D <- D[!is.na(y)]
D[, band := band_of(age)]
D[meta, sex := i.sex, on = "id"]
A <- readRDS(file.path(OLD, sprintf("archive_%s_%s.rds", old, src)))
stopifnot(setequal(names(A), names(D)), identical(sapply(A, class)[names(D)], sapply(D, class)))
setcolorder(D, names(A))
cnt <- function(x) x[, .(fits = uniqueN(paste(id, t)), rows = .N), by = model]
cc <- merge(cnt(A), cnt(D), by = "model", all = TRUE, suffixes = c("_saved", "_new"))
print(cc[order(match(model, MODELS))])
ofile <- file.path(OLD, sprintf("failures_%s_%s.csv", old, src))
Fo <- if (file.exists(ofile) && file.size(ofile) > 0) fread(ofile) else data.table(src = character(),
  id = character(), t = integer(), model = character(), why = character())
if (nrow(fail)) stopifnot(fail$model %in% c(NEW, "ALL"),
  setequal(fail[model == "ALL", paste(id, t)], Fo[model == "ALL", paste(id, t)]))
fl <- rbind(Fo[!model %in% NEW], if (nrow(fail)) fail[model %in% NEW], fill = TRUE)
fwrite(fl, file.path(AR, sprintf("failures_%s_%s.csv", tag, src)))
cat(src, ": failed fits, saved run:", nrow(Fo), "(", nrow(Fo[model %in% NEW]),
  "of PLAT and M7 ); with the new process:", nrow(fl), "(", nrow(fl[model %in% NEW]), "of PLAT and M7 )\n")
X <- rbind(A[!model %in% NEW], D)
rm(A, D)
gc()
put(X, af("archive"))

raw <- rbindlist(lapply(c("F1", "F2", "F3"), function(k) rbindlist(lapply(LEVELS, function(v) {
  l <- paste0(k, "_l", v)
  u <- paste0(k, "_u", v)
  X[, .(fan = k, level = v, n = .N, cov = sum(y >= get(l) & y <= get(u)), below = sum(y < get(l)),
    above = sum(y > get(u)), w = sum(get(u) -
      get(l)) / 1e4, is = sum(iscore(get(l), get(u), y, 1 - v / 100)) / 1e4),
  by = .(id, sex, model, band, t, h)]
}))))

put(raw, af("raw"))
R0 <- readRDS(file.path(OLD, sprintf("raw_%s_%s.rds", old, src)))[!model %in% NEW]
k <- c("id", "sex", "model", "band", "t", "h", "fan", "level")
x <- merge(R0, raw[!model %in% NEW], by = k, all = TRUE)
stopifnot(nrow(x) == nrow(R0), !anyNA(x$is.y), x$n.x == x$n.y, x$cov.x == x$cov.y, x$below.x == x$below.y,
  x$above.x == x$above.y, isTRUE(all.equal(x$w.x, x$w.y)), isTRUE(all.equal(x$is.x, x$is.y)))
cat(src, ": archive rows", nrow(X), " fits", uniqueN(X[, .(id, t, model)]),
  "; raw results of LC, APC, RH, CBD identical to the saved run\n")

if (length(a) >= 5) {
  war <- 1940:1946 + 45L
  stopifnot(src == "hist", identical(range(war), c(1985L, 1991L)))
  for (k in c("archive", "raw")) {
    x <- if (k == "archive") X else raw
    n0 <- nrow(x)
    y <- x[!(t + h) %in% war]
    stopifnot(nrow(y) < n0, nrow(y[t %in% ORIGINS_TEST]) == nrow(x[t %in% ORIGINS_TEST]))
    put(y, af(k, a[5]))
    cat(k, "rows", n0, "->", nrow(y), "\n")
  }
  fwrite(fl, file.path(AR, sprintf("failures_%s_%s.csv", a[5], src)))
}
