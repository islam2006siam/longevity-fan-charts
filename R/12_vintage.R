CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
N <- readRDS(file.path(WORK, "hmd.rds"))
O <- readRDS(file.path(WORK, "hmd2022.rds"))
W <- readRDS(file.path(WORK, "wpp.rds"))
a <- as.character(AGES)

cmp <- function(A, B) rbindlist(lapply(intersect(names(A), names(B)), function(i) {
  y <- as.character(intersect(A[[i]]$years, B[[i]]$years))
  r <- log((A[[i]]$D / A[[i]]$E)[a, y]) - log((B[[i]]$D / B[[i]]$E)[a, y])
  d <- log(A[[i]]$D[a, y] / B[[i]]$D[a, y])
  e <- log(A[[i]]$E[a, y] / B[[i]]$E[a, y])
  data.table(id = i, core = A[[i]]$core, year = rep(as.integer(y), each = 40), age = rep(AGES, length(y)),
    dr = as.vector(r), dd = as.vector(d), de = as.vector(e))
}))

V <- cmp(N, O)
V[, per := cut(year, c(1949, 1977, 1993, 2008, 2016, 2030),
  labels = c("1950-77", "1978-93", "1994-2008", "2009-16", "2017+"))]
s <- V[, .(pops = uniqueN(id), mean_abs = mean(abs(dr)), p95 = quantile(abs(dr), .95),
  p99 = quantile(abs(dr), .99), changed = mean(abs(dr) > 1e-6), deaths_changed = mean(abs(dd) > 1e-6), expo_changed = mean(abs(de) > 1e-6)),
by = per][order(per)]
print(s)
fwrite(s, file.path(ROOT, "results/vintage_hmd.csv"))
print(V[, .(mean_abs = mean(abs(dr)), max = max(abs(dr))), by = id][order(-mean_abs)][1:12])
X <- cmp(W, N)
X[, per := cut(year, c(1949, 1977, 1993, 2008, 2016, 2030),
  labels = c("1950-77", "1978-93", "1994-2008", "2009-16", "2017+"))]
x <- X[, .(pops = uniqueN(id), mean_diff = mean(dr), mean_abs = mean(abs(dr)), p95 = quantile(abs(dr), .95)),
  by = per][order(per)]
print(x)
fwrite(x, file.path(ROOT, "results/wpp_vs_hmd.csv"))
print(X[, .(mean_diff = mean(dr), mean_abs = mean(abs(dr))), by = id][order(-mean_abs)][1:12])

rg <- function(p) {
  L <- log(p$D / p$E)[a, as.character(1994:2019)]
  sd(L[, 3:26] - 2 * L[, 2:25] + L[, 1:24])
}

ids <- intersect(names(W), names(N))
q <- data.table(id = ids, wpp = sapply(W[ids], rg), hmd = sapply(N[ids], rg))
q[, ratio := wpp / hmd]
print(q[order(ratio)])
fwrite(q, file.path(ROOT, "results/roughness.csv"))
