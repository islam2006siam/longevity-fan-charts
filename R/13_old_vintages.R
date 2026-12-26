CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))

suppressMessages({
  library(StMoMo)
  library(demography)
})

a <- as.character(AGES)

rd <- function(f) {
  d <- fread(f, skip = 2, na.strings = ".", header = TRUE)
  d[, Age := as.integer(sub("\\+", "", Age))]
  d
}

nD <- rd(file.path(WORK, "../hmd_new/Deaths_1x1/Deaths_1x1.txt"))
nE <- rd(file.path(WORK, "../hmd_new/Exposures_1x1/Exposures_1x1.txt"))
g <- function(d, k, v, y) as.matrix(dcast(d[PopName == k & Age %in% AGES & Year %in% y], Age ~ Year,
  value.var = v),
rownames = "Age")
out <- list()

add <- function(lab, r) out[[lab]] <<- data.table(snapshot = lab,
  years = paste(range(as.integer(colnames(r))),
    collapse = "-"), mean_abs = mean(abs(r)), p95 = quantile(abs(r), .95), p99 = quantile(abs(r), .99), last5_mean_abs = mean(abs(r[,
    tail(seq_len(ncol(r)), 5)])))

y <- 1961:2011
for (k in c("GBRTENW", "GBRCENW")) add(paste("StMoMo EWMaleData vs", k),
  log(EWMaleData$Dxt[a, as.character(y)] / EWMaleData$Ext[a, as.character(y)]) - log(g(nD, k, "Male",
    y) / g(nE, k, "Male", y)))
data(fr.mort, envir = environment())
if (!exists("fr.mort")) fr.mort <- demography::fr.mort
y <- 1950:2006
i <- match(AGES, fr.mort$age)
j <- match(y, fr.mort$year)

for (s in c("male", "female")) for (k in c("FRATNP", "FRACNP")) {
  m <- fr.mort$rate[[s]][i, j]
  dimnames(m) <- list(a, y)
  v <- if (s == "male") "Male" else "Female"
  add(paste("demography fr.mort", s, "vs", k), log(m) - log(g(nD, k, v, y) / g(nE, k, v, y)))
}

o <- rbindlist(out)
print(o)
fwrite(o, file.path(ROOT, "results/vintage_old_snapshots.csv"))
W <- readRDS(file.path(WORK, "wpp.rds"))
N <- readRDS(file.path(WORK, "hmd.rds"))

rat <- function(p) {
  y <- as.character(1994:2019)
  L <- log(p$D / p$E)[a, y]
  v <- 1 / p$D[a, y]
  d2 <- L[, 3:26] - 2 * L[, 2:25] + L[, 1:24]
  e <- v[, 3:26] + 4 * v[, 2:25] + v[, 1:24]
  sqrt(mean(d2^2) / mean(e))
}

z <- data.table(id = names(W), wpp = sapply(W, rat))
z[, hmd := sapply(id, function(i) if (i %in% names(N)) rat(N[[i]]) else NA_real_)]
print(z[order(wpp)])
fwrite(z, file.path(ROOT, "results/noise_ratio.csv"))
