CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_calib.R"))
set.seed(1)
W <- readRDS(file.path(WORK, "wpp.rds"))
P <- W[sapply(W, function(x) x$sex == "M")]
meta <- rbindlist(lapply(P,
  function(x) data.table(id = x$id, sex = x$sex, region = x$region, block = x$block)))
sets <- peer_sets(meta, P, 1980:2008)
stopifnot(all(sapply(sets, function(s) all(diag(s$region), diag(s$cluster), diag(s$nn5)) &&
  all(rowSums(s$nn5) == 6) && all(sapply(s$rand,
  function(r) identical(unname(sort(rowSums(r))), unname(sort(rowSums(s$region)))))))))
G <- CJ(id = meta$id, t = ORIGINS, h = c(1L, 5L, 15L), age = 75:89)
G[, `:=`(sex = "M", model = "LC", band = "75-89")]

run <- function(sd_country, label) {
  X <- copy(G)
  X[, c := exp(sd_country * rnorm(1)), by = id]
  X[, y := 0.5 * c * rnorm(.N)]
  X[, `:=`(l = -0.5, u = 0.5)]
  r <- calib_block(X, sets, .95, ORIGINS_TEST, lambda = .5)
  r[grepl("rand", method), method := "random"]
  print(dcast(r[is.finite(q), .(v = round(sum(cov) / sum(n), 3)), by = .(method, h)], method ~ h,
    value.var = "v"))
  r
}

r1 <- run(0, "identical populations: every calibrated method must be near 0.95")
e <- r1[is.finite(q) & !method %in% c("raw", "hier"), .(v = sum(cov) / sum(n)), by = method]
stopifnot(all(abs(e$v - .95) < .03), abs(e[method == "all"]$v - .95) < .01)
r2 <- run(.6, "populations differ in spread: pool is right on average, wrong by country")
byc <- r2[method == "all", .(v = sum(cov) / sum(n)), by = id]
cat("all-pool coverage by country range", round(range(byc$v), 3), "\n")
X <- copy(G)
X[, y := rnorm(.N) * fifelse(t + h > 2000, 5, .25)]
X[, `:=`(l = -.5, u = .5)]
a <- calib_block(X, sets, .95, ORIGINS_TEST, random = FALSE)
stopifnot("leak: error spread after 2000 must not be visible to forecasts made at or before 2000" = a[method == "all" &
  t <= 2000, max(q)] < 1)
b <- aci_block(X[id == meta$id[1]], .95, .05)
stopifnot(b[t <= 2000, all(abs(alpha - .05) < .2)], b[t == 2001 & h == 15, n] == 15)
