CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_fit.R"))
source(file.path(CODE, "lib_par.R"))
W <- readRDS(file.path(WORK, "wpp.rds"))
set.seed(SEED)
out <- list()

for (id in c("Sweden_F", "UnitedStates_M")) for (mn in c("LC", "CBD")) {
  p <- W[[id]]
  ag <- if (mn == "CBD") AGES_CBD else AGES
  f <- fit_model(mn, p, 2000, ag)
  ns <- 40000L
  B <- sim_both(f, 15L, ns, 99L)
  tr <- if (mn == "CBD") qlogis else log
  kt <- as.matrix(f$kt)
  d <- t(diff(t(kt)))
  n <- ncol(d)
  N <- nrow(d)
  S <- tcrossprod(d - rowMeans(d))
  i <- match(c(65, 85), ag)
  for (h in c(1, 5, 15)) for (j in i) {
    b <- f$bx[j, ]
    th <- sqrt(drop(t(b) %*% S %*% b) / (n - N - 2) * (h + h^2 / n))
    t3 <- sqrt(drop(t(b) %*% S %*% b) / (n - 1) * h)
    out[[length(out) + 1]] <- data.table(id, mn, age = ag[j], h, n, sd3 = sd(tr(B$R[j, h + 1, ])) / t3,
      sd4 = sd(tr(B$R4[j, h + 1, ])) / th, mean_shift = (mean(tr(B$R4[j, h + 1, ])) -
        mean(tr(B$R[j, h + 1, ]))) / th, ratio43 = th / t3)
  }
}

r <- rbindlist(out)
print(r, digits = 4)
fwrite(r, file.path(ROOT, "results/par_check.csv"))
stopifnot(abs(r$sd3 - 1) < .015, abs(r$sd4 - 1) < .015, abs(r$mean_shift) < .02)
