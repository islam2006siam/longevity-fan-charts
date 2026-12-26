CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
TB <- file.path(ROOT, "results")
HS <- c(1, 5, 10, 15)
NM <- c(wpp = "UN data", hmd = "HMD")
MN <- c(raw = "Raw", all = "Pool", blend = "Blend")
A <- list()
V <- list()

for (s in names(NM)) {
  C <- readRDS(file.path(WORK, sprintf("art/calib_main_%s.rds", s)))[model != "M7" & fan == "F3" &
    level == 95 & t0cal == 1978 & method %in% names(MN)]
  k <- c("id", "model", "band", "t", "h")
  ok <- C[, .(g = all(is.finite(q))), by = k][g == TRUE]
  C <- C[ok, on = k]
  A[[s]] <- rbind(C[, .(src = s, h = 0, cov = sum(cov) / sum(n)), by = .(sex, method)],
    C[h %in% HS, .(src = s, cov = sum(cov) / sum(n)), by = .(sex, method, h)], use.names = TRUE)
  V[[s]] <- fread(file.path(TB, sprintf("followup_%s_sex.csv", s)))[, src := s]
}

A <- rbindlist(A)
V <- rbindlist(V)
fwrite(A, file.path(TB, "supp_sex.csv"))
print(dcast(A, src + sex + method ~ h, value.var = "cov"))
print(V[, .(src, sex, hb, method, v)])
