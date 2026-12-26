CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
options(width = 190, datatable.print.class = FALSE, datatable.print.keys = FALSE)
TB <- file.path(ROOT, "results")
HS <- c(1, 5, 10, 15)
B <- 2000
set.seed(SEED)

boot <- function(d) {
  g <- d[, .(x = sum(x), n = sum(n)), by = block]
  k <- nrow(g)
  b <- replicate(B, {
    i <- sample.int(k, k, TRUE)
    sum(g$x[i]) / sum(g$n[i])
  })
  c(sum(g$x) / sum(g$n), quantile(b, c(.025, .975)), k)
}

MO <- c("LC", "APC", "RH", "PLAT", "CBD", "M7")
MD <- c(LC = "Lee--Carter", APC = "APC", RH = "Renshaw--Haberman", PLAT = "Plat", CBD = "CBD", M7 = "M7")
out <- list()

for (s in c("wpp", "hmd")) {
  P <- readRDS(file.path(WORK, paste0(s, ".rds")))
  M <- rbindlist(lapply(P, function(x) data.table(id = x$id, block = x$block)))
  C <- readRDS(file.path(WORK, sprintf("art/calib_main_%s.rds", s)))[fan == "F3" & level == 95 &
    t0cal == 1978 & method %in% c("raw", "all", "blend")]
  W <- dcast(C, id + sex + model + band + t + h + n ~ method, value.var = "is")
  W <- W[is.finite(all) & is.finite(blend) & is.finite(raw)]
  W[M, block := i.block, on = "id"]
  stopifnot(!anyNA(W$block))
  out[[s]] <- rbindlist(lapply(MO, function(m) rbindlist(lapply(HS, function(hh) {
    d <- W[model == m & h == hh]
    b <- boot(data.table(block = d$block, x = d$all - d$raw, n = d$n))
    data.table(src = s, model = m, h = hh, raw = sum(d$raw) / sum(d$n), pool = sum(d$all) / sum(d$n),
      diff = b[1], lo = b[2], hi = b[3], blocks = b[4], n = sum(d$n))
  }))))
}

out <- rbindlist(out)
out[, pct := 100 * diff / raw]
fwrite(out, file.path(TB, "model_horizon.csv"))

print(dcast(out[, .(src, model = factor(model, MO), h,
  v = sprintf("%+.0f%% %+.3f [%+.3f,%+.3f]%s", pct, diff, lo, hi,
    fifelse(hi < 0, "*", fifelse(lo > 0, "!", ""))))],
src + model ~ h, value.var = "v"))
