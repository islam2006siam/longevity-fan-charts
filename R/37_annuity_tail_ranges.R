CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
TB <- file.path(ROOT, "results")
PP <- Sys.getenv("LFC_PATHS")
B <- 2000
A <- fread(file.path(TB, "annuity_levels.csv"))

R <- rbindlist(lapply(c("wpp", "hmd"), function(s) {
  O <- readRDS(file.path(PP, sprintf("annuity_%s.rds", s)))
  M <- rbindlist(lapply(readRDS(file.path(WORK, paste0(s, ".rds"))),
    function(x) data.table(id = x$id, block = x$block)))
  O <- M[O, on = "id"]
  O[, full := .N == 16, by = .(id, t, model, age, rate)]
  X <- O[full == TRUE & model != "M7" & age == 65 & rate == .02 & base %in% c("v2", "v4")]
  X[, m := paste0(method, "_", base)]
  bl <- unique(X[order(id, t, model), block])
  rbindlist(lapply(unique(X$m), function(k) {
    v <- X[m == k, .(x = sum(obs > q995), n = .N), by = block][match(bl, block)]
    set.seed(SEED)
    IX <- matrix(sample.int(length(bl), length(bl) * B, TRUE), ncol = B)
    b <- colSums(matrix(v$x[IX], ncol = B)) / colSums(matrix(v$n[IX], ncol = B))
    data.table(src = s, m = k, above995 = sum(v$x) / sum(v$n), lo = quantile(b, .025), hi = quantile(b, .975),
      blocks = length(bl))
  }))
}))

ref <- A[set == "five models" & age == 65 & rate == .02 & base %in% c("v2", "v4"),
  .(src, m = paste0(method, "_", base), ref = above995)]
stopifnot(nrow(merge(R, ref, by = c("src", "m"))) == nrow(R),
  merge(R, ref, by = c("src", "m"))[, max(abs(above995 - ref))] < 1e-12)
fwrite(R, file.path(TB, "annuity_tail_ranges.csv"))
print(R[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 4) else z)])
