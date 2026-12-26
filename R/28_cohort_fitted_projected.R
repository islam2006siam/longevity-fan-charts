CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
source(file.path(CODE, "lib_calib.R"))
options(width = 220, datatable.print.class = FALSE)
OLD <- commandArgs(TRUE)[1]
AR <- file.path(WORK, "art")
TB <- file.path(ROOT, "results")
HS <- c(1, 5, 10, 15)
RUN <- list(UN = c("wpp", "main", "coh"), HMD = c("hmd", "main", "coh"),
  Early = c("hist", "early", "cohearly"))
k <- c("id", "sex", "model", "t", "h", "age")
out <- list()

for (s in names(RUN)) {
  r <- RUN[[s]]
  g <- function(dir, tag) readRDS(file.path(dir,
    sprintf("archive_%s_%s.rds", tag, r[1])))[t %in% ORIGINS_TEST,
    .(id, sex, model, t, h, age, y, l = F3_l95, u = F3_u95)]
  O <- g(OLD, r[2])
  N <- g(AR, r[3])
  X <- merge(O, N[, .(id, sex, model, t, h, age, l, u)], by = k, suffixes = c("_old", "_new"))
  rm(O, N)
  gc()
  X[, cohort_effect := fifelse(model %in% c("LC", "CBD"), "none",
    fifelse(age < fifelse(model == "M7", 55L, 50L) + 3L + h, "projected", "fitted"))]
  for (v in c("old", "new")) {
    l <- X[[paste0("l_", v)]]
    u <- X[[paste0("u_", v)]]
    X[, `:=`(hit = y >= l & y <= u, wid = (u - l) / 1e4, sco = iscore(l, u, y, .05) / 1e4)]
    a <- function(by) {
      z <- X[, .(coverage = mean(hit), width = mean(wid), iscore = mean(sco), n = .N), by = by]
      z[, `:=`(set = s, spec = v)]
      z
    }
    out[[length(out) + 1]] <- rbind(a(c("model", "sex", "cohort_effect", "h"))[h %in% HS],
      a(c("model", "sex", "cohort_effect"))[, h := 99], a(c("model", "cohort_effect", "h"))[h %in% HS][,
        sex := "all"], a(c("model", "cohort_effect"))[, `:=`(h = 99, sex = "all")], use.names = TRUE)
  }
  rm(X)
  gc()
}

o <- rbindlist(out, use.names = TRUE)
fwrite(o, file.path(TB, "cohort_fitted_projected.csv"))
SP <- c(old = "ARIMA(1,1,0)", new = "ARIMA(2,0,0)")
f3 <- function(x) formatC(x, format = "f", digits = 3)

print(dcast(o[model %in% c("M7", "PLAT") & sex != "all",
  .(set, model, sex, cohort_effect, spec = SP[spec], h,
    v = sprintf("%s / %s / %s", f3(coverage), f3(width), f3(iscore)))],
set + model + sex + cohort_effect + spec ~ h, value.var = "v"),
nrows = 200)

print(dcast(o[model %in% c("M7", "PLAT") & sex == "all" & spec == "old", .(set, model, cohort_effect, h, n)],
  set + model + cohort_effect ~ h, value.var = "n"))
cat("\nunchanged models, both settings identical:",
  all(o[!model %in% c("M7", "PLAT"), .(d = max(abs(iscore[spec == "old"] - iscore[spec == "new"]))),
    by = .(set, model, sex, cohort_effect, h)]$d == 0), "\n")
