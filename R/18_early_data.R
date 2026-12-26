CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))
a <- commandArgs(TRUE)[1]
SHIFT <- 45L
AR <- file.path(WORK, "art")

if (a == "data") {
  reg <- fread(text = "country,region,block,hmd
Denmark,Nordic,Denmark,DNK
Finland,Nordic,Finland,FIN
Norway,Nordic,Norway,NOR
Sweden,Nordic,Sweden,SWE
France,Western Europe,France,FRATNP
Netherlands,Western Europe,Netherlands,NLD
Switzerland,Western Europe,Switzerland,CHE
Italy,Southern Europe,Italy,ITA
England and Wales,English-speaking,United Kingdom,GBRTENW
Scotland,English-speaking,United Kingdom,GBR_SCO
New Zealand,English-speaking,New Zealand,NZL_NM")
  rd <- function(k) {
    d <- fread(file.path(WORK, sprintf("../hmd_new/%s/%s.txt", k, k)), skip = 2, na.strings = ".",
      header = TRUE)
    d[, Age := as.integer(sub("\\+", "", Age))]
    d[PopName %in% reg$hmd & Age %in% 20:100 & Year %between% c(1905, 1978)]
  }
  D <- rd("Deaths_1x1")
  E <- rd("Exposures_1x1")
  out <- list()
  for (i in seq_len(nrow(reg))) for (s in c("M", "F")) {
    r <- reg[i]
    v <- if (s == "M") "Male" else "Female"
    gm <- function(d) {
      m <- as.matrix(dcast(d[PopName == r$hmd], Age ~ Year, value.var = v), rownames = "Age")
      stopifnot(identical(as.integer(colnames(m)), 1905:1978))
      colnames(m) <- as.integer(colnames(m)) + SHIFT
      m
    }
    d <- gm(D)
    e <- gm(E)
    z <- as.character(AGES)
    stopifnot(all(is.finite(d[z, ])), all(is.finite(e[z, ])), all(d[z, ] > 0), all(e[z, ] > 0))
    id <- paste0(gsub("[^A-Za-z]", "", r$country), "_", s)
    out[[id]] <- list(id = id, country = r$country, region = r$region, block = r$block, sex = s,
      source = "HMD-early", core = TRUE, years = as.integer(colnames(d)), ages = as.integer(rownames(d)), D = d, E = e)
  }
  yy <- sapply(out, function(x) range(x$years) - SHIFT)
  stopifnot(length(out) == 22, all(yy[1, ] == 1905), all(yy[2, ] == 1978), max(ORIGINS) + H == 1978 + SHIFT,
    min(ORIGINS) == 1933 + SHIFT)
  chk <- D[PopName == "SWE" & Year == 1960 & Age == 70]$Male
  stopifnot(out$Sweden_M$D["70", as.character(1960 + SHIFT)] == chk)
  saveRDS(out, file.path(WORK, "hist.rds"))
  cat("EARLY DATA DONE", length(out), "populations,", uniqueN(sapply(out, `[[`, "block")), "blocks\n")
}

if (a == "nowar") {
  war <- 1940:1946 + SHIFT
  stopifnot(identical(range(war), c(1985L, 1991L)))
  for (k in c("archive", "raw")) {
    x <- readRDS(file.path(AR, sprintf("%s_early_hist.rds", k)))
    n0 <- nrow(x)
    y <- x[!(t + h) %in% war]
    stopifnot(nrow(y) < n0, nrow(y[t %in% ORIGINS_TEST]) == nrow(x[t %in% ORIGINS_TEST]))
    saveRDS(y, file.path(AR, sprintf("%s_nowar_hist.rds", k)))
    cat(k, "rows", n0, "->", nrow(y), "\n")
  }
}
