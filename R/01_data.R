source(file.path(Sys.getenv("LFC_ROOT"), "R/config.R"))

reg <- fread(text = "country,region,wpp,hmd
Denmark,Nordic,Denmark,DNK
Finland,Nordic,Finland,FIN
Norway,Nordic,Norway,NOR
Sweden,Nordic,Sweden,SWE
Austria,Western Europe,Austria,AUT
Belgium,Western Europe,Belgium,BEL
France,Western Europe,France,FRATNP
Netherlands,Western Europe,Netherlands,NLD
Switzerland,Western Europe,Switzerland,CHE
Greece,Southern Europe,Greece,GRC
Italy,Southern Europe,Italy,ITA
Portugal,Southern Europe,Portugal,PRT
Spain,Southern Europe,Spain,ESP
Australia,English-speaking,Australia,AUS
Canada,English-speaking,Canada,CAN
United Kingdom,English-speaking,United Kingdom,GBR_NP
United States,English-speaking,United States of America,USA
Japan,East Asia,Japan,JPN
Republic of Korea,East Asia,Republic of Korea,KOR
Hong Kong SAR,East Asia,\"China, Hong Kong SAR\",HKG
Taiwan,East Asia,\"China, Taiwan Province of China\",TWN
Ireland,English-speaking,,IRL
New Zealand,English-speaking,,NZL_NP
Iceland,Nordic,,ISL
Luxembourg,Western Europe,,LUX
West Germany,Western Europe,,DEUTW
East Germany,Central and Eastern Europe,,DEUTE
Czechia,Central and Eastern Europe,,CZE
Slovakia,Central and Eastern Europe,,SVK
Hungary,Central and Eastern Europe,,HUN
Poland,Central and Eastern Europe,,POL
Bulgaria,Central and Eastern Europe,,BGR
Estonia,Central and Eastern Europe,,EST
Latvia,Central and Eastern Europe,,LVA
Lithuania,Central and Eastern Europe,,LTU
Belarus,Central and Eastern Europe,,BLR
Russia,Central and Eastern Europe,,RUS
Ukraine,Central and Eastern Europe,,UKR
Slovenia,Central and Eastern Europe,,SVN
Croatia,Central and Eastern Europe,,HRV
Israel,Other,,ISR
Chile,Other,,CHL")

reg[, block := fifelse(country %in% c("West Germany", "East Germany"), "Germany", country)]
A <- 20:100
mk <- function(M, P) {
  list(m = M, E = P)
}
drops <- list()
note <- function(src, p, why) drops[[length(drops) + 1]] <<- data.table(source = src, pop = p, reason = why)

pack <- function(src, r, s, D, E, yrs, ages_full) {
  id <- paste0(gsub("[^A-Za-z]", "", r$country), "_", s)
  a <- as.character(AGES)
  D5 <- D[a, , drop = FALSE]
  E5 <- E[a, , drop = FALSE]
  y <- as.integer(colnames(D))
  if (any(!is.finite(D5)) || any(!is.finite(E5)) || any(E5 <= 0) || any(D5 <= 0)) {
    note(src, id, sprintf("%d zero or missing cells at ages 50-89",
      sum(!is.finite(D5) | !is.finite(E5) | E5 <= 0 | D5 <= 0)))
    return(NULL)
  }
  list(
    id = id, country = r$country, region = r$region, block = r$block, sex = s, source = src,
    core = nzchar(r$wpp), years = y, ages = as.integer(rownames(D)), D = D, E = E
  )
}

library(wpp2024)
data(mx1dt)
data(popAge1dt)
W <- list()

for (i in which(nzchar(reg$wpp))) for (s in c("M", "F")) {
  r <- reg[i]
  mx <- mx1dt[name == r$wpp & year %between% c(1950, 2023) & age %in% A,
    .(year, age, v = get(paste0("mx", s)))]
  pp <- popAge1dt[name == r$wpp & year %between% c(1949, 2023) & age %in% A,
    .(year, age, v = 1000 * get(paste0("pop", s)))]
  M <- as.matrix(dcast(mx, age ~ year, value.var = "v"), rownames = "age")
  P <- as.matrix(dcast(pp, age ~ year, value.var = "v"), rownames = "age")
  yy <- intersect(colnames(M), as.character(as.integer(colnames(P)) + 1L))
  yy <- yy[yy %in% colnames(P)]
  a <- intersect(rownames(M), rownames(P))
  E <- 0.5 * (P[a, as.character(as.integer(yy) - 1L)] + P[a, yy])
  colnames(E) <- yy
  x <- pack("WPP", r, s, M[a, yy] * E, E, yy)
  if (!is.null(x)) W[[x$id]] <- x
}

saveRDS(W, file.path(WORK, "wpp.rds"))

rd <- function(f, skip) {
  d <- fread(f, skip = skip, na.strings = ".", header = TRUE)
  d[, Age := as.integer(sub("\\+", "", Age))]
  d
}

new_D <- rd(file.path(WORK, "../hmd_new/Deaths_1x1/Deaths_1x1.txt"), 2)
new_E <- rd(file.path(WORK, "../hmd_new/Exposures_1x1/Exposures_1x1.txt"), 2)

getmat <- function(d, s, y0) {
  v <- if (s == "M") "Male" else "Female"
  d <- d[Age %in% A & Year >= y0]
  as.matrix(dcast(d, Age ~ Year, value.var = v), rownames = "Age")
}

build_hmd <- function(getD, getE, label, rule = TRUE) {
  out <- list()
  for (i in seq_len(nrow(reg))) {
    r <- reg[i]
    d <- getD(r$hmd)
    e <- getE(r$hmd)
    if (is.null(d) || !nrow(d)) next
    y <- range(d$Year)
    if (rule && (y[1] > 1959 || y[2] < 2019)) {
      note(label, r$country, sprintf("series %d-%d fails the length rule", y[1], y[2]))
      next
    }
    for (s in c("M", "F")) {
      x <- pack(label, r, s, getmat(d, s, 1950), getmat(e, s, 1950))
      if (!is.null(x)) out[[x$id]] <- x
    }
  }
  out
}

HM <- build_hmd(function(k) new_D[PopName == k], function(k) new_E[PopName == k], "HMD")
saveRDS(HM, file.path(WORK, "hmd.rds"))

o <- function(sub) function(k) {
  f <- file.path(WORK, "../hmd_2022", sub, paste0(k, ".", basename(sub), ".txt"))
  if (file.exists(f)) rd(f, 2) else NULL
}

OLD <- build_hmd(o("deaths/Deaths_1x1"), o("exposures/Exposures_1x1"), "HMD-2022", rule = FALSE)
OLD <- OLD[names(OLD) %in% names(HM)]
saveRDS(OLD, file.path(WORK, "hmd2022.rds"))
R <- rbindlist(lapply(c(W, HM),
  function(x) data.table(source = x$source, id = x$id, country = x$country, region = x$region,
    block = x$block, sex = x$sex, core = x$core, y0 = min(x$years), y1 = max(x$years))))
fwrite(R, file.path(ROOT, "data/register.csv"))
fwrite(rbindlist(drops), file.path(ROOT, "data/dropped.csv"))
file.copy(file.path(WORK, c("wpp.rds", "hmd.rds", "hmd2022.rds")), file.path(ROOT, "data"), overwrite = TRUE)
print(R[, .N, by = .(source, sex, core)])
print(R[source == "HMD" & sex == "M"])
print(rbindlist(drops))
