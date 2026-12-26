suppressWarnings(suppressMessages(library(data.table)))
ROOT <- Sys.getenv("LFC_ROOT")
WORK <- Sys.getenv("LFC_WORK")
stopifnot(nzchar(ROOT), nzchar(WORK), dir.exists(ROOT), dir.exists(WORK))
SEED <- 20261215
AGES <- 50:89
AGES_CBD <- 55:89
ORIGINS_CAL <- 1978:1993
ORIGINS_TEST <- 1994:2008
ORIGINS <- 1978:2008
H <- 15L
NSIM <- 2000L
LEVELS <- c(80, 90, 95)
YEAR_MAX <- 2023L
MIN_FIT_YEARS <- 20L
BANDS <- list("50-64" = 50:64, "65-74" = 65:74, "75-89" = 75:89)
band_of <- function(a) fifelse(a < 50, "30-49",
  fifelse(a <= 64, "50-64", fifelse(a <= 74, "65-74", fifelse(a <= 89, "75-89", "90-95"))))
hband <- function(h) factor(fifelse(h <= 5, "1-5", fifelse(h <= 10, "6-10", "11-15")),
  levels = c("1-5", "6-10", "11-15"))
MODELS <- c("LC", "APC", "RH", "PLAT", "CBD", "M7")

DEV14 <- c(
  "Denmark", "Finland", "Norway", "Sweden", "France", "Netherlands", "Switzerland", "Australia", "Canada",
  "United Kingdom", "United States", "Japan", "Republic of Korea", "Hong Kong SAR"
)
