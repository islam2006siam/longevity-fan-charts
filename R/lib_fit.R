suppressWarnings(suppressMessages({
  library(StMoMo)
  library(matrixStats)
  library(data.table)
}))

.f2_plat <- function(x, ages) mean(ages) - x

.constPlat <- function(ax, bx, kt, b0x, gc, wxt, ages) {
  nYears <- dim(wxt)[2]
  x <- ages
  t <- 1:nYears
  c <- (1 - tail(ages, 1)):(nYears - ages[1])
  xbar <- mean(x)
  phi <- coef(lm(gc ~ 1 + c + I(c^2), na.action = na.omit))
  gc <- gc - phi[1] - phi[2] * c - phi[3] * c^2
  kt[2, ] <- kt[2, ] + 2 * phi[3] * t
  kt[1, ] <- kt[1, ] + phi[2] * t + phi[3] * (t^2 - 2 * xbar * t)
  ax <- ax + phi[1] - phi[2] * x + phi[3] * x^2
  ci <- rowMeans(kt, na.rm = TRUE)
  ax <- ax + ci[1] + ci[2] * (xbar - x)
  kt[1, ] <- kt[1, ] - ci[1]
  kt[2, ] <- kt[2, ] - ci[2]
  list(ax = ax, bx = bx, kt = kt, b0x = b0x, gc = gc)
}

MODEL_SPEC <- list(
  LC = list(f = function() lc(link = "log"), coh = FALSE, logit = FALSE),
  APC = list(f = function() apc(link = "log"), coh = TRUE, logit = FALSE),
  RH = list(f = function() rh(link = "log", cohortAgeFun = "1", approxConst = TRUE), coh = TRUE,
    logit = FALSE),
  PLAT = list(f = function() StMoMo(link = "log", staticAgeFun = TRUE, periodAgeFun = c("1", .f2_plat),
    cohortAgeFun = "1", constFun = .constPlat),
  coh = TRUE, logit = FALSE),
  CBD = list(f = function() cbd(link = "logit"), coh = FALSE, logit = TRUE),
  M7 = list(f = function() m7(link = "logit"), coh = TRUE, logit = TRUE)
)

gc_order <- function(mn) {
  v <- Sys.getenv("LFC_COHORT", "arima110")
  stopifnot(v %in% c("arima110", "stmomo"))
  if (v == "stmomo" && mn %in% c("PLAT", "M7")) c(2, 0, 0) else c(1, 1, 0)
}

fit_years <- function(p, origin, y0 = 1950) {
  yf <- p$years[p$years <= origin & p$years >= y0]
  w <- Sys.getenv("LFC_WINDOW", "")
  if (nzchar(w)) {
    w <- as.integer(w)
    stopifnot(!is.na(w), w >= MIN_FIT_YEARS)
    yf <- yf[yf > origin - w]
  }
  yf
}

fit_model <- function(mn, p, origin, ages, start = NULL, y0 = 1950) {
  sp <- MODEL_SPEC[[mn]]
  yf <- fit_years(p, origin, y0)
  if (length(yf) < MIN_FIT_YEARS) stop("too few fitting years")
  sd <- structure(list(Dxt = p$D, Ext = p$E, ages = p$ages, years = p$years, type = "central", series = p$sex,
    label = p$id),
  class = "StMoMoData")
  if (sp$logit) sd <- central2initial(sd)
  a <- list(object = sp$f(), data = sd, ages.fit = ages, years.fit = yf,
    wxt = genWeightMat(ages, yf, clip = if (sp$coh) 3 else 0), verbose = FALSE)
  if (mn == "RH" && !is.null(start)) a <- c(a,
    list(start.ax = start$ax, start.bx = start$bx, start.kt = start$kt))
  f <- suppressWarnings(do.call(StMoMo::fit, a))
  if (isTRUE(f$fail) || (!is.null(f$conv) && !isTRUE(f$conv))) stop("no convergence")
  if (any(!is.finite(f$kt)) || (sp$coh && all(!is.finite(f$gc)))) stop("non-finite parameters")
  f$gc_order <- gc_order(mn)
  f
}

sim_paths <- function(f, H, nsim) {
  ages <- f$ages
  nA <- length(ages)
  t0 <- tail(f$years, 1)
  hs <- 0:H
  eta <- array(if (is.null(f$ax)) 0 else f$ax, c(nA, H + 1, nsim))
  kt <- as.matrix(f$kt)
  N <- nrow(kt)
  nY <- ncol(kt)
  d <- kt[, -1, drop = FALSE] - kt[, -nY, drop = FALSE]
  mu <- rowMeans(d)
  z <- MASS::mvrnorm(H * nsim, rep(0, N), cov(t(d - mu)))
  z <- matrix(z, ncol = N)
  for (i in 1:N) {
    p <- matrix(z[, i], H, nsim) + mu[i]
    p <- rbind(kt[i, nY], kt[i, nY] + colCumsums(p))
    eta <- eta + as.vector(f$bx[, i] %o% p)
  }
  if (!is.null(f$gc) && any(is.finite(f$gc))) {
    gc <- f$gc
    coh <- f$cohorts
    last <- max(which(is.finite(gc)))
    od <- f$gc_order
    m <- forecast::Arima(gc[1:last], order = od, include.constant = TRUE)
    co <- coef(m)
    nf <- (t0 + H - ages[1]) - coh[last]
    G <- matrix(0, nf, nsim)
    if (od[2] == 1) {
      phi <- co[["ar1"]]
      dr <- if ("drift" %in% names(co)) co[["drift"]] else 0
      w <- rep(gc[last] - gc[last - 1] - dr, nsim)
      g <- rep(gc[last], nsim)
      for (j in 1:nf) {
        w <- phi * w + rnorm(nsim, 0, sqrt(m$sigma2))
        g <- g + dr + w
        G[j, ] <- g
      }
    } else {
      mg <- co[["intercept"]]
      g2 <- rep(gc[last - 1] - mg, nsim)
      g1 <- rep(gc[last] - mg, nsim)
      for (j in 1:nf) {
        g <- co[["ar1"]] * g1 + co[["ar2"]] * g2 + rnorm(nsim, 0, sqrt(m$sigma2))
        g2 <- g1
        g1 <- g
        G[j, ] <- mg + g
      }
    }
    for (k in seq_along(hs)) {
      cc <- t0 + hs[k] - ages
      old <- cc <= coh[last]
      if (any(old)) eta[old, k, ] <- eta[old, k, ,
        drop = FALSE] + as.vector(f$b0x[old] * gc[match(cc[old], coh)])
      if (any(!old)) eta[!old, k, ] <- eta[!old, k, ,
        drop = FALSE] + as.vector(f$b0x[!old] * G[cc[!old] - coh[last], , drop = FALSE])
    }
  }
  if (f$model$link == "logit") plogis(eta) else exp(eta)
}

fans <- function(f, p, H = 15L, nsim = 2000L, levels = c(80, 90, 95)) {
  ages <- f$ages
  nA <- length(ages)
  t0 <- tail(f$years, 1)
  a <- as.character(ages)
  logit <- f$model$link == "logit"
  R <- sim_paths(f, H, nsim)
  if (anyNA(R)) stop("non-finite paths")
  obs0 <- (f$Dxt / f$Ext)[, ncol(f$Dxt)]
  tom <- function(x) if (logit) -log1p(-pmin(x, 1 - 1e-9)) else x
  R0 <- R[, 1, , drop = FALSE]
  R1 <- R[, -1, , drop = FALSE]
  R2 <- R1 * as.vector((obs0 / R0[, 1, ])[, rep(1:nsim, each = H)])
  M1 <- matrix(tom(R1), nA * H, nsim)
  M2 <- matrix(tom(R2), nA * H, nsim)
  Ej <- rep(p$E[a, as.character(t0)], H)
  D3 <- matrix(rpois(length(M2), pmin(M2 * Ej, 1e9)), nA * H, nsim)
  L <- list(F1 = log(M1), F2 = log(M2), F3 = log(pmax(D3, .5) / Ej))
  yy <- t0 + 1:H
  hv <- yy %in% p$years
  Y <- matrix(NA_real_, nA, H)
  Y[, hv] <- log((p$D / p$E)[a, as.character(yy[hv])])
  y <- as.vector(Y)
  pr <- sort(c((1 - levels / 100) / 2, 1 - (1 - levels / 100) / 2))
  lab <- c(paste0("l", sort(levels, decreasing = TRUE)), paste0("u", sort(levels)))
  out <- data.table(h = rep(1:H, each = nA), age = rep(ages, H), y = round(y, 5))
  for (k in names(L)) {
    q <- round(rowQuantiles(L[[k]], probs = c(pr, .5)), 5)
    set(out, j = paste0(k, "_", c(lab, "med")), value = as.data.table(q))
    set(out, j = paste0(k, "_pit"), value = round(rowMeans(L[[k]] <= y), 4))
  }
  out
}
