rmvn_ok <- function(V) is.matrix(V) && all(is.finite(V)) && min(eigen(V, symmetric = TRUE,
  only.values = TRUE)$values) > 0

sim_both <- function(f, H, nsim, seed4) {
  ages <- f$ages
  nA <- length(ages)
  t0 <- tail(f$years, 1)
  hs <- 0:H
  ax0 <- if (is.null(f$ax)) 0 else f$ax
  eta <- array(ax0, c(nA, H + 1, nsim))
  et4 <- eta
  kt <- as.matrix(f$kt)
  N <- nrow(kt)
  nY <- ncol(kt)
  d <- kt[, -1, drop = FALSE] - kt[, -nY, drop = FALSE]
  mu <- rowMeans(d)
  n <- ncol(d)
  z <- MASS::mvrnorm(H * nsim, rep(0, N), cov(t(d - mu)))
  z <- matrix(z, ncol = N)
  for (i in 1:N) {
    p <- matrix(z[, i], H, nsim) + mu[i]
    p <- rbind(kt[i, nY], kt[i, nY] + colCumsums(p))
    eta <- eta + as.vector(f$bx[, i] %o% p)
  }
  coh <- !is.null(f$gc) && any(is.finite(f$gc))
  co4 <- NA
  addg <- function(e, G) {
    gc <- f$gc
    ch <- f$cohorts
    last <- max(which(is.finite(gc)))
    for (k in seq_along(hs)) {
      cc <- t0 + hs[k] - ages
      old <- cc <= ch[last]
      if (any(old)) e[old, k, ] <- e[old, k, , drop = FALSE] + as.vector(f$b0x[old] * gc[match(cc[old], ch)])
      if (any(!old)) e[!old, k, ] <- e[!old, k, ,
        drop = FALSE] + as.vector(f$b0x[!old] * G[cc[!old] - ch[last], , drop = FALSE])
    }
    e
  }
  if (coh) {
    gc <- f$gc
    last <- max(which(is.finite(gc)))
    od <- f$gc_order
    stopifnot(od == c(1, 1, 0))
    m <- forecast::Arima(gc[1:last], order = od, include.constant = TRUE)
    co <- coef(m)
    nf <- (t0 + H - ages[1]) - f$cohorts[last]
    G <- E <- matrix(0, nf, nsim)
    phi <- co[["ar1"]]
    dr <- if ("drift" %in% names(co)) co[["drift"]] else 0
    w <- rep(gc[last] - gc[last - 1] - dr, nsim)
    g <- rep(gc[last], nsim)
    for (j in 1:nf) {
      e <- rnorm(nsim, 0, sqrt(m$sigma2))
      w <- phi * w + e
      g <- g + dr + w
      G[j, ] <- g
      E[j, ] <- e
    }
    eta <- addg(eta, G)
  }
  state <- .Random.seed
  set.seed(seed4)
  S <- tcrossprod(d - mu)
  Lh <- t(chol(S / (n - 1)))
  W <- rWishart(nsim, n - 1, solve(S))
  U <- matrix(rnorm(N * nsim), N)
  z4 <- z
  m4 <- matrix(0, N, nsim)
  Li <- solve(Lh)
  for (j in 1:nsim) {
    L <- t(chol(solve(matrix(W[, , j], N))))
    ix <- ((j - 1) * H + 1):(j * H)
    z4[ix, ] <- z[ix, , drop = FALSE] %*% t(L %*% Li)
    m4[, j] <- mu + L %*% U[, j] / sqrt(n)
  }
  for (i in 1:N) {
    p <- matrix(z4[, i], H, nsim) + rep(m4[i, ], each = H)
    p <- rbind(kt[i, nY], kt[i, nY] + colCumsums(p))
    et4 <- et4 + as.vector(f$bx[, i] %o% p)
  }
  if (coh) {
    V <- m$var.coef
    nm <- c("ar1", "drift")
    mm <- sum(is.finite(diff(gc[1:last])))
    co4 <- all(nm %in% names(co)) && all(nm %in% rownames(V)) && rmvn_ok(V[nm, nm])
    PD <- matrix(c(phi, dr), nsim, 2, byrow = TRUE)
    if (co4) {
      bad <- rep(TRUE, nsim)
      it <- 0
      while (any(bad) && it < 500) {
        PD[bad, ] <- MASS::mvrnorm(sum(bad), co[nm], V[nm, nm])
        bad <- abs(PD[, 1]) >= .99
        it <- it + 1
      }
      if (any(bad)) {
        co4 <- FALSE
        PD <- matrix(c(phi, dr), nsim, 2, byrow = TRUE)
      }
    }
    sc <- if (co4) sqrt((mm - 2) / rchisq(nsim, mm - 2)) else rep(1, nsim)
    w <- gc[last] - gc[last - 1] - PD[, 2]
    g <- rep(gc[last], nsim)
    G4 <- G
    for (j in 1:nf) {
      w <- PD[, 1] * w + sc * E[j, ]
      g <- g + PD[, 2] + w
      G4[j, ] <- g
    }
    et4 <- addg(et4, G4)
  }
  s4 <- .Random.seed
  assign(".Random.seed", state, envir = globalenv())
  inv <- if (f$model$link == "logit") plogis else exp
  list(R = inv(eta), R4 = inv(et4), state4 = s4, n = n, cohort_ok = co4)
}

fans_par <- function(f, p, H = 15L, nsim = 2000L, levels = c(80, 90, 95), seed4, diag_ages = NULL) {
  ages <- f$ages
  nA <- length(ages)
  t0 <- tail(f$years, 1)
  a <- as.character(ages)
  logit <- f$model$link == "logit"
  B <- sim_both(f, H, nsim, seed4)
  R <- B$R
  if (anyNA(R)) stop("non-finite paths")
  if (any(!is.finite(B$R4))) stop("non-finite paths, version 4")
  obs0 <- (f$Dxt / f$Ext)[, ncol(f$Dxt)]
  tom <- function(x) if (logit) -log1p(-pmin(x, 1 - 1e-9)) else x
  R0 <- R[, 1, , drop = FALSE]
  R1 <- R[, -1, , drop = FALSE]
  k0 <- as.vector((obs0 / R0[, 1, ])[, rep(1:nsim, each = H)])
  R2 <- R1 * k0
  M1 <- matrix(tom(R1), nA * H, nsim)
  M2 <- matrix(tom(R2), nA * H, nsim)
  Ej <- rep(p$E[a, as.character(t0)], H)
  D3 <- matrix(rpois(length(M2), pmin(M2 * Ej, 1e9)), nA * H, nsim)
  M4 <- matrix(tom(B$R4[, -1, , drop = FALSE] * k0), nA * H, nsim)
  st <- .Random.seed
  assign(".Random.seed", B$state4, envir = globalenv())
  D4 <- matrix(rpois(length(M4), pmin(M4 * Ej, 1e9)), nA * H, nsim)
  assign(".Random.seed", st, envir = globalenv())
  L <- list(F1 = log(M1), F2 = log(M2), F3 = log(pmax(D3, .5) / Ej), F4 = log(pmax(D4, .5) / Ej))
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
  dg <- if (!is.null(diag_ages)) lapply(setNames(diag_ages, diag_ages), function(sa) {
    i <- (0:(H - 1)) * nA + match(sa + 0:(H - 1), ages)
    lapply(list(v2 = M2[i, ], v4 = M4[i, ]), function(m) {
      x <- round(log(m) * 1e4)
      storage.mode(x) <- "integer"
      x
    })
  })
  list(d = out, diag = dg, info = data.table(n = B$n, cohort_ok = B$cohort_ok))
}
