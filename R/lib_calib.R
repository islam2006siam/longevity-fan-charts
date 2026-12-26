iscore <- function(l, u, y, a) (u - l) + (2 / a) * pmax(l - y, 0) + (2 / a) * pmax(y - u, 0)

kq <- function(n, lev) {
  k <- ceiling((n + 1) * lev - 1e-9)
  ifelse(k > n, NA, k)
}

pre_features <- function(P, t) t(sapply(P, function(p) {
  yy <- p$years[p$years <= t]
  L <- log(p$D / p$E)[as.character(50:89), as.character(yy)]
  n <- ncol(L)
  g <- list(1:15, 16:25, 26:40)
  c(sapply(g, function(i) mean(L[i, (n - 9):n])), sapply(g, function(i) {
    m <- colMeans(L[i, (n - 19):n])
    x <- 1:20
    cov(x, m) / var(x)
  }))
}))

peer_sets <- function(meta, P, origins, nrand = 20, seed = 1) {
  out <- list()
  for (s in unique(meta$sex)) {
    m <- meta[sex == s]
    ids <- m$id
    n <- length(ids)
    set.seed(seed)
    perm <- lapply(1:nrand, function(i) sample(m$region))
    reg <- outer(m$region, m$region, "==")
    dimnames(reg) <- list(ids, ids)
    rnd <- lapply(perm, function(g) {
      z <- outer(g, g, "==")
      dimnames(z) <- list(ids, ids)
      z
    })
    for (t in origins) {
      F <- scale(pre_features(P[ids], t))
      d <- as.matrix(dist(F))
      cl <- cutree(hclust(dist(F), "ward.D2"), min(4, n - 1))
      clu <- outer(cl, cl, "==")
      nn <- t(sapply(1:n, function(i) {
        r <- rank(replace(d[i, ], i, -1), ties.method = "first")
        r <= 6
      }))
      dimnames(clu) <- dimnames(nn) <- list(ids, ids)
      out[[paste(s, t)]] <- list(region = reg, cluster = clu, nn5 = nn, rand = rnd)
    }
  }
  out
}

calib_block <- function(X, sets, level, origins, lambda = NULL, random = TRUE, oracle = FALSE,
    t0cal = min(X$t)) {
  a <- 1 - level
  X <- X[is.finite(y) & u > l]
  X[, s := pmax(l - y, y - u) / (u - l)]
  sx <- X$sex[1]
  R <- list()
  z <- 0L
  setkey(X, band, h)
  for (b in unique(X$band)) for (hh in sort(unique(X$h))) {
    V <- X[.(b, hh)]
    if (!nrow(V) || is.na(V$s[1])) next
    for (tt in origins) {
      src <- V[t <= tt - hh & t >= t0cal]
      tg <- V[t == tt]
      if (!nrow(src) || !nrow(tg)) next
      o <- order(src$s)
      S <- src$s[o]
      ids <- sort(unique(src$id))
      lab <- match(src$id, ids)[o]
      cnt <- tabulate(lab, length(ids))
      PS <- sets[[paste(sx, tt)]]
      qm <- function(mask) {
        n <- sum(cnt[mask])
        k <- kq(n, level)
        if (is.na(k)) return(c(NA, n))
        c(S[which(cumsum(mask[lab]) >= k)[1]], n)
      }
      qhier <- function(mask) {
        K <- sum(mask)
        w <- ifelse(mask, 1 / ((K + 1) * cnt), 0)[lab]
        cw <- cumsum(w)
        k <- which(cw >= level - 1e-9)[1]
        c(if (is.na(k)) NA else S[k], sum(cnt[mask]))
      }
      qall <- qm(rep(TRUE, length(ids)))
      for (p in unique(tg$id)) {
        T <- tg[id == p]
        me <- ids == p
        Q <- rbind(raw = c(0, NA), own = qm(me), region = qm(PS$region[p, ids]),
          cluster = qm(PS$cluster[p, ids]), nn5 = qm(PS$nn5[p,
            ids]), all = qall, all_peers = qm(!me), region_peers = if (any(PS$region[p,
            ids] & !me)) qm(PS$region[p, ids] &
            !me) else c(NA, 0), hier = qhier(!me))
        if (random) Q <- rbind(Q, t(sapply(seq_along(PS$rand), function(i) qm(PS$rand[[i]][p, ids]))))
        if (random) rownames(Q)[10:nrow(Q)] <- paste0("rand", seq_along(PS$rand))
        if (!is.null(lambda)) {
          B <- t(sapply(lambda, function(v) c(v * Q["own", 1] + (1 - v) * Q["all", 1], Q["all", 2])))
          rownames(B) <- paste0("blend", lambda)
          Q <- rbind(Q, B)
        }
        w <- T$u - T$l
        z <- z + 1L
        nm <- nrow(T)
        L <- outer(-Q[, 1], w)
        lo <- sweep(L, 2, T$l, "+")
        up <- sweep(-L, 2, T$u, "+")
        yy <- matrix(T$y, nrow(Q), nm, byrow = TRUE)
        R[[z]] <- list(
          id = rep(p, nrow(Q)), band = b, t = tt, h = hh, method = rownames(Q), q = Q[, 1], ns = Q[,
            2], n = nm, cov = rowSums(yy >= lo & yy <= up), below = rowSums(yy < lo), above = rowSums(yy > up),
          w = rowSums(up - lo), is = rowSums(matrix(iscore(lo, up, yy, a), nrow(Q)))
        )
      }
    }
  }
  r <- rbindlist(R)
  r[, `:=`(sex = sx, model = X$model[1])]
  r
}

aci_block <- function(X, level, gammas, a1 = 1 - level, t_out = ORIGINS_TEST) {
  a <- 1 - level
  X <- X[is.finite(y) & u > l]
  X[, s := pmax(l - y, y - u) / (u - l)]
  R <- list()
  z <- 0L
  for (g in split(X, by = c("id", "band", "h"))) {
    hh <- g$h[1]
    T <- split(g, g$t)
    tt <- as.integer(names(T))
    sc <- lapply(T, `[[`, "s")
    for (gm in gammas) for (a0 in a1) {
      al <- a0
      err <- rep(NA_real_, length(tt))
      for (i in seq_along(tt)) {
        j <- match(tt[i] - hh, tt)
        if (!is.na(j) && is.finite(err[j])) al <- al + gm * (a - err[j])
        s <- unlist(sc[tt <= tt[i] - hh])
        n <- length(s)
        if (!n) next
        k <- ceiling((n + 1) * (1 - al) - 1e-9)
        q <- if (al >= 1) -Inf else if (k > n) Inf else if (k < 1) min(s) else sort(s)[k]
        d <- T[[i]]
        w <- d$u - d$l
        lo <- d$l - q * w
        up <- d$u + q * w
        err[i] <- mean(!(d$y >= lo & d$y <= up))
        if (tt[i] %in% t_out) {
          z <- z + 1L
          f <- is.finite(q)
          R[[z]] <- list(id = g$id[1], band = g$band[1], h = hh, t = tt[i], gamma = gm, a1 = a0, alpha = al,
            def = f, n = nrow(d), cov = sum(d$y >= lo & d$y <= up), w = if (f) sum(up -
              lo) else NA, is = if (f) sum(iscore(lo, up, d$y, a)) else NA)
        }
      }
    }
  }
  r <- rbindlist(R)
  r[, `:=`(sex = X$sex[1], model = X$model[1])]
  r
}
