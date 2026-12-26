set.seed(1)
a <- .05

sim <- function(K, m, r, rho, het, R = 4000) {
  mean(replicate(R, {
    z <- rnorm(m + 1)
    x <- array(sqrt(rho) * rep(rep(z, each = K), times = r) + sqrt(1 - rho) * rnorm(K * (m + 1) * r),
      c(K, m + 1, r))
    x <- x * (1 + het * (1:K) / K) + het * (1:K) / K
    p <- x[, 1:m, ]
    n <- length(p)
    k <- ceiling((n + 1) * (1 - a) - 1e-9)
    q <- sort(p)[k]
    mean(x[, m + 1, ] <= q)
  }))
}

g <- expand.grid(K = c(5, 20), m = c(2, 5, 16), rho = c(0, .5, 1), het = c(0, 2))
r <- 5
g$cover <- mapply(sim, g$K, g$m, r, g$rho, g$het, R = 2000)
g$bound <- with(g, (1 - a) * (K * m * r + 1) / (K * (m + 1) * r))
g$common <- g$m / (g$m + 1)
g$ok <- g$cover > g$bound - .01
print(round(g, 3))
stopifnot(g$ok)
m <- 2:16
cat("h = 15, test origins 1994-2008: m/(m+1) mean", round(mean(m / (m + 1)), 3), " first", round(2 / 3, 3),
  " last", round(16 / 17, 3), "; bound first/last/mean", round(.95 * c(2 / 3, 16 / 17, mean(m / (m + 1))),
    3), "\n")
