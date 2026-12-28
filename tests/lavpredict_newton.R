# tests for lavPredict(optim_method = "newton"): the factor scores of models
# with known parameters are compared with an independent computation, that does
# not use any lavaan code
library(lavaan)

check <- function(label, x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), identical(is.na(x), is.na(y)))
  error <- max(abs(x - y), na.rm = TRUE)
  cat(sprintf("%-52s %.0e (tolerance %.0e)\n", label, error, tol))
  if (!(error < tol)) stop(label, ": the difference is too large")
}

## independent computation ---------------------------------------------------

# log(pnorm(b) - pnorm(a)), also far in the tails
log_interval <- function(a, b) {
  flip <- a > 0
  up <- pnorm(ifelse(flip, -a, b), log.p = TRUE)
  up + log1p(-exp(pnorm(ifelse(flip, -b, a), log.p = TRUE) - up))
}

# A model: lambda (items x factors), theta (unique variances), common (the
# residual covariance matrix is diag(theta) + sum of c c', for the vectors c in
# this list; an item is part of at most one of them), tau (list of thresholds,
# NULL for a numeric item), psi (covariance matrix of the factors), and
# optionally nu (the intercepts of the items; default: 0)

# minus the log-likelihood of one case. The items with a common residual u are
# independent given u: integrate over u
minus_loglik <- function(eta, y, m) {
  mu <- as.numeric(m$lambda %*% eta)
  sd <- sqrt(m$theta)
  log_item <- function(j, shift) {
    mean_j <- mu[j] + shift
    if (is.null(m$tau[[j]])) {
      return(dnorm(y[j], mean_j, sd[j], log = TRUE))
    }
    cuts <- c(-Inf, m$tau[[j]], Inf)[y[j] + 0:1]
    log_interval((cuts[1] - mean_j) / sd[j], (cuts[2] - mean_j) / sd[j])
  }
  todo <- which(!is.na(y))
  out <- 0
  for (common in m$common) {
    items <- intersect(which(common != 0), todo)
    todo <- setdiff(todo, items)
    log_f <- function(u) {
      value <- dnorm(u, log = TRUE)
      for (j in items) value <- value + log_item(j, common[j] * u)
      value
    }
    # zoom in on the part of u that matters
    u <- seq(-60, 60, length.out = 1201)
    for (zoom in 1:3) {
      value <- log_f(u)
      range_u <- range(u[value > max(value) - 50])
      width <- u[2] - u[1]
      u <- seq(range_u[1] - width, range_u[2] + width, length.out = 401)
    }
    value <- log_f(u)
    out <- out - max(value) -
      log(sum(exp(value - max(value))) * (u[2] - u[1]))
  }
  for (j in todo) out <- out - log_item(j, 0)
  out
}

objective <- function(eta, y, m) {
  minus_loglik(eta, y, m) + sum(eta * solve(m$psi, eta)) / 2
}

# the minimum of f (Newton-Raphson with numerical derivatives), and the
# standard errors
minimum <- function(f, d, scale = rep(1, d)) {
  h <- 1e-04 * scale
  unit <- diag(h, d)
  derivatives <- function(x) {
    f0 <- f(x)
    up <- apply(unit, 1, function(e) f(x + e))
    down <- apply(unit, 1, function(e) f(x - e))
    hess <- diag((up - 2 * f0 + down) / h^2, d)
    for (i in seq_len(d)) for (j in seq_len(i - 1)) {
      hess[i, j] <- hess[j, i] <-
        (f(x + unit[i, ] + unit[j, ]) - f(x + unit[i, ] - unit[j, ]) -
           f(x - unit[i, ] + unit[j, ]) + f(x - unit[i, ] - unit[j, ])) /
        (4 * h[i] * h[j])
    }
    list(f = f0, g = (up - down) / (2 * h), h = hess)
  }
  x <- numeric(d)
  for (iter in 1:200) {
    now <- derivatives(x)
    step <- solve(now$h, now$g)
    if (max(abs(step / scale)) < 1e-07) break
    a <- min(1, 2 / max(abs(step / scale)))
    while (f(x - a * step) > now$f + 1e-10 && a > 1e-10) a <- a / 2
    x <- x - a * step
  }
  stopifnot(iter < 200)
  c(x, sqrt(diag(solve(now$h))))
}
reference <- function(y, m, f = objective) {
  t(apply(as.matrix(y), 1, function(y_i) {
    minimum(function(eta) f(eta, y_i, m), ncol(m$lambda), sqrt(diag(m$psi)))
  }))
}

## the same models in lavaan --------------------------------------------------

number <- function(x) formatC(x, digits = 17, format = "g")
make_fit <- function(m) {
  item <- paste0("y", seq_along(m$theta))
  ordered <- !vapply(m$tau, is.null, NA)
  f <- paste0("f", seq_len(ncol(m$lambda)))
  covariances <- function(s, name) {
    use <- which(lower.tri(s, diag = TRUE) & s != 0, arr.ind = TRUE)
    paste0(name[use[, 1]], " ~~ ", number(s[use]), "*", name[use[, 2]])
  }
  theta <- diag(m$theta)
  for (common in m$common) theta <- theta + tcrossprod(common)
  model <- c(
    vapply(seq_along(f), function(k) {
      i <- which(m$lambda[, k] != 0)
      paste0(f[k], " =~ ", paste0(number(m$lambda[i, k]), "*", item[i],
                                  collapse = " + "))
    }, ""),
    covariances(m$psi, f), covariances(theta, item),
    paste0(item, " ~ ", number(if (is.null(m$nu)) 0 * m$theta else m$nu), "*1"),
    vapply(which(ordered), function(j) {
      paste0(item[j], " | ", paste0(number(m$tau[[j]]), "*t",
                                    seq_along(m$tau[[j]]), collapse = " + "))
    }, "")
  )
  # data with all the categories: only needed to set up the model
  data <- lapply(seq_along(item), function(j) {
    if (ordered[j]) {
      sample(rep_len(seq_len(length(m$tau[[j]]) + 1), 100))
    } else {
      rnorm(100)
    }
  })
  names(data) <- item
  suppressWarnings(lavaan(
    paste(model, collapse = "\n"), as.data.frame(data),
    ordered = item[ordered], do.fit = FALSE, meanstructure = TRUE,
    parameterization = "theta", missing = "pairwise"
  ))
}

# responses, with a few extreme patterns; the last two rows have missing values
responses <- function(m, n = 8) {
  d <- ncol(m$lambda)
  eta <- matrix(rnorm(n * d), n) %*% chol(m$psi)
  eta[1, ] <- 4 * sqrt(diag(m$psi))
  eta[2, ] <- c(4, rep(-4, d - 1)) * sqrt(diag(m$psi))
  y <- eta %*% t(m$lambda) +
    matrix(rnorm(n * length(m$theta)), n) %*% diag(sqrt(m$theta))
  for (common in m$common) y <- y + outer(rnorm(n), common)
  for (j in which(!vapply(m$tau, is.null, NA))) {
    y[, j] <- findInterval(y[, j], m$tau[[j]]) + 1
  }
  y[n - 1, 1:2] <- NA
  y[n, 3] <- NA
  setNames(as.data.frame(y), paste0("y", seq_len(ncol(y))))
}

# no warnings: every case converges
newton <- function(fit, y, ...) {
  old <- options(warn = 2)
  on.exit(options(old))
  lavPredict(fit, newdata = y, se = "standard", optim_method = "newton",
             parallel = "no", ...)
}

compare <- function(label, m, y = responses(m), tol = 1e-05, tol_se = tol) {
  d <- ncol(m$lambda)
  got <- newton(make_fit(m), y)
  want <- reference(y, m)
  check(paste0(label, ": scores"), got, want[, seq_len(d)], tol)
  check(paste0(label, ": SEs"), attr(got, "se")[[1]], want[, d + seq_len(d)],
        tol_se)
}

# 'nfac' factors with 'nitem' items each; common residuals of the corresponding
# items of the factors
make_model <- function(nfac, nitem, loading, unique, common = 0, cut = 1.5,
                       ncat = 5, numeric_items = integer(0), sign = 1) {
  total <- nfac * nitem
  lambda <- matrix(0, total, nfac)
  lambda[cbind(seq_len(total), rep(seq_len(nfac), each = nitem))] <- loading
  tau <- rep(list(seq(-cut, cut, length.out = ncat - 1)), total)
  tau[numeric_items] <- list(NULL)
  list(
    lambda = lambda, theta = rep(unique, total), tau = tau,
    psi = 0.5 + diag(0.5, nfac),
    common = if (common != 0) {
      lapply(seq_len(nitem), function(i) {
        out <- numeric(total)
        out[seq(i, total, by = nitem)] <- common * c(1, rep(sign, nfac - 1))
        out
      })
    }
  )
}

## 1. accuracy ----------------------------------------------------------------
set.seed(1)
compare("independent items", make_model(2, 4, 0.7, 0.36))
compare("independent items, two categories",
        make_model(2, 5, 0.8, 0.3, ncat = 2, cut = 0))
compare("independent items, ordered and numeric",
        make_model(2, 4, 0.7, 0.36, numeric_items = c(1, 6)))
# the thresholds are up to 125 residual SDs from the starting values
compare("independent items, residual SD 0.02",
        make_model(1, 5, 1, 0.0004, cut = 2.5))
compare("pairs", make_model(2, 4, 0.7, 0.3, 0.4))
compare("pairs, residual SD 0.14", make_model(2, 4, 0.99, 0.01, 0.1))
compare("pairs, residual SD 0.2", make_model(2, 4, 0.98, 0.02, 0.14))
compare("pairs, residual correlation -0.96",
        make_model(2, 4, 0.8, 0.01, 0.5, sign = -1))
compare("pairs, ordered and numeric",
        make_model(2, 4, 0.9, 0.05, 0.3, numeric_items = c(2, 7)))
# larger blocks: the probabilities are simulated
m <- make_model(3, 3, 0.7, 0.3, 0.4)
compare("blocks of three", m, responses(m, 4), tol = 2e-03)
m <- make_model(3, 3, 0.95, 0.02, 0.14, cut = 1.2)
compare("blocks of three, residual SD 0.2", m, responses(m, 4), tol = 2e-03)

## 2. blocks of three: extremely improbable patterns --------------------------
# (BFGS returns 1.689 for the first one; the solution is 1.185)
residual <- 1 - 0.996^2
m <- list(
  lambda = matrix(0.996, 6, 1), psi = diag(1),
  theta = residual * c(0.5, 0.5, 0.5, 1, 1, 1),
  common = list(sqrt(residual / 2) * c(1, 1, 1, 0, 0, 0)),
  tau = rep(list(c(-1.5, -0.5, 0.5, 1.5)), 6)
)
y <- rbind(c(5, 5, 1, 5, 5, 5), c(5, 5, 5, 5, 5, 5), c(1, 5, 5, 5, 5, 5),
           c(5, 1, 1, 1, 1, 1), c(3, 5, 1, 4, 4, 3))
compare("block of three, extremely improbable", m,
        setNames(as.data.frame(y), paste0("y", 1:6)), tol = 1e-03)

## 3. the scale of a latent variable does not matter --------------------------
m <- make_model(2, 3, 0.98, 0.0198, sqrt(0.0198))
y <- responses(m)
standard <- newton(make_fit(m), y)
standard_eap <- newton(make_fit(m), y, method = "EAP")
for (variance in c(1e-14, 1e-10, 1e-08, 1e+06, 1e+10)) {
  scaled <- m
  scaled$lambda <- m$lambda / sqrt(variance)
  scaled$psi <- m$psi * variance
  fit <- make_fit(scaled)
  got <- newton(fit, y)
  label <- paste0("factor variance ", variance)
  check(paste0(label, ": EBM"), got / sqrt(variance), standard, 1e-07)
  check(paste0(label, ": SEs"), attr(got, "se")[[1]] / sqrt(variance),
        attr(standard, "se")[[1]], 1e-07)
  check(paste0(label, ": EAP"), newton(fit, y, method = "EAP") /
          sqrt(variance), standard_eap, 1e-07)
}

# a numeric item with a large intercept, and a factor with a large variance (and
# small loadings). In the second row, only the numeric item is observed: the
# score is 0.8 * 1.3125 / (0.8^2 + 0.36)
m <- make_model(1, 4, 0.8, 0.36, numeric_items = 1)
y <- as.data.frame(rbind(c(1, 2, 3, 3), c(1.3125, NA, NA, NA)))
names(y) <- paste0("y", 1:4)
standard <- newton(make_fit(m), y)
check("numeric item only", standard[2, ], 1.05, 1e-10)
for (scale in c(1, 1e+06, 1e+08)) {
  scaled <- m
  scaled$lambda <- m$lambda / scale
  scaled$psi <- m$psi * scale^2
  scaled$nu <- c(1e+09, 0, 0, 0)
  got <- newton(make_fit(scaled), transform(y, y1 = y1 + 1e+09))
  label <- paste0("intercept 1e+09, factor SD ", scale)
  check(paste0(label, ": EBM"), got / scale, standard, 1e-06)
  check(paste0(label, ": SEs"), attr(got, "se")[[1]] / scale,
        attr(standard, "se")[[1]], 1e-06)
}

## 4. EAP and ML scores -------------------------------------------------------
m <- make_model(1, 6, 0.7, 0.36, 0)
m$common <- list(0.4 * c(1, 1, 0, 0, 0, 0))
y <- responses(m)
grid <- seq(-8, 8, length.out = 801)
eap <- t(apply(as.matrix(y), 1, function(y_i) {
  f <- vapply(grid, objective, 0, y = y_i, m = m)
  p <- exp(min(f) - f)
  p <- p / sum(p)
  mean_eta <- sum(p * grid)
  c(mean_eta, sqrt(sum(p * (grid - mean_eta)^2)))
}))
got <- newton(make_fit(m), y, method = "EAP")
check("EAP: scores", got, eap[, 1], 1e-04)
check("EAP: SEs", attr(got, "se")[[1]], eap[, 2], 1e-04)
# (without the patterns where the ML score is not finite)
y <- setNames(as.data.frame(rbind(c(5, 4, 5, 3, 5, 4), c(1, 2, 3, 1, 4, 2),
                                  c(3, NA, 2, 3, 4, 3))), names(y))
got <- newton(make_fit(m), y, method = "ML")
want <- reference(y, m, f = minus_loglik)
check("ML: scores", got, want[, 1], 1e-04)
check("ML: SEs", attr(got, "se")[[1]], want[, 2], 1e-04)

# a negative factor variance (Heywood case): it is not used for ML scores
heywood <- m
heywood$psi <- matrix(-0.05)
check("ML: negative factor variance", newton(make_fit(heywood), y,
                                             method = "ML"), got, 1e-07)

# all the items in an extreme category: the ML score is not finite, and the
# value depends on a vague prior; there must be no warning (blocks of four
# items)
m <- make_model(2, 4, 0.7, 0.42, 0)
m$common <- list(0.3 * rep(1:0, each = 4), 0.3 * rep(0:1, each = 4))
y <- setNames(as.data.frame(rbind(rep(5, 8), rep(c(5, 1), each = 4))),
              paste0("y", 1:8))
got <- newton(make_fit(m), y, method = "ML")
stopifnot(is.finite(got), sign(got) == rbind(c(1, 1), c(1, -1)))

# an outlier in a numeric item: the solution is far from the starting values
m <- make_model(1, 4, 0.7, 0.36, numeric_items = 1)
y <- setNames(as.data.frame(rbind(c(100, 3, 2, 4))), paste0("y", 1:4))
compare("outlier", m, y, tol = 1e-03)
y$y1 <- 1e+04 # (the reference is not accurate enough): no warning
stopifnot(newton(make_fit(m), y) > 1000)

## 5. fitted models: the same scores as with the default method ---------------
item <- paste0("x", 1:6)
data <- HolzingerSwineford1939
data[item] <- lapply(data[item], function(x) {
  as.integer(cut(x, quantile(x, c(0, 0.3, 0.6, 1)), include.lowest = TRUE))
})
data$x2[1:5] <- NA
model <- "visual =~ x1 + x2 + x3
          textual =~ x4 + x5 + x6"
fits <- list(
  delta = cfa(model, data, ordered = item, missing = "pairwise"),
  theta = cfa(model, data, ordered = item, missing = "pairwise",
              parameterization = "theta"),
  groups = cfa(model, data, ordered = item, missing = "pairwise",
               group = "school"),
  covariate = sem(paste(model, "\n visual + textual ~ ageyr"), data[-(1:5), ],
                  ordered = item),
  fixed.x = sem(paste(model, "\n visual + textual ~ ageyr"), data[-(1:5), ],
                ordered = item, conditional.x = FALSE),
  # observed dependent variables: effects of the latent variables through them
  observed = sem(paste(model, "\n x7 ~ visual + ageyr \n x8 ~ x7 + textual"),
                 data[-(1:5), ], ordered = item, conditional.x = FALSE),
  mixed = cfa(paste(model, "\n x7 + x8 ~~ 0*visual \n textual =~ x7 + x8"),
              data[-(1:5), ], ordered = item[1:4])
)
for (label in names(fits)) {
  a <- lavPredict(fits[[label]], optim_method = "newton")
  b <- lavPredict(fits[[label]], optim_method = "bfgs")
  check(paste0("newton and bfgs: ", label), unlist(a), unlist(b), 2e-03)
}

## 6. other -------------------------------------------------------------------
y <- data[1:40, ]
all_cases <- lavPredict(fits$delta, newdata = y, optim_method = "newton")
one_case <- lavPredict(fits$delta, newdata = y[7, ], optim_method = "newton")
check("a case does not depend on the others", one_case, all_cases[7, ], 1e-10)
two <- lavPredict(fits$delta, newdata = y, optim_method = "newton",
                  parallel = "snow", ncpus = 2L)
check("parallel = \"snow\"", two, all_cases, 1e-12)
message <- tryCatch(lavPredict(fits$delta, optim_method = "abc"),
                    error = conditionMessage)
stopifnot(grepl("must be one of", message))

cat("all tests passed\n")
