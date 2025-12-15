# selective_stability_inference.R
# This file is intended to live in an R package under R/.
# It contains the Section 5 functions from the SSI Quarto notebook,
# rewritten with roxygen2 documentation suitable for packaging.

# NOTE:
# - These routines implement exact (finite-sample) *lasso selective inference*
#   under the Gaussian model y ~ N(X beta, sigma^2 I) with known sigma,
#   and then aggregate selective p-values across subsamples and lambdas
#   to form "Selective–Stability Inference" (SSI) p-values.
# - The selective-inference core follows the polyhedral framework of
#   Lee, Sun, Sun & Taylor (2016), but here we expose only the minimal
#   computational building blocks needed for the SSI pipeline.
# - This file is self-contained except for dependency on the 'glmnet' package.

#' Center/scale a design matrix and center a response
#'
#' Centers columns of \code{X} (optionally) and centers \code{y}, and (optionally)
#' rescales columns of \code{X} to have \eqn{\ell_2} norm \eqn{\sqrt{n}}.
#'
#' This is a convenience helper for the SSI pipeline. In the selective inference
#' derivations, \code{X} is treated as fixed, so any standardization you apply
#' becomes part of the design matrix and changes the target parameters.
#'
#' @param X A numeric matrix (or something coercible to a numeric matrix) with
#'   dimension \code{n x p}.
#' @param y A numeric vector of length \code{n}.
#' @param center Logical; if \code{TRUE}, center columns of \code{X} and \code{y}.
#' @param scale Logical; if \code{TRUE}, scale columns of \code{X}.
#'
#' @return A list with components:
#' \describe{
#'   \item{X}{Standardized design matrix.}
#'   \item{y}{Centered response.}
#'   \item{X_mean}{Column means subtracted from \code{X} (zeros if \code{center=FALSE}).}
#'   \item{y_mean}{Mean subtracted from \code{y} (zero if \code{center=FALSE}).}
#'   \item{scale_factors}{Column scaling factors used (ones if \code{scale=FALSE}).}
#' }
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(100), 20, 5)
#' y <- rnorm(20)
#' out <- standardize_Xy(X, y)
#' str(out)
#'
#' @export
standardize_Xy <- function(X, y, center = TRUE, scale = TRUE) {
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric (or coercible to a numeric matrix).")
  y <- as.numeric(y)

  n <- nrow(X)
  p <- ncol(X)
  if (length(y) != n) stop("Length of y must equal nrow(X).")

  Xs <- X
  ys <- y

  if (center) {
    X_mean <- colMeans(Xs)
    y_mean <- mean(ys)
    Xs <- sweep(Xs, 2, X_mean, "-")
    ys <- ys - y_mean
  } else {
    X_mean <- rep(0, p)
    y_mean <- 0
  }

  if (scale) {
    norms <- sqrt(colSums(Xs^2))
    # Scale to have norm sqrt(n) (unless column is all zeros).
    scale_factors <- ifelse(norms > 0, norms / sqrt(n), 1.0)
    Xs <- sweep(Xs, 2, scale_factors, "/")
  } else {
    scale_factors <- rep(1.0, p)
  }

  list(X = Xs, y = ys, X_mean = X_mean, y_mean = y_mean, scale_factors = scale_factors)
}

#' Truncated Gaussian CDF
#'
#' Computes the CDF of \eqn{N(\mu,\sigma^2)} truncated to the interval
#' \eqn{[\mathrm{lo},\mathrm{hi}]}, evaluated at \code{x}.
#'
#' @param x Scalar evaluation point.
#' @param lo Lower truncation limit (may be \code{-Inf}).
#' @param hi Upper truncation limit (may be \code{Inf}).
#' @param mu Mean of the underlying Gaussian (default \code{0}).
#' @param sigma Standard deviation of the underlying Gaussian (default \code{1}).
#'
#' @return A scalar in \eqn{[0,1]} giving the truncated CDF, or \code{NA_real_}
#'   if the truncated distribution is degenerate (numerically zero mass).
#'
#' @examples
#' truncnorm_cdf(0, lo = -1, hi = 2, mu = 0, sigma = 1)
#'
#' @export
truncnorm_cdf <- function(x, lo, hi, mu = 0, sigma = 1) {
  if (!is.finite(sigma) || sigma <= 0) stop("sigma must be positive and finite.")
  a <- (lo - mu) / sigma
  b <- (hi - mu) / sigma
  z <- (x  - mu) / sigma

  num <- stats::pnorm(z) - stats::pnorm(a)
  den <- stats::pnorm(b) - stats::pnorm(a)

  if (den <= 0) return(NA_real_)
  num / den
}

#' Two-sided p-value for a truncated Gaussian test
#'
#' Computes a two-sided p-value for testing \eqn{H_0: \mu = \mu_0} in a model where
#' the observed statistic \code{x} follows a Gaussian \eqn{N(\mu,\sigma^2)} truncated to
#' \eqn{[\mathrm{lo},\mathrm{hi}]}.
#'
#' The p-value is defined as \eqn{2\min\{F(x),1-F(x)\}} where \eqn{F} is the truncated
#' Gaussian CDF under \eqn{H_0}.
#'
#' @param x Observed scalar statistic.
#' @param lo Lower truncation limit (may be \code{-Inf}).
#' @param hi Upper truncation limit (may be \code{Inf}).
#' @param sigma Standard deviation (must be positive).
#' @param mu0 Null mean \eqn{\mu_0} (default \code{0}).
#'
#' @return A scalar p-value in \eqn{[0,1]} (or \code{NA_real_} if undefined).
#'
#' @examples
#' truncnorm_two_sided_pvalue(0.2, lo = -1, hi = 2, sigma = 1)
#'
#' @export
truncnorm_two_sided_pvalue <- function(x, lo, hi, sigma, mu0 = 0) {
  cdf <- truncnorm_cdf(x, lo, hi, mu = mu0, sigma = sigma)
  if (is.na(cdf)) return(NA_real_)
  p <- 2 * min(cdf, 1 - cdf)
  p <- max(min(p, 1), 0)
  p
}

#' Fit the lasso with the "math" \eqn{\lambda} convention using \pkg{glmnet}
#'
#' Fits the lasso solution for a single \eqn{\lambda} under the objective
#' \deqn{\min_{\beta} \frac12 \|y - X\beta\|_2^2 + \lambda \|\beta\|_1.}
#'
#' Note: \code{glmnet} uses the scaled objective
#' \deqn{\min_{\beta} \frac{1}{2n}\|y - X\beta\|_2^2 + \lambda_{\mathrm{glmnet}}\|\beta\|_1,}
#' so this function passes \code{lambda = lam / n}.
#'
#' @param X Numeric design matrix (\code{n x p}).
#' @param y Numeric response vector (length \code{n}).
#' @param lam Nonnegative lasso penalty parameter in the "math" convention above.
#' @param thresh Convergence threshold passed to \code{glmnet::glmnet}.
#' @param maxit Maximum iterations passed to \code{glmnet::glmnet}.
#'
#' @return A numeric vector of lasso coefficients of length \code{p}.
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' n <- 50; p <- 10
#' X <- matrix(rnorm(n*p), n, p)
#' beta <- c(1, rep(0, p-1))
#' y <- X %*% beta + rnorm(n)
#' b <- lasso_fit_glmnet(X, y, lam = 10)
#' }
#'
#' @export
lasso_fit_glmnet <- function(X, y, lam, thresh = 1e-12, maxit = 100000) {
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric.")
  y <- as.numeric(y)
  n <- nrow(X)
  if (length(y) != n) stop("Length of y must equal nrow(X).")
  if (!is.finite(lam) || lam < 0) stop("lam must be finite and nonnegative.")

  fit <- glmnet::glmnet(
    x = X, y = y,
    alpha = 1,
    lambda = lam / n,
    intercept = FALSE,
    standardize = FALSE,
    thresh = thresh,
    maxit = maxit
  )
  beta <- as.vector(stats::coef(fit))[-1]
  beta
}

#' Active set and sign pattern from a coefficient vector
#'
#' Extracts indices of active (nonzero) coefficients and their signs.
#'
#' @param beta Numeric coefficient vector.
#' @param thresh Threshold for treating coefficients as nonzero.
#'
#' @return A list with \code{active} (integer indices) and \code{signs} (in \{-1, +1\}).
#'
#' @examples
#' beta <- c(0, 0.2, -1e-9, -0.5)
#' active_set_and_sign(beta, thresh = 1e-8)
#'
#' @export
active_set_and_sign <- function(beta, thresh = 1e-8) {
  beta <- as.numeric(beta)
  active <- which(abs(beta) > thresh)
  signs <- sign(beta[active])
  signs[signs == 0] <- 1
  list(active = active, signs = signs)
}

#' Polyhedral constraints for the lasso active set and signs
#'
#' Constructs matrices \code{A} and \code{b} such that, in the Gaussian model
#' \eqn{y \sim N(\mu,\sigma^2 I)}, the event "the lasso at penalty \eqn{\lambda} selects
#' active set \code{active} with sign vector \code{signs}" is equivalent (up to measure-zero
#' boundaries) to the polyhedral constraint \eqn{Ay \le b}.
#'
#' This is the key input needed for exact lasso selective inference via the polyhedral lemma.
#'
#' **Assumptions:** The selected sub-design \eqn{X_E} has full column rank.
#'
#' @param X Numeric design matrix (\code{n x p}).
#' @param lam Lasso penalty parameter \eqn{\lambda} in the objective
#'   \eqn{\tfrac12\|y-X\beta\|^2 + \lambda\|\beta\|_1}.
#' @param active Integer vector of active indices \eqn{E}.
#' @param signs Numeric sign vector for the active coefficients (length \code{length(active)}),
#'   entries typically \{-1,+1\}.
#'
#' @return A list \code{list(A = A, b = b)} defining the selection polyhedron \eqn{Ay \le b}.
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' n <- 30; p <- 6
#' X <- matrix(rnorm(n*p), n, p)
#' y <- rnorm(n)
#' beta_hat <- lasso_fit_glmnet(X, y, lam = 5)
#' aset <- active_set_and_sign(beta_hat)
#' constr <- lasso_polyhedron_constraints(X, lam = 5, active = aset$active, signs = aset$signs)
#' str(constr)
#' }
#'
#' @export
lasso_polyhedron_constraints <- function(X, lam, active, signs) {
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric.")
  n <- nrow(X)
  p <- ncol(X)
  if (!is.finite(lam) || lam < 0) stop("lam must be finite and nonnegative.")

  active <- as.integer(active)
  k <- length(active)

  if (k == 0) {
    A <- rbind(t(X), -t(X))
    b <- rep(lam, 2 * p)
    return(list(A = A, b = b))
  }

  if (length(signs) != k) stop("length(signs) must equal length(active).")

  X_E <- X[, active, drop = FALSE]
  inactive <- setdiff(seq_len(p), active)
  X_N <- X[, inactive, drop = FALSE]

  # Gram matrix and its inverse (requires X_E full rank)
  G <- crossprod(X_E)
  if (qr(G)$rank < ncol(G)) stop("X_E^T X_E is singular; X_E must have full column rank.")
  invG <- solve(G)

  s <- matrix(signs, ncol = 1)

  # Inactive constraints: |X_N^T (I - P_E) y + lam * X_N^T X_E invG s| <= lam
  XN_TXE <- crossprod(X_N, X_E)
  C <- t(X_N) - XN_TXE %*% invG %*% t(X_E)  # X_N^T (I - P_E)
  d <- XN_TXE %*% invG %*% s

  A1 <- C
  b1 <- lam * rep(1, length(inactive)) - lam * as.vector(d)

  A2 <- -C
  b2 <- lam * rep(1, length(inactive)) + lam * as.vector(d)

  # Active sign constraints: diag(s) * beta_E >= 0  <=>  -diag(s) invG X_E^T y <= -lam diag(s) invG s
  D <- diag(as.vector(signs), nrow = k, ncol = k)
  A3 <- - D %*% invG %*% t(X_E)
  b3 <- - lam * as.vector(D %*% invG %*% s)

  A <- rbind(A1, A2, A3)
  b <- c(b1, b2, b3)

  list(A = A, b = b)
}

#' Truncation interval induced by a polyhedral selection event
#'
#' For Gaussian data \eqn{y \sim N(\mu,\sigma^2 I)} and a polyhedral event
#' \eqn{Ay \le b}, the polyhedral lemma implies that for any contrast vector
#' \eqn{\eta}, the scalar statistic \eqn{T = \eta^T y} has a (conditionally)
#' truncated normal distribution, truncated to an interval
#' \eqn{[V^-(z), V^+(z)]} where \eqn{z = (I-P_\eta) y}.
#'
#' This function computes the observed \code{t_obs = eta^T y} and the truncation limits.
#'
#' @param A Matrix defining the selection polyhedron.
#' @param b Vector defining the selection polyhedron.
#' @param eta Numeric contrast vector (length \code{n}).
#' @param y Numeric data vector (length \code{n}).
#' @param tol Numerical tolerance for testing whether a constraint depends on \code{T}.
#'
#' @return A list with \code{lo}, \code{hi}, \code{t_obs}, and \code{z}.
#'   Returns \code{NULL} if the polyhedron is (numerically) infeasible for the provided \code{y}.
#'
#' @examples
#' \dontrun{
#' # Example requires a real (A,b) from a selection event; see lasso_selective_pvalues().
#' }
#'
#' @export
polyhedral_truncation_interval <- function(A, b, eta, y, tol = 1e-12) {
  A <- as.matrix(A)
  b <- as.numeric(b)
  eta <- as.numeric(eta)
  y <- as.numeric(y)

  n <- length(y)
  if (nrow(A) != length(b)) stop("nrow(A) must equal length(b).")
  if (ncol(A) != n) stop("ncol(A) must equal length(y).")
  if (length(eta) != n) stop("length(eta) must equal length(y).")

  et_norm2 <- sum(eta^2)
  if (et_norm2 <= 0) stop("eta has zero norm")

  t_obs <- sum(eta * y)
  z <- y - eta * (t_obs / et_norm2)

  a <- as.vector(A %*% eta) / et_norm2
  Az <- as.vector(A %*% z)

  lo <- -Inf
  hi <-  Inf

  for (i in seq_along(a)) {
    ai <- a[i]
    Azi <- Az[i]
    bi <- b[i]

    if (ai > tol) {
      hi <- min(hi, (bi - Azi) / ai)
    } else if (ai < -tol) {
      lo <- max(lo, (bi - Azi) / ai)
    } else {
      # Constraint does not depend on T; it must be satisfied by Az alone.
      if (Azi > bi + 1e-8) return(NULL)
    }
  }

  list(lo = lo, hi = hi, t_obs = t_obs, z = z)
}

#' Exact lasso selective p-values (polyhedral method; selected-model targets)
#'
#' Computes selective p-values for each feature selected by the lasso at a fixed penalty
#' \eqn{\lambda}, under the Gaussian linear model
#' \deqn{y = X\beta + \varepsilon, \quad \varepsilon \sim N(0,\sigma^2 I_n).}
#'
#' The method conditions on the lasso selection event (active set and signs) and uses the
#' polyhedral lemma to obtain a truncated-normal pivot for each selected coefficient.
#'
#' **Target parameter:** For a selected active set \eqn{E}, inference is for the
#' *selected-model* (population least-squares) coefficient
#' \eqn{\theta_j(E) = e_j^T (X_E^T X_E)^{-1} X_E^T \mu}.
#' This target depends on \eqn{E} and generally differs from the "full-model" coefficient
#' when predictors are correlated.
#'
#' @param X Numeric design matrix (\code{n x p}).
#' @param y Numeric response vector (length \code{n}).
#' @param lam Lasso penalty parameter \eqn{\lambda} in \eqn{\tfrac12\|y-X\beta\|^2 + \lambda\|\beta\|_1}.
#' @param sigma Known noise standard deviation \eqn{\sigma}.
#' @param beta_hat Lasso coefficient vector at \code{lam}. You can obtain this via
#'   \code{\link{lasso_fit_glmnet}} or a \code{glmnet} path.
#' @param active_thresh Threshold for defining active coordinates from \code{beta_hat}.
#'
#' @return A list with:
#' \describe{
#'   \item{pvals}{Length-\code{p} vector of selective p-values (1 for unselected variables).}
#'   \item{active}{Integer vector of selected indices.}
#' }
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' n <- 80; p <- 20
#' X <- matrix(rnorm(n*p), n, p)
#' beta <- c(1, 1, rep(0, p-2))
#' sigma <- 1
#' y <- X %*% beta + rnorm(n, sd = sigma)
#' lam <- max(abs(crossprod(X, y))) * 0.2
#' beta_hat <- lasso_fit_glmnet(X, y, lam)
#' out <- lasso_selective_pvalues(X, y, lam, sigma = sigma, beta_hat = beta_hat)
#' head(out$pvals)
#' }
#'
#' @export
lasso_selective_pvalues <- function(X, y, lam, sigma, beta_hat, active_thresh = 1e-8) {
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric.")
  y <- as.numeric(y)
  n <- nrow(X)
  p <- ncol(X)
  if (length(y) != n) stop("Length of y must equal nrow(X).")

  if (!is.finite(lam) || lam < 0) stop("lam must be finite and nonnegative.")
  if (!is.finite(sigma) || sigma <= 0) stop("sigma must be positive and finite.")

  beta_hat <- as.numeric(beta_hat)
  if (length(beta_hat) != p) stop("length(beta_hat) must equal ncol(X).")

  pvals <- rep(1, p)

  aset <- active_set_and_sign(beta_hat, thresh = active_thresh)
  active <- aset$active
  signs <- aset$signs
  k <- length(active)

  if (k == 0) return(list(pvals = pvals, active = active))

  constr <- lasso_polyhedron_constraints(X, lam, active, signs)
  A <- constr$A
  b <- constr$b

  X_E <- X[, active, drop = FALSE]
  G <- crossprod(X_E)
  if (qr(G)$rank < ncol(G)) stop("X_E^T X_E is singular; X_E must have full column rank.")
  invG <- solve(G)

  # Eta = X_E (X_E^T X_E)^{-1}; column idx corresponds to coefficient idx inside E.
  Eta <- X_E %*% invG

  for (idx in seq_len(k)) {
    j <- active[idx]
    eta <- Eta[, idx]

    interval <- polyhedral_truncation_interval(A, b, eta, y)
    if (is.null(interval)) {
      pvals[j] <- NA_real_
      next
    }

    sigma_t <- sigma * sqrt(sum(eta^2))
    pvals[j] <- truncnorm_two_sided_pvalue(interval$t_obs, interval$lo, interval$hi,
                                           sigma = sigma_t, mu0 = 0)
  }

  list(pvals = pvals, active = active)
}

#' Bonferroni-min combination of p-values across multiple tests
#'
#' Given a matrix of p-values where rows correspond to repeated "runs" (e.g. subsamples
#' or lambdas) and columns correspond to hypotheses/features, this combines by taking the
#' minimum p-value within each column and applying a Bonferroni correction.
#'
#' This combination is valid under arbitrary dependence (it uses the union bound),
#' but can be conservative.
#'
#' @param pvals_mat Numeric matrix of p-values (\code{n_runs x p_features}).
#' @param mtests Positive integer; the Bonferroni factor (typically \code{n_runs}).
#'
#' @return A length-\code{p_features} vector of combined p-values.
#'
#' @examples
#' pmat <- matrix(runif(20), nrow = 4)
#' combine_pvalues_min_bonferroni(pmat, mtests = nrow(pmat))
#'
#' @export
combine_pvalues_min_bonferroni <- function(pvals_mat, mtests) {
  pvals_mat <- as.matrix(pvals_mat)
  if (!is.numeric(pvals_mat)) stop("pvals_mat must be numeric.")
  if (!is.finite(mtests) || mtests <= 0) stop("mtests must be a positive number.")

  min_p <- apply(pvals_mat, 2, min, na.rm = TRUE)
  pmin(1, mtests * min_p)
}

#' Cauchy combination of p-values (Liu & Xie 2020)
#'
#' Combines p-values columnwise using the Cauchy combination method, which is often robust
#' to dependence and can be powerful for sparse signals.
#'
#' **Warning:** Validity requires conditions beyond mere super-uniformity in general.
#' In the SSI notebook we use the Bonferroni-min method for fully dependence-robust guarantees.
#'
#' @param pvals_mat Numeric matrix of p-values (\code{n_runs x p_features}).
#' @param weights Optional nonnegative weights of length \code{n_runs}. Defaults to equal weights.
#' @param eps Clipping constant to avoid \code{tan()} overflow at 0 or 1.
#'
#' @return A length-\code{p_features} vector of combined p-values.
#'
#' @references
#' Liu, Y. and Xie, J. (2020). Cauchy combination test: a powerful test with analytic p-value calculation
#' under arbitrary dependency structures. \emph{JASA}.
#'
#' @examples
#' pmat <- matrix(runif(20), nrow = 4)
#' combine_pvalues_cauchy(pmat)
#'
#' @export
combine_pvalues_cauchy <- function(pvals_mat, weights = NULL, eps = 1e-15) {
  pvals_mat <- as.matrix(pvals_mat)
  if (!is.numeric(pvals_mat)) stop("pvals_mat must be numeric.")

  B <- nrow(pvals_mat)
  if (is.null(weights)) weights <- rep(1 / B, B)
  weights <- as.numeric(weights)
  if (length(weights) != B) stop("length(weights) must equal nrow(pvals_mat).")
  if (any(weights < 0)) stop("weights must be nonnegative.")
  weights <- weights / sum(weights)

  p_clip <- pmin(pmax(pvals_mat, eps), 1 - eps)
  Tstat <- colSums(weights * tan(pi * (0.5 - p_clip)))
  p_comb <- 0.5 - atan(Tstat) / pi
  pmin(pmax(p_comb, 0), 1)
}

#' Fisher combination of p-values
#'
#' Combines p-values columnwise using Fisher's method:
#' \deqn{-2\sum_{b=1}^B \log(p_b) \sim \chi^2_{2B} \quad \text{under independence}.}
#'
#' **Warning:** Under arbitrary dependence, Fisher's method may not control Type I error.
#' Use Bonferroni-min for dependence-robustness.
#'
#' @param pvals_mat Numeric matrix of p-values (\code{n_runs x p_features}).
#' @param eps Clipping constant to avoid \code{log(0)}.
#'
#' @return A length-\code{p_features} vector of combined p-values.
#'
#' @examples
#' pmat <- matrix(runif(20), nrow = 4)
#' combine_pvalues_fisher(pmat)
#'
#' @export
combine_pvalues_fisher <- function(pvals_mat, eps = 1e-300) {
  pvals_mat <- as.matrix(pvals_mat)
  if (!is.numeric(pvals_mat)) stop("pvals_mat must be numeric.")

  B <- nrow(pvals_mat)
  p_clip <- pmax(pvals_mat, eps)
  stat <- -2 * colSums(log(p_clip))
  stats::pchisq(stat, df = 2 * B, lower.tail = FALSE)
}

#' Create an SSI configuration object
#'
#' Returns a list of configuration parameters controlling the SSI pipeline.
#'
#' @param B Number of subsamples.
#' @param n_lams Number of lambda values in the grid per subsample.
#' @param lam_min_ratio Ratio between minimum and maximum lambda.
#' @param subsample_fraction Fraction of data used per subsample (e.g. \code{0.5} for half-sampling).
#' @param combine_over_lam How to combine across lambda values. Currently the pipeline uses
#'   Bonferroni-min; this argument is reserved for extension.
#' @param combine_over_B How to combine across subsamples. One of \code{"bonferroni"}, \code{"cauchy"}, \code{"fisher"}.
#' @param lasso_thresh Convergence threshold passed to \code{glmnet::glmnet}.
#' @param lasso_maxit Maximum iterations passed to \code{glmnet::glmnet}.
#' @param active_thresh Threshold for treating lasso coefficients as nonzero.
#' @param seed Random seed for reproducibility.
#'
#' @return A named list (configuration object) consumed by \code{\link{ssi_fit}}.
#'
#' @examples
#' cfg <- SSIConfig(B = 10, n_lams = 20, seed = 123)
#' str(cfg)
#'
#' @export
SSIConfig <- function(
  B = 20,
  n_lams = 10,
  lam_min_ratio = 0.1,
  subsample_fraction = 0.5,
  combine_over_lam = "bonferroni",
  combine_over_B   = "bonferroni",
  lasso_thresh = 1e-12,
  lasso_maxit  = 100000,
  active_thresh = 1e-8,
  seed = 0
) {
  if (!is.finite(B) || B <= 0) stop("B must be positive.")
  if (!is.finite(n_lams) || n_lams <= 0) stop("n_lams must be positive.")
  if (!is.finite(lam_min_ratio) || lam_min_ratio <= 0 || lam_min_ratio > 1) {
    stop("lam_min_ratio must be in (0,1].")
  }
  if (!is.finite(subsample_fraction) || subsample_fraction <= 0 || subsample_fraction > 1) {
    stop("subsample_fraction must be in (0,1].")
  }
  if (!combine_over_B %in% c("bonferroni", "cauchy", "fisher")) {
    stop('combine_over_B must be one of "bonferroni", "cauchy", "fisher".')
  }

  list(
    B = as.integer(B),
    n_lams = as.integer(n_lams),
    lam_min_ratio = lam_min_ratio,
    subsample_fraction = subsample_fraction,
    combine_over_lam = combine_over_lam,
    combine_over_B = combine_over_B,
    lasso_thresh = lasso_thresh,
    lasso_maxit = as.integer(lasso_maxit),
    active_thresh = active_thresh,
    seed = seed
  )
}

#' Fit the Selective--Stability Inference (SSI) pipeline
#'
#' Runs SSI for a Gaussian linear model with known \code{sigma}:
#'
#' 1. Draw \code{B} subsamples (without replacement) of size \code{floor(n * subsample_fraction)}.
#' 2. In each subsample, fit a lasso path on a grid of \code{n_lams} penalty values \eqn{\lambda}.
#' 3. For each (subsample, lambda), compute exact lasso selective p-values for selected features.
#' 4. Aggregate over lambdas in the subsample via Bonferroni-min.
#' 5. Aggregate over subsamples via the method specified by \code{combine_over_B}.
#'
#' Under the null, the Bonferroni-min aggregation yields p-values that are super-uniform
#' without requiring independence across lambdas or subsamples (union bound). This supports
#' downstream FWER/FDR procedures.
#'
#' @param X Numeric design matrix (\code{n x p}).
#' @param y Numeric response vector (length \code{n}).
#' @param sigma Known noise standard deviation.
#' @param cfg A configuration list produced by \code{\link{SSIConfig}}.
#'
#' @return A list with components:
#' \describe{
#'   \item{pvals_final}{Length-\code{p} vector of aggregated SSI p-values.}
#'   \item{pvals_runs}{Matrix of within-subsample aggregated p-values (\code{B x p}).}
#' }
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' n <- 100; p <- 30
#' X <- matrix(rnorm(n*p), n, p)
#' beta <- c(rep(1, 3), rep(0, p-3))
#' sigma <- 1
#' y <- X %*% beta + rnorm(n, sd = sigma)
#'
#' cfg <- SSIConfig(B = 10, n_lams = 10, seed = 123)
#' fit <- ssi_fit(X, y, sigma = sigma, cfg = cfg)
#' head(fit$pvals_final)
#' }
#'
#' @export
ssi_fit <- function(X, y, sigma, cfg = SSIConfig()) {
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("X must be numeric.")
  y <- as.numeric(y)
  n <- nrow(X)
  p <- ncol(X)
  if (length(y) != n) stop("Length of y must equal nrow(X).")
  if (!is.finite(sigma) || sigma <= 0) stop("sigma must be positive and finite.")

  m <- floor(n * cfg$subsample_fraction)
  if (m < 5) stop("Subsample size is too small; increase subsample_fraction or n.")

  set.seed(cfg$seed)

  pvals_runs <- matrix(1, nrow = cfg$B, ncol = p)

  for (b in seq_len(cfg$B)) {
    idx <- sample.int(n, size = m, replace = FALSE)
    Xb <- X[idx, , drop = FALSE]
    yb <- y[idx]

    # lam_max for objective 0.5||y - Xb||^2 + lam ||b||_1 equals max |X^T y|
    lam_max <- max(abs(crossprod(Xb, yb)))
    lams <- exp(seq(log(lam_max), log(lam_max * cfg$lam_min_ratio), length.out = cfg$n_lams))

    fit <- glmnet::glmnet(
      x = Xb, y = yb,
      alpha = 1,
      lambda = lams / m,
      intercept = FALSE,
      standardize = FALSE,
      thresh = cfg$lasso_thresh,
      maxit = cfg$lasso_maxit
    )

    beta_mat <- as.matrix(stats::coef(fit))[-1, , drop = FALSE]

    pvals_lams <- matrix(1, nrow = cfg$n_lams, ncol = p)
    for (li in seq_len(cfg$n_lams)) {
      out <- lasso_selective_pvalues(
        Xb, yb, lam = lams[li], sigma = sigma,
        beta_hat = beta_mat[, li], active_thresh = cfg$active_thresh
      )
      pvals_lams[li, ] <- out$pvals
    }

    # Dependence-robust aggregation over lambdas
    pvals_runs[b, ] <- combine_pvalues_min_bonferroni(pvals_lams, cfg$n_lams)
  }

  # Aggregate over subsamples
  if (cfg$combine_over_B == "bonferroni") {
    pvals_final <- combine_pvalues_min_bonferroni(pvals_runs, cfg$B)
  } else if (cfg$combine_over_B == "cauchy") {
    pvals_final <- combine_pvalues_cauchy(pvals_runs)
  } else if (cfg$combine_over_B == "fisher") {
    pvals_final <- combine_pvalues_fisher(pvals_runs)
  } else {
    stop(sprintf("Unknown combine_over_B = %s", cfg$combine_over_B))
  }

  list(pvals_final = pvals_final, pvals_runs = pvals_runs)
}

#' Multiplicity adjustment across features
#'
#' Convenience wrapper around \code{stats::p.adjust} returning both adjusted p-values and a
#' rejection indicator.
#'
#' Supported methods:
#' \itemize{
#' \item \code{"holm"}: Holm step-down FWER control.
#' \item \code{"bonferroni"}: Bonferroni FWER control.
#' \item \code{"bh"}: Benjamini--Hochberg FDR control (under independence / PRDS conditions).
#' \item \code{"by"}: Benjamini--Yekutieli FDR control (arbitrary dependence; conservative).
#' }
#'
#' @param pvals Numeric vector of p-values.
#' @param method One of \code{"holm"}, \code{"bonferroni"}, \code{"bh"}, \code{"by"}.
#' @param alpha Significance level / target FDR level.
#'
#' @return A list with \code{reject} (logical vector) and \code{p_adj} (adjusted p-values).
#'
#' @examples
#' p <- runif(10)
#' multiplicity_adjust(p, method = "holm", alpha = 0.05)
#'
#' @export
multiplicity_adjust <- function(pvals, method = "holm", alpha = 0.1) {
  pvals <- as.numeric(pvals)
  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) stop("alpha must be in (0,1).")

  method_map <- list(
    holm = "holm",
    bonferroni = "bonferroni",
    bh = "BH",
    by = "BY"
  )
  if (!method %in% names(method_map)) stop(sprintf("Unknown method: %s", method))

  p_adj <- stats::p.adjust(pvals, method = method_map[[method]])
  reject <- (p_adj <= alpha)
  list(reject = reject, p_adj = p_adj)
}
