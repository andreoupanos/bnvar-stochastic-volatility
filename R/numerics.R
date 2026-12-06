# ---------------------------------------------------------------------------
# Matrix helpers, random draws, and mixture constants used by the VAR sampler
# ---------------------------------------------------------------------------

# symmetrize a matrix
sym <- function(M) (M + t(M))/2

# Check for finite entries, symmetrize M, and compute its upper Cholesky factor
chol_safe <- function(M, ...) {
 if (any(!is.finite(M))) stop("Non-finite matrix")
 chol(sym(M))
}

# Draw a multivariate normal vector with mean mu and covariance S
rmvn <- function(mu, S) {
  R <- chol_safe(S)
  as.vector(mu) + as.vector(crossprod(R, rnorm(length(mu))))
}

# Draw a multivariate normal vector with precision Q using triangular solves
rmvn_prec <- function(mu_rhs, Q, rhs_is_linear_term = TRUE) {
  # By default, mu_rhs is the linear term c, so the mean solves Q %*% mu = c.
  # If rhs_is_linear_term is FALSE, mu_rhs supplies the mean directly.
  R <- chol_safe(Q)
  mu <- if (rhs_is_linear_term) backsolve(R, forwardsolve(t(R), mu_rhs)) else mu_rhs
  as.vector(mu) + as.vector(backsolve(R, rnorm(nrow(Q))))
}

# Draw Sigma from the inverse-Wishart distribution with nu degrees of freedom
# and scale matrix S. For nu>d+1, its mean is S/(nu-d-1).
riwish <- function(nu, S) {
  d <- nrow(S)
  Si <- chol2inv(chol_safe(S))
  W <- matrix(stats::rWishart(1, df = nu, Sigma = sym(Si))[, , 1], d, d)
  sym(chol2inv(chol_safe(W)))
}

# Seven-component normal mixture of Kim, Shephard and Chib for log chi-squared(1) noise.
# q, m, and v2 are the component probabilities, means, and variances used in the SV proposal.
KSC <- list(
  q  = c(0.00730, 0.10556, 0.00002, 0.04395, 0.34001, 0.24566, 0.25750),
  m  = c(-11.40039, -5.24321, -9.83726, 1.50746, -0.65098, 0.52478, -2.35859),
  v2 = c(5.79596, 2.61369, 5.17950, 0.16735, 0.64009, 0.34023, 1.26261)
)
KSC$sd <- sqrt(KSC$v2)
stopifnot(abs(sum(KSC$q) - 1) < 1e-6)