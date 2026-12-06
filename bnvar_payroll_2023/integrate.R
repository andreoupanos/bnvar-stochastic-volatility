# ----------------------------------------------------------------------------
# Predictive density for one posterior draw of the stochastic-volatility model
# ----------------------------------------------------------------------------

# Given the last log volatilities and the realized forecast residual, we integrate
# over next month's log-volatility increment. The file fit.R combines the resulting
# densities across posterior draws to obtain the monthly forecast score.

# compute log(mean(exp(x))) after subtracting the largest value for numerical stability
logmean <- function(x) {
  m <- max(x)
  if (m == -Inf) return(-Inf)
  m + log(mean(exp(x-m)))
}

## Importance sampling for one posterior draw
# h is the final training-month log-volatility vector, u is the structural forecast residual,
# and P is the precision of the next log-volatility increment.
# Return one log predictive density estimate per batch.
log_integrals <- function(h, u, P, n_inner=128L, batches=4L) {
  d <- length(u)
  q <- 2*log(abs(u))-h
  v <- numeric(d)
  # Find the increment that maximizes the integrand. energy is its negative log
  # up to a constant, so a Newton step moves toward the minimum of energy.
  energy <- function(a) (sum(a)+sum(exp(q-a))+sum(a*(P%*%a)))/2
  converged <- FALSE
  for (k in seq_len(120L)) {
    w <- exp(q-v)/2
    grad <- drop(P%*%v) + .5 - w
    H <- P + diag(w,d)
    U <- chol(H)
    step <- backsolve(U,forwardsolve(t(U),grad))
    decrement <- sum(grad*step)
    if (decrement < 1e-12) {
      converged <- TRUE
      break
    }
    # shorten the Newton step until it gives a sufficient decrease in energy
    a <- 1
    old <- energy(v)
    while (energy(v-a*step) > old - .01*a*decrement) {
      a <- a/2
      if (a < 1e-10) stop("Mode line search stalled")
    }
    v <- v-a*step
  }
  if (!converged) stop("Future-volatility mode failed to converge")
  
  # Draw increments from a multivariate t proposal centered at the mode.
  # Its scale matrix is the inverse Hessian of energy at the mode.
  n <- n_inner*batches
  nu <- 8
  z <- sweep(matrix(rnorm(d*n),d,n),2,sqrt(rchisq(n,nu)/nu),"/")
  values <- v + backsolve(U,z)
  
  # For each proposed increment, compute the log importance weight:
  # log transition density + log residual density - log proposal density.
  prior <- sum(log(diag(chol(P)))) - .5*d*log(2*pi) -
    .5*colSums(values*(P%*%values))
  obs <- -.5*(d*log(2*pi) + sum(h) + colSums(values) + colSums(exp(q-values)))
  proposal <- lgamma((nu+d)/2)-lgamma(nu/2)-d/2*log(nu*pi) +
    sum(log(diag(U))) - (nu+d)/2*log1p(colSums(z*z)/nu)
  lw <- matrix(prior+obs-proposal,n_inner,batches)
  stopifnot(!anyNA(lw))
  apply(lw,2,logmean)
}

## Numerical check for diagonal precision
# With diagonal precision, the integral factors into one-dimensional integrals.
# Evaluate each by adaptive quadrature and add their logs.
quad_diag <- function(h,u,prec) {
  total <- 0
  for (i in seq_along(u)) {
    q <- 2*log(abs(u[i]))-h[i]
    p <- prec[i]
    grad <- function(x) p*x+.5-.5*exp(q-x)
    mode <- uniroot(grad,c(-1/p-1,max(1,q+1)),tol=1e-10)$root
    kernel <- function(x) -.5*(x + exp(q-x) + p*x^2)
    # center at the mode and scale by the local width to integrate small densities reliably
    base <- kernel(mode)
    width <- 1/sqrt(p + exp(q-mode)/2)
    area <- integrate(function(z) exp(kernel(mode+z*width)-base),-Inf,Inf,
                      rel.tol=1e-9)$value
    total <- total + .5*log(p) - log(2*pi) - .5*h[i] + base + log(width*area)
  }
  total
}

## Check the importance sampler against numerical reference values 
audit_selftest <- function() {
  set.seed(19612)
  # Diagonal precision: compare with quadrature for moderate, large, and zero residual entries
  for (u in list(c(.5,-1), c(-32,-75), c(0,.1))) {
    h <- c(.1,-.4)
    P <- diag(c(12,18))
    x <- log_integrals(h,u,P,16384L,4L)
    stopifnot(abs(logmean(x)-quad_diag(h,u,diag(P))) < .015)
  }
  # Correlated increments: transform a two-dimensional standard normal grid
  # to the required covariance and use it to integrate the residual density.
  g <- seq(-8,8,by=.04)
  z <- as.matrix(expand.grid(g,g))
  P <- matrix(c(4,-1.8,-1.8,3),2,2)
  v <- backsolve(chol(P),t(z))
  u <- c(-2,.5)
  integrand <- dnorm(z[,1])*dnorm(z[,2])*dnorm(u[1],sd=exp(v[1,]/2))*
               dnorm(u[2],sd=exp(v[2,]/2))
  ref <- log(sum(integrand)*.04^2)
  stopifnot(abs(logmean(log_integrals(c(0,0),u,P,16384L,4L))-ref)<.015)
}