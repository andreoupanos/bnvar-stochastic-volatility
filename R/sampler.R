# ----------------------------------------------------------------------------
# Gibbs sampler for the Bayesian VAR, with Metropolis updates for the SV paths
# ----------------------------------------------------------------------------

# Find the entries of Qblocks that form Q_like in the coefficient order used by vec(B).
# Compute these positions once for each pair (d, k) and reuse them on later calls.
.KRONIDX <- new.env(parent = emptyenv())
kron_gather_index <- function(d, k) {
  key <- paste0(d, "_", k)
  if (!is.null(.KRONIDX[[key]])) return(.KRONIDX[[key]])
  dk <- d * k
  i1 <- rep.int(seq_len(dk), dk); i2 <- rep(seq_len(dk), each = dk)
  r  <- ((i1 - 1L) %% d) + 1L; k1 <- ((i1 - 1L) %/% d) + 1L
  s  <- ((i2 - 1L) %% d) + 1L; k2 <- ((i2 - 1L) %/% d) + 1L
  idx <- (k1 + (k2 - 1L) * k) + ((r + (s - 1L) * d) - 1L) * (k * k)
  .KRONIDX[[key]] <- idx
  idx
}

# Compute the likelihood contributions Q_like and c used in the Gaussian update for vec(B).
# Lam[j, t] is the innovation variance for equation j at time t.
# For each equation j, weight the regressor cross-products by 1/Lam[j, t] at each time t.
# Combine them using row j of A, then arrange the rows and columns of Q_like in vec(B) order.
qlike_c_sv <- function(X, Y, A, Lam) {
  d <- nrow(Lam); k <- ncol(X)
  G <- t(1 / Lam) # T0 x d
  Mmat <- matrix(0, k * k, d)
  Amat <- matrix(0, d * d, d)
  for (j in seq_len(d)) {
    Mmat[, j] <- as.vector(crossprod(X * G[, j], X)) # vec(X' diag(g_j) X)
    Amat[, j] <- as.vector(tcrossprod(A[j, ])) # vec(a_j a_j')
  }
  Qblocks <- Mmat %*% t(Amat) # k^2 x d^2
  Q <- matrix(Qblocks[kron_gather_index(d, k)], d * k, d * k)

  U <- Y %*% t(A) # rows (A y_t)'
  Z <- (U * G) %*% A # rows (Sigma_t^{-1} y_t)'
  list(Q = sym(Q), c = as.vector(crossprod(Z, X)))
}

# Compute Q_like and c for the VAR coefficient update when Sigma is constant over time.
qlike_c_homosk <- function(X, Y, Sigma_inv) {
  list(Q = sym(kronecker(crossprod(X), Sigma_inv)),
       c = as.vector(Sigma_inv %*% crossprod(Y, X)))
}

# Draw one of the seven Kim-Shephard-Chib mixture components for each series and time.
# Given the current log volatilities, the component labels are drawn independently.
# lograw is T0 x d and contains log(u^2 + offset). Hcur is d x T0.
sample_ksc_states <- function(lograw, Hcur) {
  d <- nrow(Hcur); T0 <- ncol(Hcur)
  resid <- t(lograw) - Hcur # d x T0
  best  <- matrix(-Inf, d, T0); s <- matrix(1L, d, T0)
  for (i in seq_len(7L)) {
    lp <- log(KSC$q[i]) - 0.5 * log(KSC$v2[i]) -
      0.5 * (resid - KSC$m[i])^2 / KSC$v2[i]
    # Gumbel-max sampling: add independent Gumbel noise to each log weight and keep the largest.
    g <- lp - log(-log(runif(d * T0)))
    upd <- g > best
    best[upd] <- g[upd]; s[upd] <- i
  }
  s
}

# Draw a joint log-volatility path for the global proposal by forward filtering and backward sampling.
# Ystar[, t] contains the mixture-adjusted observations, with variances Vmat[, t].
# The state follows a random walk with innovation covariance Q and initial state h_p ~ N(m0, C0).
# The returned matrix has d rows and T0 + 1 columns. Its first column is the draw of h_p.
ffbs_h <- function(Ystar, Vmat, Q, m0, C0) {
  d <- nrow(Ystar); T0 <- ncol(Ystar)
  m <- matrix(0, d, T0 + 1L)
  Cl <- vector("list", T0 + 1L)
  Rl <- vector("list", T0 + 1L)
  m[, 1] <- m0; Cl[[1]] <- sym(C0)

  # Forward pass: update the filtered state mean and covariance at each observation.
  for (t in seq_len(T0)) {
    R <- sym(Cl[[t]] + Q); Rl[[t + 1L]] <- R
    F <- R; diag(F) <- diag(F) + Vmat[, t]
    K <- t(solve(F, R)) # R F^{-1}, both symmetric
    m[, t + 1L] <- m[, t] + as.vector(K %*% (Ystar[, t] - m[, t]))
    Cl[[t + 1L]] <- sym(R - K %*% R)
  }

  # Backward pass: draw the final state, then draw each earlier state conditional on the next.
  H <- matrix(0, d, T0 + 1L)
  H[, T0 + 1L] <- rmvn(m[, T0 + 1L], Cl[[T0 + 1L]])
  
  for (t in T0:1) {
    J <- t(solve(Rl[[t + 1L]], Cl[[t]])) # C_t (C_t + Q)^{-1}
    mu <- m[, t] + as.vector(J %*% (H[, t + 1L] - m[, t]))
    H[, t] <- rmvn(mu, sym(Cl[[t]] - J %*% Cl[[t]]))
  }
  H
}

# Gaussian log likelihood of the structural residuals u, up to a constant independent of H.
# Rows of u index time. The first column of H is the initial state h_p, before the first observation.
sv_loglik_exact <- function(H, u) {
  h <- H[, -1L, drop = FALSE]
  if (!identical(dim(h), rev(dim(u))) || any(!is.finite(H)) ||
      any(!is.finite(u))) stop("Invalid H/u in SV likelihood")
  # Compute u^2 * exp(-h) using logs. A zero residual contributes zero to this term.
  quadratic <- exp(2 * log(abs(t(u))) - h)
  -0.5 * sum(h + quadratic)
}

# For each observation, sum the seven weighted mixture densities before taking the log.
# The Metropolis correction uses this marginal log likelihood for both the current and proposed paths.
ksc_loglik <- function(H, lograw) {
  x <- as.vector(t(lograw) - H[, -1L, drop = FALSE])
  lp <- vapply(seq_along(KSC$q), function(i)
    log(KSC$q[i]) + dnorm(x, KSC$m[i], sqrt(KSC$v2[i]), log = TRUE),
    numeric(length(x)))
  lp <- matrix(lp, nrow = length(x), ncol = length(KSC$q))
  top <- apply(lp, 1L, max)
  if (any(!is.finite(top))) return(-Inf)
  sum(top + log(rowSums(exp(lp - top))))
}

# Compute log(u^2 + offset) for the mixture proposal, using logs to avoid overflow.
# A positive offset also gives a finite value when a residual is zero.
sv_lograw <- function(u, offset) {
  if (length(offset) != 1L || !is.finite(offset) || offset < 0)
    stop("offset must be a finite nonnegative proposal tuning value")
  a <- 2 * log(abs(u))
  if (offset == 0) {
    if (any(!is.finite(a))) stop("Zero residual requires a positive proposal offset")
    return(a)
  }
  b <- log(offset); top <- pmax(a, b)
  top + log(exp(a - top) + exp(b - top))
}

# Global volatility update: draw mixture labels, then propose the full path by FFBS.
# For each path, the correction is the exact log likelihood minus the mixture log likelihood.
# The difference between the proposed and current corrections determines whether
# to accept the entire path, including its initial state.
update_h_ksc_mh <- function(H, u, Q, m0, C0, offset) {
  d <- nrow(H); T0 <- nrow(u)
  lograw <- sv_lograw(u, offset)
  s <- sample_ksc_states(lograw, H[, -1L, drop = FALSE])
  Ystar <- t(lograw) - matrix(KSC$m[s], d, T0)
  Vmat <- matrix(KSC$v2[s], d, T0)
  proposal <- ffbs_h(Ystar, Vmat, Q, m0, C0)
  old <- sv_loglik_exact(H, u) - ksc_loglik(H, lograw)
  new <- sv_loglik_exact(proposal, u) - ksc_loglik(proposal, lograw)
  if (!is.finite(old) || is.na(new) || new == Inf)
    stop("Nonfinite MH correction: inspect state and numerical scale")
  log_alpha <- min(0, new - old)
  accepted <- log(runif(1L)) < log_alpha
  list(H = if (accepted) proposal else H,
       accepted = accepted, log_alpha = log_alpha)
}

# Check the VAR design, prior matrices, sampler settings, and initial values.
validate_sampler_inputs <- function(Y, X, L_B, L_h, p, W_A, hyper,
                                    N, burn, thin, use_sv, init) {
  d <- ncol(Y); T0 <- nrow(Y)
  if (!is.matrix(Y) || !is.matrix(X) || is.null(d) || d < 1L ||
      T0 < 1L || nrow(X) != T0 || any(!is.finite(Y)) || any(!is.finite(X)))
    stop("X and Y must be finite matrices with equal positive row counts")
  if (length(p) != 1L || !is.finite(p) || p < 1 || p != as.integer(p) ||
      ncol(X) != 1L + d*p || any(X[, 1L] != 1))
    stop("Require p >= 1, k = 1 + d*p, and an intercept column of ones")
  for (L in list(L_B, L_h)) {
    if (!is.matrix(L) || !identical(dim(L), c(d,d)) ||
        any(!is.finite(L)) || max(abs(L - t(L))) > 1e-10)
      stop("Prior precisions must be finite symmetric d x d matrices")
    chol(L) # check positive definiteness
  }
  for (v in c("kappa","a_tau","b_tau","a_h","b_h","alpha_A","s_h0_2"))
    if (length(hyper[[v]]) != 1L || !is.finite(hyper[[v]]) || hyper[[v]] <= 0)
      stop("Invalid positive hyperparameter: ", v)
  for (v in c("beta_A","offset"))
    if (length(hyper[[v]]) != 1L || !is.finite(hyper[[v]]) || hyper[[v]] < 0)
      stop("Invalid nonnegative hyperparameter: ", v)
  if (length(hyper$mu_h0) != 1L || !is.finite(hyper$mu_h0) ||
      length(hyper$nu0_add) != 1L || !is.finite(hyper$nu0_add) || hyper$nu0_add <= -1)
    stop("Invalid initial-state mean or inverse-Wishart degrees of freedom")
  if (!is.null(W_A) && (!is.matrix(W_A) || !identical(dim(W_A), c(d,d)) ||
      any(!is.finite(W_A)) || any(W_A < 0))) stop("Invalid A-prior adjacency")
  z <- c(N, burn, thin)
  if (length(z) != 3L || any(!is.finite(z)) || any(z != floor(z)) ||
      N < 1L || burn < 0L || burn >= N || thin < 1L)
    stop("Require integer N > burn >= 0 and thin >= 1")
  if (!is.logical(use_sv) || length(use_sv) != 1L || is.na(use_sv)) stop("Invalid use_sv")
  if (!is.null(init)) {
    for (v in c("tau","tau_h")) if (!is.null(init[[v]]) &&
        (length(init[[v]]) != 1L || !is.finite(init[[v]]) || init[[v]] <= 0))
      stop("Invalid initial ", v)
    dims <- list(B=c(d,ncol(X)), A=c(d,d), H=c(d,T0+1L), Sigma=c(d,d))
    for (v in names(dims)) if (!is.null(init[[v]]) &&
        (!is.matrix(init[[v]]) || !identical(dim(init[[v]]), dims[[v]]) ||
         any(!is.finite(init[[v]])))) stop("Invalid initial ", v)
    if (!is.null(init$A) && (any(diag(init$A) != 1) || any(init$A[upper.tri(init$A)] != 0)))
      stop("Initial A must be unit lower triangular")
    if (!is.null(init$Sigma)) {
      if (max(abs(init$Sigma-t(init$Sigma))) > 1e-10) stop("Initial Sigma must be symmetric")
      chol(init$Sigma)
    }
  }
  invisible(TRUE)
}

# Fit a Bayesian VAR(p) with stochastic volatility or a constant innovation covariance.
# Y has one row per observation and one column per series. X has the same rows,
# with an intercept in column 1 followed by the d*p lagged regressors.
# L_B sets the prior precision for each column of lag coefficients, scaled by tau.
# L_h sets the precision of the log-volatility increments, scaled by tau_h.
# W_A supplies weights for the prior variances of the free entries of A.
# With W_A = NULL, these entries have common prior variance alpha_A.
# With use_sv = FALSE, Sigma has an inverse-Wishart prior.
# For SV, "global" updates all paths jointly and "node" updates one series at a time.
# "node_scale" adds a joint scale update for H and tau_h after the node updates.
gibbs_bnvar_sv <- function(Y, X, L_B, L_h, p,
                           W_A = NULL,
                           use_sv = TRUE,
                           hyper = HYPER,
                           N = MCMC$N, burn = MCMC$burn, thin = MCMC$thin,
                           store_H = TRUE,
                           init = NULL,
                           verbose_every = 0L,
                           sv_method = c("node_scale", "node", "global")) {
  sv_method <- match.arg(sv_method)

  validate_sampler_inputs(Y, X, L_B, L_h, p, W_A, hyper, N, burn, thin, use_sv, init)
  T0 <- nrow(Y); d <- ncol(Y); k <- ncol(X); dp <- k - 1L
  stopifnot(dp == d * p)

  # precompute the prior matrices used at every iteration
  Q_prior_fixed <- matrix(0, d * k, d * k)
  Q_prior_fixed[1:d, 1:d] <- hyper$kappa * diag(d)
  KronLB <- kronecker(diag(dp), L_B) # multiplied by tau each sweep
  L_h_inv <- chol2inv(chol_safe(L_h))
  nu0 <- d + hyper$nu0_add
  S0  <- diag(d)

  # build the prior precision for the free entries in each row of A
  OmA_inv <- vector("list", d)
  if (d >= 2L) for (j in 2:d) {
    w <- if (is.null(W_A)) rep(0, j - 1) else W_A[j, 1:(j - 1)]
    OmA_inv[[j]] <- diag(1 / (hyper$alpha_A + hyper$beta_A * w), j - 1)
  }

  # set default starting values, then apply any values supplied in init
  ols <- try(solve(crossprod(X) + 1e-6 * diag(k), crossprod(X, Y)), silent = TRUE)
  B <- if (inherits(ols, "try-error")) matrix(0, d, k) else t(ols)
  E <- Y - X %*% t(B)
  Sigma <- sym(crossprod(E) / max(1, T0 - k) + 1e-6 * diag(d))
  A <- diag(d)
  tau <- 1; tau_h <- 10
  Hmat <- matrix(log(pmax(diag(Sigma), 1e-6)), d, T0 + 1L)
  if (!is.null(init)) {
    if (!is.null(init$B))     B     <- init$B
    if (!is.null(init$tau))   tau   <- init$tau
    if (!is.null(init$tau_h)) tau_h <- init$tau_h
    if (!is.null(init$H))     Hmat  <- init$H
    if (!is.null(init$A))     A     <- init$A
    if (!is.null(init$Sigma)) Sigma <- init$Sigma
  }

  # select the iterations to retain after burn-in and allocate storage for the draws
  keep <- seq(burn + 1L, N, by = thin); nk <- length(keep); ik <- 0L
  keep_flag <- logical(N); keep_flag[keep] <- TRUE
  B_dr <- array(NA_real_, c(d, k, nk))
  A_dr <- array(NA_real_, c(d, d, nk))
  tau_dr <- numeric(nk); tauh_dr <- rep(NA_real_, nk)
  H_dr <- if (store_H && use_sv) array(NA_real_, c(d, T0 + 1L, nk)) else NULL
  Sig_dr <- if (!use_sv) array(NA_real_, c(d, d, nk)) else NULL
  H_sum <- matrix(0, d, T0 + 1L); H_sum2 <- matrix(0, d, T0 + 1L)

  h_accept <- if (use_sv) matrix(FALSE,N,if(sv_method=="global")1L else d) else NULL
  scale_evals <- integer(N)
  elapsed_start <- proc.time()[3]
  h_log_alpha <- if (use_sv) matrix(0,N,if(sv_method=="global")1L else d) else NULL
  for (n in seq_len(N)) {

    # Step 1. Draw the VAR coefficients B from their Gaussian full conditional
    if (use_sv) {
      Lam <- exp(Hmat[, -1, drop = FALSE]) # d x T0
      qc <- qlike_c_sv(X, Y, A, Lam)
    } else {
      qc <- qlike_c_homosk(X, Y, chol2inv(chol_safe(Sigma)))
    }
    Qp <- qc$Q + Q_prior_fixed
    Qp[(d + 1L):(d * k), (d + 1L):(d * k)] <-
      Qp[(d + 1L):(d * k), (d + 1L):(d * k)] + tau * KronLB
    b <- rmvn_prec(qc$c, sym(Qp))
    B <- matrix(b, d, k)
    E <- Y - X %*% t(B) # T0 x d

    if (use_sv) {
      # Step 2. Draw the free entries of A one row at a time, weighting by inverse variance
      Lam <- exp(Hmat[, -1, drop = FALSE])
      if (d >= 2L) for (j in 2:d) {
        Xj <- E[, 1:(j - 1), drop = FALSE]
        yj <- -E[, j]
        wj <- 1 / Lam[j, ]
        Pj <- crossprod(Xj * wj, Xj) + OmA_inv[[j]]
        rj <- crossprod(Xj, wj * yj)
        A[j, 1:(j - 1)] <- rmvn_prec(as.vector(rj), sym(Pj))
      }

      # Step 3. Form the structural residuals and update the log-volatility paths by Metropolis-Hastings
      Etil <- E %*% t(A)
      hu <- if(sv_method=="global") update_h_ksc_mh(Hmat,Etil,L_h_inv/tau_h,
        rep(hyper$mu_h0,d),diag(hyper$s_h0_2,d),hyper$offset) else
        update_h_nodes(Hmat,Etil,L_h,tau_h,hyper$mu_h0,hyper$s_h0_2,hyper$offset)
      Hmat <- hu$H
      h_accept[n,] <- hu$accepted; h_log_alpha[n,] <- hu$log_alpha

      # Step 4: Draw tau_h using the log-volatility increments and their precision matrix L_h
      dH <- Hmat[, -1, drop = FALSE] - Hmat[, -(T0 + 1L), drop = FALSE]
      SS_h <- sum(dH * (L_h %*% dH))
      tau_h <- rgamma(1, hyper$a_h + T0 * d / 2, hyper$b_h + 0.5 * SS_h)
      
      # for node_scale, jointly update the volatility paths and their innovation precision
      if(sv_method=="node_scale") {
        sc <- update_scale(Hmat,tau_h,Etil,hyper$a_h,hyper$b_h)
        Hmat <- sc$H; tau_h <- sc$tau_h; scale_evals[n] <- sc$evaluations
      }
    } else {
      # in the constant-covariance model, draw Sigma from its inverse-Wishart full conditional
      Sigma <- riwish(nu0 + T0, S0 + crossprod(E))
    }

    # Step 5: Draw the lag-coefficient precision tau. The intercept has its own prior.
    Bt <- B[, -1, drop = FALSE]
    SS_B <- sum(Bt * (L_B %*% Bt))
    tau <- rgamma(1, hyper$a_tau + d^2 * p / 2, hyper$b_tau + 0.5 * SS_B)

    # save the retained draw and accumulate posterior moments of H when using SV
    if (keep_flag[n]) {
      ik <- ik + 1L
      B_dr[, , ik] <- B; A_dr[, , ik] <- A
      tau_dr[ik] <- tau
      if (use_sv) {
        tauh_dr[ik] <- tau_h
        H_sum <- H_sum + Hmat; H_sum2 <- H_sum2 + Hmat^2
        if (store_H) H_dr[, , ik] <- Hmat
      } else {
        Sig_dr[, , ik] <- Sigma
      }
    }
    if (verbose_every > 0L && n %% verbose_every == 0L)
      cat("    iter", n, "/", N, "\n")
  }

  # return retained draws, posterior summaries, the final chain state, and sampler diagnostics
  list(B = B_dr, A = A_dr, tau = tau_dr, tau_h = tauh_dr,
       H = H_dr, Sigma = Sig_dr,
       H_mean = if (use_sv) H_sum / nk else NULL,
       H_sd   = if (use_sv) sqrt(pmax(0, H_sum2 / nk - (H_sum / nk)^2)) else NULL,
       B_mean = apply(B_dr, c(1, 2), mean),
       n_keep = nk, use_sv = use_sv,
       sv_algorithm = if(use_sv) paste0("block_review_",sv_method) else "homosk_gibbs",
       method=sv_method, elapsed_sampling=unname(proc.time()[3]-elapsed_start),
       final_state=list(B=B,A=A,H=Hmat,tau=tau,tau_h=tau_h,Sigma=Sigma),
       scale_evaluations=scale_evals,
       h_mh = if (use_sv) list(accepted = h_accept, log_alpha = h_log_alpha,
         acceptance_all = mean(h_accept),
         acceptance_post_burn = mean(h_accept[seq.int(burn + 1L, N),,drop=FALSE])) else NULL)
}