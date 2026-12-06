# -----------------------------------------------------------------------
# Simulation design for the one-step VAR forecast experiment in Section 5
# -----------------------------------------------------------------------

pkg <- "bnvar_simulation_v1"
engine_files <- file.path("R", c("numerics.R", "volatility_blocks.R", "sampler.R"))
study_root <- file.path("outputs", "sim_network_v1")
settings <- list(d = 8L, T0 = 96L, eps = 0.20, increment_var = 0.015, B_norm = 0.90,
                 chains = 4L, N = 6000L, burn = 2000L, thin = 2L, chunk = 1000L, extension = 6000L)
prior <- list(kappa = 1, a_tau = 2, b_tau = 0.04, a_h = 2, b_h = 0.02,
              alpha_A = 0.25, beta_A = 0, mu_h0 = 0, s_h0_2 = 2, nu0_add = 2, offset = 1e-4)
model_names <- c("ridge", "B_only", "h_only", "network", "permuted")
regimes <- c("neither", "B_signal", "h_signal", "both")

# Fit four models to every dataset. When both components follow the graph,
# also fit a fifth model with permuted node labels.
tasks <- function(stage) {
  reps <- switch(stage, pilot = 2L, full = 50L, stop("Unknown stage"))
  grid <- expand.grid(model = model_names, regime = regimes, rep = seq_len(reps),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  grid <- subset(grid, model != "permuted" | regime == "both")
  grid$id <- seq_len(nrow(grid))
  grid
}

# scale the cycle graph precision so each node has unit marginal variance
shape <- function(d, eps) {
  W <- matrix(0, d, d)
  W[cbind(seq_len(d), c(2:d, 1L))] <- 1
  W <- W + t(W)
  L <- diag(rowSums(W) + eps) - W
  K <- mean(diag(solve(L))) * L
  perm <- c(1L,4L,7L,2L,5L,8L,3L,6L)
  stopifnot(d == length(perm), max(abs(diag(solve(K)) - 1)) < 1e-10,
            sum(W * W[perm, perm]) == 0)
  list(graph = K, iso = diag(d), wrong = K[perm, perm])
}

# Generate one dataset per stage, regime, and replication. 
# All models fitted to that dataset share the same observations and forecast targets.
dataset <- function(stage, regime, rep) {
  d <- settings$d; T0 <- settings$T0
  seed <- 10000L + 100000L * match(stage,c("pilot","full")) + 500L * rep + match(regime,regimes)
  set.seed(seed)
  K <- shape(d,settings$eps)
  Cb <- if (regime %in% c("B_signal","both")) solve(K$graph) else K$iso
  Ch <- if (regime %in% c("h_signal","both")) solve(K$graph) else K$iso
  F <- t(chol(Cb)) %*% matrix(rnorm(d*d),d,d)
  F <- settings$B_norm * F / norm(F, "F")
  A <- diag(d); A[cbind(2:d,1:(d-1L))] <- -0.20
  B <- cbind(0,F)
  H <- matrix(0, d, T0+1L); Y <- matrix(0,T0+1L,d)
  increment <- t(chol(settings$increment_var * Ch)) %*% matrix(rnorm(d*T0),d,T0)
  shocks <- matrix(rnorm(d*T0),d,T0)
  for (t in seq_len(T0)) {
    H[,t+1L] <- H[,t] + increment[,t]
    Y[t+1L,] <- F %*% Y[t,] + forwardsolve(A,exp(H[,t+1L]/2)*shocks[,t])
  }
  xnext <- c(1,Y[T0+1L,])
  Ai <- solve(A)
  # the true next-step covariance averages over the next log-volatility increment, 
  # conditional on the final simulated state
  Snext <- Ai %*% diag(exp(H[,T0+1L] + settings$increment_var*diag(Ch)/2)) %*% t(Ai)
  list(Y=Y[-1L,,drop=FALSE], X=cbind(1,Y[-(T0+1L),,drop=FALSE]), K=K,
       B=B,A=A,H=H,xnext=xnext,mu=drop(B %*% xnext),S=Snext,seed=seed)
}

# select the prior precision matrices for the lag coefficients
# and log-volatility increments in each fitted model
shapes_for_fit <- function(model, K) {
  b <- switch(model,ridge="iso",B_only="graph",h_only="iso",network="graph",permuted="wrong")
  h <- switch(model,ridge="iso",B_only="iso",h_only="graph",network="graph",permuted="wrong")
  list(B=K[[b]], h=K[[h]])
}

# compare the fitted one-step mean and covariance with their known values under the data-generating process
fit_loss <- function(B,A,H,tau_h,Lh,dat) {
  d <- nrow(B); last <- ncol(H)
  Ai <- solve(A)
  S <- Ai %*% diag(exp(H[,last]+diag(solve(Lh))/(2*tau_h))) %*% t(Ai)
  # trace(S_hat^-1 S_true) + logdet(S_hat) - logdet(S_true) - d, per series
  gap <- (sum(diag(solve(S,dat$S))) + 2*sum(log(diag(chol(S)))) -
            2*sum(log(diag(chol(dat$S)))) - d)/d
  out <- c(mean_loss=mean((drop(B %*% dat$xnext)-dat$mu)^2),cov_loss=gap,
           lag_rmse=sqrt(mean((B[,-1]-dat$B[,-1])^2)),
           path_rmse=sqrt(mean((H[,-1]-dat$H[,-1])^2)))
  stopifnot(all(is.finite(out)), gap >= -1e-9)
  out["cov_loss"] <- max(0,gap)
  out
}

# record the settings, source-file checksums, and software versions used to verify saved fits
contract <- function() {
  files <- c(engine_files, file.path(pkg,c("design.R","fit.R","report.R")))
  hashes <- tools::md5sum(files)
  stopifnot(!anyNA(hashes))
  list(settings=settings,prior=prior,md5=hashes,R=R.version.string,
       posterior=as.character(utils::packageVersion("posterior")))
}

# write to a temporary file so the final path contains only a complete RDS file
atomic_rds <- function(x,path) {
  tmp <- tempfile(".stage_",tmpdir=dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x,tmp)
  if (!file.rename(tmp,path)) stop("Could not commit ",path)
}

task_dir <- function(stage,id) file.path(study_root,stage,sprintf("task_%04d",id))