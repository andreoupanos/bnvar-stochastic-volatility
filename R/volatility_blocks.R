# ----------------------------------------------------------------------------------------
# Log-volatility updates for the Bayesian VAR.
# Update one series' path at a time, then optionally rescale all paths jointly with tau_h.
# ----------------------------------------------------------------------------------------

# Kalman filter for one log-volatility path. At time t, drift[t] is the expected
# change in the state, q is its innovation variance, and v[t] is the observation variance.
# pred and R are the predicted means and variances. m and C also include the initial state.
scalar_filter <- function(y, v, drift, q, m0, c0) {
  TT <- length(y)
  stopifnot(TT >= 1L, length(v)==TT, length(drift)==TT,
    all(is.finite(c(y,v,drift,q,m0,c0))), all(v>0), q>0, c0>0)
  m <- C <- numeric(TT+1L); pred <- R <- numeric(TT)
  m[1] <- m0; C[1] <- c0
  for(t in seq_len(TT)) {
    pred[t] <- m[t]+drift[t]; R[t] <- C[t]+q
    gain <- R[t]/(R[t]+v[t])
    m[t+1L] <- pred[t]+gain*(y[t]-pred[t])
    C[t+1L] <- R[t]*v[t]/(R[t]+v[t])
  }
  list(m=m,C=C,pred=pred,R=R)
}

# Draw one complete path, including the initial state. Draw the final state from
# its filtered distribution, then work backward conditional on the next sampled state.
scalar_ffbs <- function(y, v, drift, q, m0, c0) {
  f <- scalar_filter(y,v,drift,q,m0,c0); TT <- length(y)
  h <- numeric(TT+1L); z <- rnorm(TT+1L)
  h[TT+1L] <- f$m[TT+1L]+sqrt(f$C[TT+1L])*z[TT+1L]
  for(t in TT:1L) {
    J <- f$C[t]/f$R[t]
    h[t] <- f$m[t]+J*(h[t+1L]-f$pred[t])+sqrt(f$C[t]*q/f$R[t])*z[t]
  }
  h
}

# Given the other series' log-volatility increments, compute the conditional
# mean and variance of the increment for series j at each time t:
# drift[t] = -sum(L[j, -j]*delta_h[-j, t])/L[j, j],  q = 1/(tau_h*L[j, j]).
node_conditional <- function(H,L,tau_h,j) {
  d <- nrow(H); TT <- ncol(H)-1L; other <- setdiff(seq_len(d),j)
  drift <- if(length(other)) -as.vector(L[j,other,drop=FALSE] %*%
    (H[other,-1L,drop=FALSE]-H[other,-(TT+1L),drop=FALSE]))/L[j,j] else rep(0,TT)
  list(drift=drift,q=1/(tau_h*L[j,j]))
}

# For one series' path, return the exact Gaussian log likelihood minus the
# mixture log likelihood. The change in this quantity gives the Metropolis correction.
node_correction <- function(h,u,lograw) {
  sv_loglik_exact(matrix(h,1L),matrix(u,ncol=1L)) -
    ksc_loglik(matrix(h,1L),matrix(lograw,ncol=1L))
}

# Use 2*log(abs(u)) to compute log(u^2) without squaring small residuals.
# For an exactly zero residual, use log(zero_offset) in the mixture proposal.
node_lograw <- function(u,zero_offset) {
  stopifnot(all(is.finite(u)))
  z <- 2*log(abs(u));zero <- u==0
  if(any(zero)) {
    if(length(zero_offset)!=1L||!is.finite(zero_offset)||zero_offset<=0)
      stop("Exact zero residuals require a positive proposal offset")
    z[zero] <- log(zero_offset)
  }
  z
}

# Propose the entire path for series j by scalar FFBS, conditional on the other paths
# and the sampled mixture labels. Accept or reject the proposed path in one step.
update_node_path <- function(H,u,L,tau_h,j,m0,c0,offset) {
  TT <- nrow(u); cp <- node_conditional(H,L,tau_h,j)
  lr <- node_lograw(u[,j],offset)
  states <- as.vector(sample_ksc_states(matrix(lr,ncol=1L),matrix(H[j,-1L],1L)))
  prop <- scalar_ffbs(lr-KSC$m[states],KSC$v2[states],cp$drift,cp$q,m0,c0)
  old <- node_correction(H[j,],u[,j],lr); new <- node_correction(prop,u[,j],lr)
  if(!is.finite(old)||is.na(new)||new==Inf)stop("Invalid node MH correction")
  la <- min(0,new-old); accept <- log(runif(1))<la
  if(accept)H[j,] <- prop
  list(H=H,accepted=accept,log_alpha=la)
}

# Visit the series in order. Each update uses the latest paths, including any
# changes accepted earlier in this sweep.
update_h_nodes <- function(H,u,L,tau_h,m0,c0,offset) {
  d <- nrow(H); accepted <- logical(d); la <- numeric(d)
  # Fixed order; each conditional kernel preserves the joint target.
  # Recompute conditional drifts after every accepted block.
  for(j in seq_len(d)) {
    z <- update_node_path(H,u,L,tau_h,j,m0,c0,offset)
    H <- z$H; accepted[j] <- z$accepted; la[j] <- z$log_alpha
  }
  list(H=H,accepted=accepted,log_alpha=la)
}

# Draw from a scalar density by slice sampling. Expand the initial interval in
# both directions, then shrink it after each rejected proposal.
slice_scalar <- function(x,logf,width=.5,max_evals=10000L) {
  count <- 0L
  f <- function(z) {
    count <<- count+1L
    if(count>max_evals)stop("Slice evaluation guard reached; no result saved for this chunk")
    v <- logf(z)
    if(length(v)!=1L||is.na(v)||v==Inf)stop("Invalid slice log density")
    v
  }
  fx <- f(x); if(!is.finite(fx))stop("Nonfinite current slice density")
  level <- fx-rexp(1); left <- x-runif(1)*width; right <- left+width
  while(f(left)>level)left <- left-width
  while(f(right)>level)right <- right+width
  repeat {
    z <- runif(1,left,right)
    if(f(z)>=level)return(list(x=z,evaluations=count))
    if(z<x)left <- z else right <- z
    if(right<=left)stop("Collapsed slice bracket")
  }
}

# Log density of rho=log(tau_h), holding h0 and V[, t]=sqrt(tau_h)*(H[, t]-h0) fixed.
# The path at a candidate rho is H[, t]=h0+exp(-rho/2)*V[, t].
scale_log_density <- function(rho,V,h0,u,a,b) {
  if(!is.finite(rho))return(-Inf)
  precision <- exp(rho); scale <- exp(-rho/2)
  if(!is.finite(precision)||precision<=0||!is.finite(scale))return(-Inf)
  H <- sweep(V*scale,1L,h0,"+")
  if(any(!is.finite(H)))return(-Inf)
  value <- a*rho-b*precision+sv_loglik_exact(H,u)
  if(is.nan(value))return(-Inf)
  value
}

# Draw a new log precision with h0 and V fixed, then reconstruct the volatility
# paths at the new precision. The initial state stays fixed throughout this update.
update_scale <- function(H,tau_h,u,a,b,width=.5) {
  h0 <- H[,1L]; V <- sweep(H,1L,h0,"-")*sqrt(tau_h)
  z <- slice_scalar(log(tau_h),function(rho)scale_log_density(rho,V,h0,u,a,b),width)
  tau_new <- exp(z$x); H_new <- sweep(V/sqrt(tau_new),1L,h0,"+")
  stopifnot(is.finite(tau_new),tau_new>0,all(is.finite(H_new)))
  list(H=H_new,tau_h=tau_new,evaluations=z$evaluations)
}