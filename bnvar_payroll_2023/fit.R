# ------------------------------------------------------------------------------------
# Fit one payroll model for one target month and compute its joint log score per state
# ------------------------------------------------------------------------------------

args <- commandArgs(TRUE)
out <- args[1]
target <- args[2]
model <- args[3]
smoke <- length(args)>3 && args[4]=="test"
pkg <- "bnvar_payroll_2023"
source(file.path(pkg,"integrate.R"))
for (path in c("R/numerics.R","R/volatility_blocks.R","R/sampler.R")) source(path)

# border network and model specification 
states <- strsplit("IL IN IA KS MI MN MO NE ND OH SD WI"," ")[[1L]]
# The optional fifth argument selects the state order for the sensitivity exercise.
# The same labels index the graph, training columns and first-release observations.
if (length(args) >= 5L) {
  orders <- read.csv("reference/payroll_orders.csv", stringsAsFactors=FALSE)
  selected <- orders$states[orders$order == args[5L]]
  stopifnot(length(selected) == 1L)
  permuted <- strsplit(selected, " ", fixed=TRUE)[[1L]]
  stopifnot(identical(sort(permuted), sort(states)))
  states <- permuted
}
d <- length(states)
edges <- read.csv(file.path(pkg,"borders.csv"))
W <- matrix(0,d,d,dimnames=list(states,states))
W[cbind(match(edges$from,states),match(edges$to,states))] <- 1
W <- W + t(W)
stopifnot(all(W %in% 0:1),all(diag(W)==0),sum(W)==2*nrow(edges))

# regularize the border Laplacian and scale it so the diagonal of its inverse averages to one
K <- diag(rowSums(W)+.2)-W
K <- mean(diag(solve(K))) * K
# at a common tau_h, diagonal_h matches each network innovation variance
# and sets the cross-state innovation covariances to zero
Lh <- switch(
  model,
  constant   = diag(d),
  ridge_SV   = diag(d),
  network_h  = K,
  diagonal_h = diag(1 / diag(solve(K)))
)
prior <- list(kappa=1,a_tau=2,b_tau=.04,a_h=2,b_h=.02,
              alpha_A=.25,beta_A=0,mu_h0=0,s_h0_2=2,nu0_add=2,offset=1e-4)
sv <- model!="constant"

# training data and first-release outcome
src <- if (startsWith(target,"2023-")) file.path(out,"inputs",target) else file.path(pkg,"pilot")
training <- read.csv(file.path(src,"training_growth.csv"))
panel <- training[training$target==target,]
obs <- read.csv(file.path(src,"release_checks.csv"))
obs <- obs[obs$target==target,]
stopifnot(nrow(panel)==181L, length(unique(panel$origin))==1L, nrow(obs)==d,
  all(obs$origin==panel$origin[1]),all(obs$origin<obs$release),
  setequal(obs$state,states), !anyDuplicated(obs$state))
expected <- format(seq(as.Date(paste0(target,"-01")),by="-1 month",length.out=182)[182:2],"%Y-%m")
stopifnot(identical(panel$ref_month,expected))

# Scale each state's growth by its training-window standard deviation.
# Pair consecutive months to form the VAR responses Y and lagged predictors X.
raw <- as.matrix(panel[,states])
scales <- apply(raw,2,sd)
stopifnot(all(is.finite(raw)),all(scales>0))
z <- sweep(raw,2,scales,"/")
Y <- z[-1,,drop=FALSE]
X <- cbind(1,z[-nrow(z),,drop=FALSE])
# x contains the predictors available at the forecast origin.
# actual contains the growth rates published in the next release, on the same scale.
x <- c(1,z[nrow(z),])
actual <- obs$target_100log[match(states,obs$state)]/scales
stopifnot(all(is.finite(actual)))

## Posterior sampling and forecast scoring
# assign a reproducible seed to each month, model, and chain
id <- match(target,c(sprintf("2023-%02d",1:12),"2009-04","2020-04","2024-02"))*10+
      match(model,c("ridge_SV","network_h","diagonal_h","constant"))
chain <- function(ch) {
  set.seed(2900000L+id*10L+ch)
  offset <- c(-1.5,-.5,.5,1.5)[ch]
  init <- list(B=matrix(rnorm(d*ncol(X),sd=.08),d,ncol(X)), H=matrix(offset,d,nrow(Y)+1L),
               tau=exp(3+offset),tau_h=exp(4+offset),Sigma=diag(exp(offset),d))
  f <- gibbs_bnvar_sv(
    Y, X, diag(d), Lh, 1L,
    use_sv = sv,
    hyper = prior,
    init = init,
    N = if (smoke) 16L else 24000L,
    burn = if (smoke) 4L else 4000L,
    thin = 4L,
    store_H = sv,
    sv_method = "node_scale"
  )
  n <- length(f$tau)
  pars <- cbind(tau=f$tau,t(matrix(f$B,ncol=n)))
  scores <- matrix(NA_real_,n,4)
  if (sv) {
    # for each posterior draw, start from the final training-month log volatilities
    # and integrate over the next month's volatility innovation
    H <- matrix(f$H[,dim(f$H)[2],,drop=FALSE],d,n)
    pars <- cbind(pars,tau_h=f$tau_h,t(H),t(matrix(f$A,ncol=n)[lower.tri(diag(d)),,drop=FALSE]))
    for (j in seq_len(n)) {
      u <- drop(f$A[,,j] %*% (actual - f$B[,,j]%*%x))
      scores[j,] <- log_integrals(H[,j],u,f$tau_h[j]*Lh)
    }
  } else {
    pars <- cbind(pars,t(matrix(f$Sigma,ncol=n)[lower.tri(diag(d),diag=TRUE),,drop=FALSE]))
    # For each draw of B, integrate out the constant covariance Sigma analytically.
    # This gives a multivariate t forecast density at the released outcome.
    df <- nrow(Y)+prior$nu0_add+1
    for (j in seq_len(n)) {
      B <- f$B[,,j]
      U <- chol(diag(d)+crossprod(Y-X%*%t(B)))
      v <- forwardsolve(t(U),actual-drop(B%*%x))
      scores[j,] <- lgamma((df+d)/2)-lgamma(df/2)-d/2*log(pi)-
                    sum(log(diag(U)))-(df+d)/2*log1p(sum(v^2))
    }
  }
  # convert log densities from standardized growth back to the original payroll growth units
  scores <- scores-sum(log(scales))
  stopifnot(all(is.finite(scores)),all(is.finite(pars)))
  list(scores=scores,pars=pars)
}

## Combine the four chains and compute the monthly score 
res <- lapply(1:4,chain)

if (!smoke) {
  checkpoint <- file.path(out,"chain_scores")
  dir.create(checkpoint,showWarnings=FALSE)
  path <- file.path(checkpoint,paste0(target,"_",model,".rds"))
  tmp <- tempfile(tmpdir=checkpoint)
  saveRDS(lapply(res,function(z)z$scores),tmp)
  stopifnot(file.rename(tmp,path))
}

scores <- do.call(rbind,lapply(res,'[[','scores'))

# average the predictive densities first, then take the log and divide by the number of states
ls <- logmean(scores)/d

# measure how much individual draws and chains contribute to the score
share <- apply(scores,1,logmean)
share <- exp(share-max(share)); share <- share/sum(share)
ranges <- vapply(res,function(z)logmean(z$scores)/d,numeric(1))
loo <- vapply(1:4,function(i)logmean(do.call(rbind,lapply(res[-i],'[[','scores')))/d,numeric(1))
if (smoke) {
  stopifnot(is.finite(ls));cat("Smoke score:",ls,"\n");quit()
}

## Sampler diagnostics and output 
pars <- simplify2array(lapply(res,'[[','pars'))
diag <- t(vapply(seq_len(dim(pars)[2]),function(i) {
  a <- pars[,i,]
  c(rhat=posterior::rhat(a),bulk=posterior::ess_bulk(a),tail=posterior::ess_tail(a))
},c(rhat=0,bulk=0,tail=0)))
flags <- !is.finite(diag) | cbind(diag[,1]>1.01,diag[,2]<400,diag[,3]<400)
tab <- data.frame(target=target, model=model,score=ls,
  chain_range=diff(range(ranges)),max_leave_one_out=max(abs(loo-ls)),inner_range=diff(range(apply(scores,2,logmean)/d)),
  max_share=max(share),effective_contributors=1/sum(share^2),max_rhat=max(diag[,1]),min_bulk=min(diag[,2]),
  min_tail=min(diag[,3]),n_flags=sum(rowSums(flags)>0))
# flag fits for review and save every score together with its diagnostics
tab$review <- with(tab,n_flags>0 | max_leave_one_out>.02 | chain_range>.05 | inner_range>.01 | effective_contributors<100 | max_share>.05)
f <- file.path(out,"parts",paste0(target,"_",model,".csv"))
tmp <- tempfile(tmpdir=dirname(f))
write.csv(tab,tmp,row.names=FALSE)
stopifnot(file.rename(tmp,f))