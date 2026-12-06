# -------------------------------------------------------------------
# Fit one model to one simulated dataset using the shared VAR sampler
# -------------------------------------------------------------------

source("bnvar_simulation_v1/design.R")
for (file in engine_files) source(file)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# Collect the draws used for convergence diagnostics, with one row per retained iteration.
# Monitor both shrinkage parameters, all coefficients in B, the free entries of A,
# and each series' log volatility at the initial, middle, and final dates.
monitor <- function(f) {
  n <- length(f$tau); d <- nrow(f$A[,,1L])
  pack <- function(a,prefix) {
    x <- t(matrix(a,ncol=n))
    colnames(x) <- paste0(prefix,seq_len(ncol(x)))
    x
  }
  free <- matrix(f$A,nrow=d*d)[as.vector(lower.tri(diag(d))),,drop=FALSE]
  times <- c(1L,1L + settings$T0 %/% 2L,1L + settings$T0)
  cbind(tau=f$tau,tau_h=f$tau_h,pack(f$B,"B"),pack(free,"A"),
        pack(f$H[,times[1],,drop=FALSE],"h0_"),
        pack(f$H[,times[2],,drop=FALSE],"hmid_"),
        pack(f$H[,times[3],,drop=FALSE],"hend_"))
}

# Give the four chains different starting values for log volatility and the two shrinkage parameters.
start_state <- function(ch) {
  d <- settings$d
  shift <- c(-1.5,-0.5,0.5,1.5)[ch]
  list(B=matrix(rnorm(d*(d+1L),sd=.08),d,d+1L), A=diag(d),
       H=matrix(shift,d,settings$T0+1L),tau=exp(3+shift),tau_h=exp(4+shift))
}

# Run one segment of a chain. A new chain gets a seed specific to the dataset,
# model, and chain. A resumed chain restores its saved sampler and random-number states.
chain_segment <- function(dat,L,ch,first,last,prev,job) {
  if (is.null(prev)) {
    set.seed(2000000L + 4L*(10L*dat$seed + match(job$model,model_names)) + ch)
    init <- start_state(ch)
  } else {
    assign(".Random.seed",prev$rng,envir=.GlobalEnv)
    init <- prev$last_state
  }
  started <- proc.time()[["elapsed"]]
  f <- gibbs_bnvar_sv(dat$Y,dat$X,L$B,L$h,p=1L,W_A=NULL,use_sv=TRUE,
                      hyper=prior,N=last-first+1L,burn=0L,thin=settings$thin,
                      store_H=TRUE,init=init,sv_method="node_scale")
  stopifnot(identical(f$sv_algorithm,"block_review_node_scale"))
  out <- list(last=last,last_state=f$final_state,rng=.Random.seed,
              seconds=proc.time()[["elapsed"]]-started)
  if (last > settings$burn) {
    stopifnot(first > settings$burn)
    out$draws <- monitor(f)
    out$B <- f$B_mean; out$A <- apply(f$A,c(1L,2L),mean); out$H <- f$H_mean
    out$tau_h <- mean(f$tau_h)
    out$accept <- colMeans(f$h_mh$accepted)
    stopifnot(all(is.finite(out$draws)),all(is.finite(out$H)))
  }
  out
}

# Fit one model for one regime and replication. Reuse completed chain segments
# and extend a flagged fit once when requested.
run_fit <- function(stage,id,mode) {
  jobs <- tasks(stage); stopifnot(id %in% jobs$id, mode %in% c("base","extend"))
  job <- jobs[id,]; out <- task_dir(stage,id)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  tag <- contract()
  manifest <- file.path(out,"contract.rds")
  if (file.exists(manifest)) stopifnot(identical(readRDS(manifest),tag)) else atomic_rds(tag,manifest)
  result <- file.path(out,"result.rds")
  base <- NULL
  if (file.exists(result)) base <- readRDS(result)
  if (!is.null(base) && (mode == "base" || base$passed || base$N > settings$N)) return(invisible(NULL))
  # A missing base fit is recovered before any decision about extension.
  if (mode == "extend" && is.null(base)) {
    run_fit(stage,id,"base")
    return(run_fit(stage,id,"extend"))
  }
  N <- settings$N + if (mode == "extend") settings$extension else 0L
  dat <- dataset(stage,job$regime,job$rep); L <- shapes_for_fit(job$model,dat$K)
  chunks <- seq.int(settings$chunk,N,by=settings$chunk)
  stopifnot(tail(chunks,1)==N,settings$burn %in% chunks,settings$chunk %% settings$thin == 0)
  chains <- vector("list",settings$chains); moments <- list(); seconds <- 0
  for (ch in seq_len(settings$chains)) {
    prev <- NULL; kept <- list()
    for (last in chunks) {
      path <- file.path(out,sprintf("chain%d_%05d.rds",ch,last))
      if (file.exists(path)) z <- readRDS(path) else {
        z <- chain_segment(dat,L,ch,last-settings$chunk+1L,last,prev,job)
        atomic_rds(z,path)
      }
      stopifnot(z$last==last)
      seconds <- seconds + z$seconds
      prev <- z
      if (!is.null(z$draws)) kept[[length(kept)+1L]] <- z
    }
    chains[[ch]] <- do.call(rbind,lapply(kept,"[[","draws"))
    for (z in kept) moments[[length(moments)+1L]] <- z[c("B","A","H","tau_h","accept")]
    cat("Finished chain",ch,"at",N,"iterations\n")
  }
  # Each post-burn segment contributes the same number of retained draws, so
  # averaging the segment means gives the posterior mean across all four chains.
  avg <- lapply(names(moments[[1L]]),function(key)
    Reduce("+",lapply(moments,"[[",key))/length(moments))
  names(avg) <- names(moments[[1L]])
  draw_array <- simplify2array(chains) # iterations x variables x chains
  diag_vals <- t(vapply(seq_len(ncol(chains[[1L]])),function(k) {
    x <- draw_array[,k,]
    c(rhat=posterior::rhat(x),bulk=posterior::ess_bulk(x),tail=posterior::ess_tail(x))
  },c(rhat=0,bulk=0,tail=0)))
  rownames(diag_vals) <- colnames(chains[[1L]])
  flag <- !apply(is.finite(diag_vals),1,all) | diag_vals[,"rhat"] > 1.01 |
          diag_vals[,"bulk"] < 400 | diag_vals[,"tail"] < 400
  # use the posterior means to form the forecast and compare it with the known simulation targets
  losses <- fit_loss(avg$B,avg$A,avg$H,avg$tau_h,L$h,dat)
  record <- list(job=job,N=N,passed=!any(flag),diagnostics=diag_vals,
                 flags=rownames(diag_vals)[flag],accept=avg$accept,losses=losses,
                 seed=dat$seed,stamp=tag,sampling_minutes=seconds/60)
  atomic_rds(record,result)
  cat("Fit complete. Diagnostics:",if(record$passed) "PASS" else "REVIEW","\n")
}

# Before a full run, check the simulated data, verify zero loss at the truth,
# and test each model, chain resumption, and the saved report on small examples.
smoke <- function() {
  dat <- dataset("pilot","both",1L); d <- settings$d
  stopifnot(isTRUE(all.equal(dat,dataset("pilot","both",1L))),
            norm(dat$B[,-1],"2")<1, min(eigen(dat$S,symmetric=TRUE)$values)>0)
  oracle <- fit_loss(dat$B,dat$A,dat$H,1/settings$increment_var,dat$K$graph,dat)
  stopifnot(max(abs(oracle)) < 1e-10)
  for (model in model_names) {
    L <- shapes_for_fit(model,dat$K)
    f <- gibbs_bnvar_sv(dat$Y,dat$X,L$B,L$h,p=1L,W_A=NULL,hyper=prior,
                        N=12L,burn=0L,thin=2L,init=start_state(1L),sv_method="node_scale")
    stopifnot(nrow(monitor(f))==6L,all(is.finite(monitor(f))),
              identical(f$sv_algorithm,"block_review_node_scale"))
    v <- monitor(f)[,1L]
    invisible(posterior::rhat(cbind(v,rev(v))))
    stopifnot(all(is.finite(fit_loss(f$B_mean,apply(f$A,c(1L,2L),mean),f$H_mean,mean(f$tau_h),L$h,dat))))
  }
  # Verify a resumed production-kernel run against an uninterrupted chain.
  L <- shapes_for_fit("network",dat$K)
  init <- start_state(2L)
  small_fit <- function(N,init) gibbs_bnvar_sv(dat$Y,dat$X,L$B,L$h,p=1L,W_A=NULL,
                    hyper=prior,N=N,burn=0L,thin=2L,init=init,store_H=TRUE,sv_method="node_scale")
  set.seed(7301L); whole <- small_fit(24L,init)
  set.seed(7301L); first <- small_fit(12L,init)
  checkpoint <- unserialize(serialize(list(state=first$final_state,rng=.Random.seed),NULL))
  assign(".Random.seed",checkpoint$rng,envir=.GlobalEnv)
  second <- small_fit(12L,checkpoint$state)
  stopifnot(identical(whole$final_state,second$final_state),
            isTRUE(all.equal(unname(monitor(whole)),unname(rbind(monitor(first),monitor(second))),
                             tolerance=1e-12)))
  # Exercise the file/summary path on two miniature fits in an isolated directory.
  old_root <- study_root; old_settings <- settings
  testroot <- tempfile("bnvar_smoke_")
  on.exit({
    study_root <<- old_root; settings <<- old_settings
    unlink(testroot,recursive=TRUE)
  },add=TRUE)
  study_root <<- testroot
  settings$chunk <<- 24L; settings$burn <<- 24L
  settings$N <<- 72L; settings$extension <<- 24L
  run_fit("pilot",1L,"base"); run_fit("pilot",2L,"base")
  run_fit("pilot",1L,"extend")
  source(file.path(pkg,"report.R"),local=TRUE)
  report_stage("pilot")
  zipfile <- file.path(testroot,"pilot","simulation_results.zip")
  utils::unzip(zipfile,files=c("paired_summary.csv","status.csv"),exdir=testroot)
  table <- read.csv(file.path(testroot,"paired_summary.csv"))
  status <- read.csv(file.path(testroot,"status.csv"))
  pair <- subset(table,regime=="neither" & method=="B_only" & reference=="ridge")
  stopifnot(nrow(pair)==4L, all(pair$n_paired==1L), all(is.finite(pair$difference)),
            nrow(status)==34L, sum(status$state!="missing")==2L)
  message("PREFLIGHT PASSED")
}

args <- commandArgs(TRUE)
if (identical(args,"smoke")) smoke() else run_fit(args[1L],as.integer(args[2L]),args[3L])