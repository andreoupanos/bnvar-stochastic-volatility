# ------------------------------------------------------------------
# Collect the available fits and summarize forecast losses by regime
# ------------------------------------------------------------------

report_stage <- function(stage) {
  grid <- tasks(stage)
  where <- file.path(study_root,stage)
  tmp <- tempfile("report_",tmpdir=where)
  stopifnot(dir.create(tmp))
  ref <- contract()
  rows <- list(); audits <- list(); flag_rows <- list()
  for (id in grid$id) {
    job <- grid[id,]; path <- file.path(task_dir(stage,id),"result.rds")
    row <- transform(job,state="missing",N=NA_integer_,max_rhat=NA_real_,min_bulk=NA_real_,
                     min_tail=NA_real_,flagged=NA_integer_,min_accept=NA_real_,sampling_minutes=NA_real_)
    if (file.exists(path)) {
      z <- readRDS(path); stopifnot(identical(z$job,job),identical(z$stamp,ref))
      mat <- z$diagnostics
      row[1,c("state","N","max_rhat","min_bulk","min_tail","flagged","min_accept","sampling_minutes")] <-
        list(if(z$passed) "pass" else "review",z$N,max(mat[,"rhat"]),min(mat[,"bulk"]),
             min(mat[,"tail"]),length(z$flags),min(z$accept),z$sampling_minutes)
      rows[[length(rows)+1L]] <- cbind(job,seed=z$seed,as.data.frame(as.list(z$losses)))
      if (length(z$flags)) flag_rows[[length(flag_rows)+1L]] <- cbind(
        job[rep(1L,length(z$flags)),],variable=z$flags,as.data.frame(mat[z$flags,,drop=FALSE]))
    }
    audits[[id]] <- row
  }
  status <- do.call(rbind,audits)
  write.csv(status,file.path(tmp,"status.csv"),row.names=FALSE)
  loss <- if(length(rows)) do.call(rbind,rows) else grid[FALSE,]
  if (!length(rows)) for(nm in c("seed","mean_loss","cov_loss","lag_rmse","path_rmse")) loss[[nm]] <- numeric(0)
  write.csv(loss,file.path(tmp,"replicate_losses.csv"),row.names=FALSE)
  flags <- if(length(flag_rows)) do.call(rbind,flag_rows) else
    data.frame(grid[FALSE,],variable=character(),rhat=numeric(),bulk=numeric(),tail=numeric())
  write.csv(flags,file.path(tmp,"flagged_parameters.csv"),row.names=FALSE)

  comparisons <- list(c("B_only","ridge"),c("h_only","ridge"),c("network","ridge"),
                      c("network","h_only"),c("network","B_only"),c("permuted","network"),
                      c("permuted","ridge"))
  stats <- list()
  for (g in regimes) for (pair in comparisons) {
    if (pair[1]=="permuted" && g!="both") next
    take <- function(m) subset(loss,model==m & regime==g)
    # match the two models by replication and seed so each loss difference
    # compares forecasts for the same simulated dataset
    paired <- merge(take(pair[1]),take(pair[2]),by=c("rep","seed"),suffixes=c(".a",".b"))
    good <- function(m) subset(status,model==m & regime==g & state=="pass")$rep
    for (metric in c("mean_loss","cov_loss","lag_rmse","path_rmse")) {
      a <- paired[[paste0(metric,".a")]]; b <- paired[[paste0(metric,".b")]]
      diff <- a-b; n <- length(diff)
      # Include all available pairs. n_both_pass counts pairs for which both fits passed diagnostics.
      se <- if(n>1L) sd(diff)/sqrt(n) else NA_real_
      delta <- if(n) mean(diff) else NA_real_
      margin <- if(n>1L) qt(.975,n-1L)*se else NA_real_
      stats[[length(stats)+1L]] <- data.frame(regime=g,method=pair[1],reference=pair[2],metric=metric,
        n_planned=sum(grid$regime==g & grid$model==pair[1]),n_paired=n,
        n_both_pass=sum(paired$rep %in% intersect(good(pair[1]),good(pair[2]))),
        method_mean=if(n) mean(a) else NA_real_,reference_mean=if(n) mean(b) else NA_real_,
        difference=delta,mcse=se,lower95=delta-margin,upper95=delta+margin)
    }
  }
  write.csv(do.call(rbind,stats),file.path(tmp,"paired_summary.csv"),row.names=FALSE)
  capture.output(list(stage=stage,design=ref,states=table(status$state),
    interpretation="Negative paired differences favor the first method. Includes all available pairs, including flagged fits. Intervals quantify replication uncertainty.",
    session=sessionInfo()),file=file.path(tmp,"run_info.txt"))
  # Archive only the small reports; checkpoints stay on Longleaf.
  dest <- normalizePath(where); old <- setwd(tmp)
  archive <- tempfile("simulation_report_",tmpdir=dest,fileext=".zip")
  rc <- utils::zip(archive,list.files("."),flags="-q")
  setwd(old)
  stopifnot(rc==0L,file.rename(archive,file.path(dest,"simulation_results.zip")))
  unlink(tmp,recursive=TRUE)
  print(table(status$state)); cat("Report:",file.path(dest,"simulation_results.zip"),"\n")
}

if (sys.nframe() == 0L) {
  source("bnvar_simulation_v1/design.R")
  report_stage(commandArgs(TRUE)[1L])
}