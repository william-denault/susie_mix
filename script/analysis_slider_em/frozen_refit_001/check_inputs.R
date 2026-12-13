# Read-only RCC preflight: packages, p-value mapping and a small saved-fit sample.
local({
  frames<-vapply(sys.frames(),function(f)if(is.null(f$ofile))""else f$ofile,"")
  frames<-frames[nzchar(frames)]
  if(!length(frames))frames<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
  code<-if(length(frames))dirname(normalizePath(tail(frames,1),winslash="/"))else getwd()
  old_option<-getOption("frozen_001.run");options(frozen_001.run=FALSE)
  on.exit(options(frozen_001.run=old_option),add=TRUE)
  source(file.path(code,"run.R"),local=environment())
  for(p in c("mixsqp","ggplot2"))if(!requireNamespace(p,quietly=TRUE))stop("Cannot load package: ",p)
  s<-frozen_settings
  ctx<-sem_context(list(project_dir=s$project_dir,results_root=s$results_root,iteration=s$iteration,
    baseline_dir="results",summary_root="summary_slider_em",high_purity=.5))
  pv<-fr_pvalues(s,ctx);files<-sem_files(ctx)
  cat("P-value rows:",nrow(pv$table),"| Saved gene files:",length(files),"\n")
  if(nrow(pv$identity_audit))print(table(pv$identity_audit$fallback_status))
  checked<-0L
  for(file in head(files,5L)) {
    x<-fr_extract_gene(file,ctx,s,pv)
    checked<-checked+1L
    if(length(x$tissues)) {
      cat("Validated",length(x$tissues),"saved tissue fits in",basename(file),"\n")
      cat("Sample p-value matches:\n");print(table(x$audit$pvalue_match))
      break
    }
  }
  if(!length(x$tissues))stop("Metadata OK, but no eligible fits in the first ",checked," files; sample likelihood check was inconclusive.")
  cat("INPUT PREFLIGHT PASSED. Only this small sample was checked; the job validates all files.\n")
})
