# Read-only progress check for the rolling completion-driven scheduler.
library(jsonlite)
root <- "/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19"
adapter <- file.path(root,"continuous_2026-11-20")
cat("Results:",root,"\n")
cat("Controller handoff:",if(file.exists(file.path(adapter,"MIGRATION.json")))"complete"else"waiting","\n")
p <- file.path(adapter,"heartbeat.json")
if(file.exists(p)) {
  h <- fromJSON(p)
  print(transform(h$passes,percent=round(100*completed/total,2)),row.names=FALSE)
  cat("Completed gene-pass fits:",h$completed,"/",h$total,"\n")
  cat("Workers at heartbeat: running",h$running,"| pending",h$pending,"| other",h$other_active,"\n")
  cat("Prior updates:",h$committed_updates,"/",h$total_updates,"\n")
  cat("Completed fits awaiting the next 300-completion update:",h$unconsumed_completions,"\n")
  cat("Exhausted failures:",h$failed,"\n")
  cat("Heartbeat age (minutes):",round((as.numeric(Sys.time())-h$time)/60,1),"\n")
}
for(name in c("ERROR.json","PAUSED.json","DONE.json")) {
  p <- file.path(adapter,name)
  if(file.exists(p))cat(name,":\n",paste(readLines(p,warn=FALSE),collapse="\n"),"\n")
}

# Optional prior trajectories (starting prior and all committed updates).
p <- file.path(root,"prior_history_long.csv")
if(file.exists(p) && requireNamespace("ggplot2",quietly=TRUE)) {
  d <- read.csv(p)
  print(ggplot2::ggplot(d,ggplot2::aes(slider_value,probability,group=stage,colour=stage))+
    ggplot2::geom_line(alpha=.7)+ggplot2::facet_wrap(~tissue,ncol=4)+
    ggplot2::scale_colour_viridis_c()+ggplot2::theme_bw()+
    ggplot2::labs(x="Slider value",y="Prior probability",colour="Update",
                  title="Continuous L=10 online EM; rho=0.8"))
}
