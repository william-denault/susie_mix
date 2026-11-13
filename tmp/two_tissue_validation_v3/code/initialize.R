args<-commandArgs(TRUE);project<-normalizePath(args[1],winslash="/")
source(file.path(project,"code/fitter.R"))
m<-readRDS(file.path(project,"seed/model.rds"))
arms<-list()
for(wide in c(FALSE,TRUE))for(t in if(wide)c("Kidney","Muscle")else c("Kidney","Blood")) {
  init<-two_initial(wide,m$thyroid)
  genes<-m$genes[vapply(m$cohorts,function(x)t%in%names(x),logical(1))]
  arms[[length(arms)+1L]]<-list(name=paste0(t,if(wide)"_wide"else"_thyroid_start"),
    study=if(wide)"B_wide_grid"else "A_thyroid_start",
    tissue=t,grid=I(init$grid),weights=I(init$weights),genes=I(genes))
}
jsonlite::write_json(arms,file.path(project,"seed/arms.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
cat("Frozen experiment cohorts:",paste(vapply(arms,function(a)paste(a$name,length(a$genes)),character(1)),collapse="; "),"\n")
