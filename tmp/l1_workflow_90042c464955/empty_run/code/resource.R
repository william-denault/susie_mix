scan_plink_memory <- function(directory) {
  workspace <- suppressWarnings(as.integer(Sys.getenv("SCAN_PLINK_MEMORY_MIB","")))
  allocation <- suppressWarnings(as.integer(Sys.getenv("SCAN_JOB_MEMORY_MIB","")))
  actual <- suppressWarnings(as.integer(Sys.getenv("SLURM_MEM_PER_NODE","")))
  if(length(workspace)!=1L || is.na(workspace) || !workspace%in%c(18432L,36864L) ||
     is.na(allocation) || !allocation%in%c(24576L,49152L) || workspace!=allocation*.75 ||
     is.na(actual) || actual<allocation)stop("Invalid PLINK/Slurm memory allocation; no extraction attempted")
  ia_csv(data.frame(job=Sys.getenv("SLURM_JOB_ID"),attempt=Sys.getenv("SCAN_ATTEMPT"),
    slurm_memory_mib=actual,requested_memory_mib=allocation,plink_workspace_mib=workspace,
    reserve_for_R_and_other_allocations_mib=allocation-workspace),file.path(directory,"resources.csv"))
  workspace
}
