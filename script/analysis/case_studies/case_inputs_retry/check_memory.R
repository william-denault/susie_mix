# Run at the project root. Test the deployed guard with a mock PLINK process.
# The optional input is the script captured from sbatch stdin in a local dry run.
args <- commandArgs(trailingOnly=TRUE)
original <- readLines("job/analysis/case_inputs_04.sh")
expected <- sub("SCAN_JOB_MEMORY_MIB=32768", "SCAN_JOB_MEMORY_MIB=24576", original, fixed=TRUE)
retry <- if(length(args)) readLines(args[1L]) else expected
stopifnot(identical(retry,expected),sum(retry!=original)==1L,
          "#SBATCH --mem=32G" %in% original,
          any(grepl("sbatch --parsable --mem=24G",readLines("job/analysis/submit_case_inputs_04.sh"),fixed=TRUE)))
impl <- new.env(parent=baseenv())
sys.source("slider_fit_npmle_unimod/runtime/scan/fit_helpers.R",envir=impl)
impl$system2 <- function(command,args,...) {
  stopifnot(basename(command)=="plink2",args[match("--memory",args)+1L]=="18432")
  stop("mock PLINK reached")
}
exercise <- function(script,allocated) {
  line <- grep("^export SCAN_JOB_MEMORY_MIB=",script,value=TRUE)
  stopifnot(length(line)==1L)
  fields <- strsplit(line," ",fixed=TRUE)[[1L]][-1L]
  vals <- sub(".*=","",fields)
  Sys.setenv(SCAN_JOB_MEMORY_MIB=vals[1L], SCAN_PLINK_MEMORY_MIB=vals[2L],
             SLURM_MEM_PER_NODE=as.character(allocated))
  tryCatch(impl$em_extract(list(chromosome=1,tss=2000),list(datadir=tempdir()),
                           list(cis_window=1000),tempdir()),error=conditionMessage)
}
bad <- "Invalid Slurm/PLINK memory allocation"
stopifnot(identical(exercise(original,32768L),bad),
          identical(exercise(retry,24575L),bad),
          identical(exercise(retry,24576L),"mock PLINK reached"),
          identical(exercise(sub("18432","18000",retry),24576L),bad))
cat("Reproduced the old allocation failure. Corrected 24 GiB reached mock PLINK with 18432 MiB. Insufficient Slurm memory and mismatched PLINK memory both rejected.\n")

