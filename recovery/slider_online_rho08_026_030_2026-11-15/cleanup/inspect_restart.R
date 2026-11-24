# Read checkpoint metadata only. Never source the controller, fit or publish.
a <- commandArgs(TRUE)
stopifnot(length(a) == 3L)
project <- normalizePath(a[1], winslash = "/", mustWork = TRUE)
destination <- a[2]; prefix <- a[3]
branch <- file.path(project, "workflows/slider_online_015_025")
st <- readRDS(file.path(branch, "state.rds"))
plan <- read.csv(file.path(branch, "stages.csv"), stringsAsFactors = FALSE)
progress <- read.csv(file.path(branch, "progress.csv"))$stage
stopifnot(length(progress) == 1L, identical(as.integer(st$stage), as.integer(progress)),
          is.data.frame(st$latest), nrow(st$latest) == 18263L,
          all(c("gene", "path", "priors", "md5") %in% names(st$latest)),
          !anyNA(st$latest[c("gene", "path", "priors", "md5")]),
          !anyNA(st$latest$gene), !anyDuplicated(st$latest$gene),
          all(file.exists(st$latest$path)), all(file.exists(st$latest$priors)))
next_row <- plan[plan$stage == st$stage + 1L, , drop = FALSE]
stopifnot(nrow(next_row) == 1L, next_row$iteration == 25L,
          all(plan$stage[plan$iteration <= 22L] <= st$stage))
paths <- unique(c(st$latest$path, st$latest$priors))
d <- file.path(branch, next_row$directory)
if (file.exists(file.path(d, "input.rds"))) {
  x <- readRDS(file.path(d, "input.rds"))
  stopifnot(x$stage == st$stage + 1L,
            is.data.frame(x$warm), nrow(x$warm) > 0L,
            all(c("gene", "path", "priors") %in% names(x$warm)),
            !anyNA(x$warm[c("gene", "path", "priors")]),
            identical(x$previous_state_md5, unname(tools::md5sum(file.path(branch, "state.rds")))),
            all(file.exists(x$warm$path)), all(file.exists(x$warm$priors)))
  paths <- unique(c(paths, x$warm$path, x$warm$priors))
}
paths <- normalizePath(paths, winslash = "/", mustWork = TRUE)
for (i in 0:22) {
  old <- paste0(project, "/results_slide_prior_em/", sprintf("iteration_%03d", i), "/")
  if (any(startsWith(paths, old))) stop("Current warm starts still reference ", old)
}
# History publication reads these files even for completed older stages.
history_files <- character()
for (j in seq_len(nrow(plan))) {
  row <- plan[j, ]; if (row$stage > st$stage + 1L) break
  base <- file.path(branch, row$directory)
  start <- file.path(base, "start_history.csv")
  if (file.exists(start)) history_files <- c(history_files, start)
  if (row$stage <= st$stage) {
    h <- file.path(base, "history.csv")
    if (!file.exists(h)) stop("Missing committed history: ", h)
    z <- read.csv(h, stringsAsFactors = FALSE)
    stopifnot(nrow(z) == nrow(st$priors), !anyDuplicated(z$tissue),
              setequal(z$tissue, st$priors$tissue))
    history_files <- c(history_files, h)
  }
}
writeLines(paths, file.path(destination, paste0(prefix, "_warm_paths.txt")))
writeLines(normalizePath(history_files, winslash = "/", mustWork = TRUE),
           file.path(destination, paste0(prefix, "_history_paths.txt")))
write.csv(data.frame(stage = st$stage, next_iteration = next_row$iteration,
                    next_batch = next_row$batch, genes = nrow(st$latest)),
          file.path(destination, paste0(prefix, "_checkpoint.csv")), row.names = FALSE)
cat("Verified current checkpoint:", st$stage, "; next iteration 025 batch", next_row$batch,
    ";", nrow(st$latest), "warm starts exist; no warm starts in 000--022.\n")
