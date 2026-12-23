# run_all.R -- runs the analysis in order, from the package root:  Rscript run_all.R [workers] [samples]
#   workers  parallel R processes (default: number of cores minus 2; about 1.5 GB of memory each)
#   samples  simulated samples in step 10 (default 300); step 07 always runs 50 replications
# One log per step in logs/; stops at the first error. Results go to output/; Results/ holds those of the paper.
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args) >= 1) as.integer(args[1]) else max(1L, parallel::detectCores() - 2L)
samples <- if (length(args) >= 2) as.integer(args[2]) else 300L
root <- normalizePath(".", winslash = "/")
if (!file.exists(file.path(root, "code", "00_setup.R"))) stop("Run run_all.R from the package root (the folder that holds code/).")
Sys.setenv(LSLA_DML_ROOT = root, N_WORKERS = workers, N_SIM = 50, N_REPS = samples,
           R_DATATABLE_NUM_THREADS = 1, OMP_NUM_THREADS = 1)   # one thread per process; parallelism comes from the workers
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
dir.create("logs", showWarnings = FALSE)
steps <- sort(list.files("code", pattern = "^[0-9]{2}_.*[.]R$"))
steps <- steps[!startsWith(steps, "00_")]
cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "start:", workers, "workers,", samples, "simulated samples in step 10\n")
for (s in steps) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), s, "\n")
  log <- file.path("logs", sub("[.]R$", ".log", s))
  if (system2(rscript, file.path("code", s), stdout = log, stderr = log) != 0) stop(s, " failed; see ", log)
}
cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "finished\n")
