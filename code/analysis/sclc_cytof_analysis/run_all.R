# run_all.R  (run from the project root)
script_dir <- "code/analysis/sclc_cytof_analysis"
scripts <- sort(list.files(script_dir, pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE))
stopifnot("No numbered scripts found in script_dir" = length(scripts) > 0)

for (i in seq_along(scripts)) {
  s <- scripts[i]
  message(sprintf("[%s] (%d/%d) Running %s", format(Sys.time(), "%H:%M:%S"), i, length(scripts), basename(s)))
  
  if (system2(file.path(R.home("bin"), "Rscript"), s) != 0) stop(basename(s), " failed")
  
  message(sprintf("[%s] (%d/%d) Finished %s\n", format(Sys.time(), "%H:%M:%S"), i, length(scripts), basename(s)))
}