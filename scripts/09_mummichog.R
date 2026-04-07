# =============================================================================
# scripts/09_mummichog.R   (Phase B)
# Input:  MetaboAnalyst-format CSVs from scripts/08
# Output: per-job pathway analysis dirs under {results_dir}/mummichog_results/
# =============================================================================

jobs <- enumerate_jobs(cfg)
message(sprintf("[09] %d jobs enumerated", length(jobs)))

for (job in jobs) {
  input_file <- file.path(cfg$results_dir, job$file)
  run_mummichog(
    input_file  = input_file,
    ion_mode    = job$ion_mode,
    tag         = job$tag,
    results_dir = cfg$results_dir,
    organism    = cfg$mummichog$organism,
    p_value     = cfg$mummichog$p_value,
    min_peaks   = cfg$mummichog$min_peaks,
    version     = cfg$mummichog$version
  )
}

message("\n[09] mummichog done.")
