# Merge the four chunks of the validation population (v80_pool.R, tags chunk1 to chunk4) into one pool.
# Patient ids are offset by 10000 times the chunk number. Output: runs/r_qsp_v4/20261112_v80_pool_merged (fixed name, read by
# the validation scripts) and its pointer.
#   Rscript --vanilla scripts/r_qsp_v4/v80_pool_merge.R
suppressPackageStartupMessages(library(jsonlite))
OUT <- "runs/r_qsp_v4/20261112_v80_pool_merged"; if (dir.exists(OUT)) stop("Refusing overwrite: ", OUT)
runs <- sapply(1:4, function(k) fromJSON(sprintf("reports/r_qsp_v4/v80_pool_chunk%d_pointer.json", k))$run)
B <- do.call(rbind, lapply(1:4, function(k) { x <- read.csv(file.path(runs[k], "pool_baseline.csv")); x$id <- x$id + 10000*k; x }))
A <- do.call(rbind, lapply(1:4, function(k) { x <- read.csv(file.path(runs[k], "pool_arms.csv")); x$id <- x$id + 10000*k; x }))
dir.create(OUT, recursive = TRUE); write.csv(B, file.path(OUT, "pool_baseline.csv"), row.names = FALSE); write.csv(A, file.path(OUT, "pool_arms.csv"), row.names = FALSE)
write_json(list(run = OUT, merged_from = runs, note = "four chunks of 300 sampled patients, seeds 20261112 + 1000*chunk, ids offset by 10000*chunk"),
           "reports/r_qsp_v4/v80_pool_merged_pointer.json", auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("merged: %d patients, %d arm rows -> %s\n", nrow(B), nrow(A), OUT))
