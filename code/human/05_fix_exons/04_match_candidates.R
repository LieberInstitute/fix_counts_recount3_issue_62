## Phase 2 of human_plan.md: find the unifier column of each sample whose
## column is uncertain (03_candidate_columns.R), with its full published G026
## exon sums instead of only its chrM ones:
## * a sample that is not affected has its own values in the published file,
##   so its column is the candidate whose values are identical to them
## * an affected sample has the values of the next column in the published
##   file, so its column is the candidate whose next column is identical to
##   them
## Each sample must match exactly 1 candidate, and no candidate can be used
## twice.
##
## Writes processed-data/human/05_fix_exons/04_match_candidates/:
## * matches.tsv: the uncertain samples with their old and new column and
##   the number of candidates that matched
## * columns.tsv.gz: 04_tranche4_shift/columns.tsv.gz with the new columns
##   (col_rebuilt) of the uncertain samples, used by 01_split_rejoined4.sh and
##   02_make_exon_sums.R
##
## Run from this directory, on a compute node with 48 GB:
##   module load conda_R/4.6; Rscript 04_match_candidates.R

library("here")
library("data.table")
library("sessioninfo")

dir_c <- here("processed-data", "human", "05_fix_exons", "03_candidate_columns")
dir_out <- here("processed-data", "human", "05_fix_exons", "04_match_candidates")
dir.create(dir_out, showWarnings = FALSE)

unc <- fread(file.path(dir_c, "uncertain.tsv"))
x <- fread(here("processed-data", "human", "04_chrM", "04_tranche4_shift", "columns.tsv.gz"))
certain_cols <- x[unique_vector == TRUE & !is.na(col_rebuilt), col_rebuilt]
cand <- fread(file.path(dir_c, "candidates.tsv.gz"), colClasses = "character", sep = "\t", header = TRUE)
setnames(cand, 1, "exon_id")
message("Candidate columns: ", ncol(cand) - 1, ", rows: ", nrow(cand))

res <- rbindlist(lapply(split(unc, unc$project), function(u) {
    p <- u$project[1]
    lo <- substr(p, nchar(p) - 1, nchar(p))
    f <- here("processed-data", "human", "05_fix_exons", "published", lo, p, paste0("sra.exon_sums.", p, ".G026.gz"))
    pub <- fread(f, skip = 2, select = c(1L, match(u$run, strsplit(readLines(gzfile(f), n = 3)[3], "\t")[[1]])), colClasses = "character", sep = "\t", header = TRUE)
    setnames(pub, 1, "exon_id")
    pub <- unique(pub, by = "exon_id")
    m <- match(pub$exon_id, cand$exon_id)
    stopifnot(!anyNA(m))
    rbindlist(lapply(seq_len(nrow(u)), function(i) {
        own <- setdiff(seq(u$from[i], u$to[i]), certain_cols)
        own <- own[as.character(own) %in% names(cand)]
        target <- if (u$status[i] == "differ") own + 1L else own
        ok <- as.character(target) %in% names(cand)
        hit <- own[ok][vapply(as.character(target[ok]), function(k) identical(cand[[k]][m], pub[[u$run[i]]]), logical(1))]
        data.table(project = p, run = u$run[i], status = u$status[i], col_old = u$col_rebuilt[i],
            candidates = length(own), matches = length(hit), col_new = if (length(hit) == 1) hit else NA_integer_)
    }))
}))
fwrite(res, file.path(dir_out, "matches.tsv"), sep = "\t")
print(res[, .N, by = .(status, matches)])
message("Samples with a new column: ", res[!is.na(col_new), .N], " of ", nrow(res),
    "; changed: ", res[!is.na(col_new) & (is.na(col_old) | col_new != col_old), .N],
    "; columns used twice: ", res[!is.na(col_new), sum(duplicated(col_new))],
    "; also used by a certain sample: ", res[col_new %in% certain_cols, .N])
stopifnot(res[, all(matches == 1)], !anyDuplicated(res$col_new), !any(res$col_new %in% certain_cols))

x[res, on = c("project", "run"), col_rebuilt := i.col_new]
fwrite(x, file.path(dir_out, "columns.tsv.gz"), sep = "\t")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
