## Phase 2 of human_plan.md: the unifier columns of 04_tranche4_shift.R are
## only right for samples whose chrM exon sums are unique among the 32,095
## columns of the tranche 4 unifier table. For the others (the same values as
## other columns, such as all zeros), col_rebuilt is the first column with
## those values, and for a few no column was found. In SRP157044, this gave
## 115 samples that were not affected the values of another sample
## (02_make_exon_sums.R).
##
## For the samples of the 467 projects with affected samples whose column is
## not certain (unique_vector FALSE, or no col_rebuilt), this lists the
## candidate columns: the columns that no sample with a certain column has,
## in the block of the sample's project. The columns of the unifier table are
## in 10 blocks, one per last digit pair of the project (04, 14, ..., 94), in
## that order and without overlap (checked with the certain columns).
## 03_extract_candidates.sh then reads these columns, and the column after
## each of them, from the unifier table.
##
## Writes processed-data/human/05_fix_exons/03_candidate_columns/:
## * uncertain.tsv: the uncertain samples
## * candidates.txt: the columns to extract (candidates and the next columns)
##
## Run from this directory: module load conda_R/4.6; Rscript 03_candidate_columns.R

library("here")
library("data.table")
library("sessioninfo")

dir_out <- here("processed-data", "human", "05_fix_exons", "03_candidate_columns")
dir.create(dir_out, showWarnings = FALSE)
n_columns <- 32095

x <- fread(here("processed-data", "human", "04_chrM", "04_tranche4_shift", "columns.tsv.gz"))
x[, block := substr(project, nchar(project) - 1, nchar(project))]
aff <- x[status == "differ", unique(project)]
certain <- x[unique_vector == TRUE & !is.na(col_rebuilt)]
stopifnot(!anyDuplicated(certain$col_rebuilt))
blocks <- certain[, .(first = min(col_rebuilt), last = max(col_rebuilt)), by = block][order(first)]
stopifnot(nrow(blocks) == 10, all(blocks$first[-1] > blocks$last[-10]))
## Extend the blocks to cover all columns, splitting the gaps between blocks
blocks[, from := c(1L, last[-10] + 1L)]
blocks[, to := c(first[-1] - 1L, n_columns)]
print(blocks)

free <- setdiff(seq_len(n_columns), certain$col_rebuilt)
message("Columns without a certain sample: ", length(free))
unc <- x[project %in% aff & (unique_vector == FALSE | is.na(col_rebuilt))]
message("Uncertain samples in the 467 projects: ", nrow(unc), " (affected ", unc[, sum(status == "differ")], ", no column ", unc[, sum(is.na(col_rebuilt))], "), in ", uniqueN(unc$project), " projects")
unc <- merge(unc, blocks[, .(block, from, to)], by = "block")
unc[, n_candidates := vapply(seq_len(.N), function(i) sum(free >= from[i] & free <= to[i]), integer(1))]
print(unc[, .(samples = .N, candidates_min = min(n_candidates), candidates_max = max(n_candidates)), by = .(block, status)][order(block)])
fwrite(unc, file.path(dir_out, "uncertain.tsv"), sep = "\t")
cand <- sort(unique(unlist(lapply(seq_len(nrow(unc)), function(i) free[free >= unc$from[i] & free <= unc$to[i]]))))
cand <- sort(unique(c(cand, pmin(cand + 1L, n_columns))))
message("Columns to extract: ", length(cand))
writeLines(as.character(cand), file.path(dir_out, "candidates.txt"))

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
