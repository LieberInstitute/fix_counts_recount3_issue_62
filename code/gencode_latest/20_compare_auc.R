## gencode_latest_counts_plan.md, step 2.3: compares the coverage of each sample of
## the pilot with its published recount_qc.
## 1. The total coverage of its BigWig file (19_bigwig_auc.sh) must be
##    bc_auc.all_reads_all_bases, up to the rounding of the 32-bit floats of BigWig
##    files. Then the file is the one of the sample, and it is complete.
## 2. The sum over the disjoint exons, of the new and old annotations
##    (16_count_projects.sh), has to fit that total: between 0 and twice the total,
##    as bases with exons in both strands count twice.
##
## Usage: Rscript 20_compare_auc.R
## Writes, in processed-data/gencode_latest/20_compare_auc: samples.tsv.gz (1 row
## per sample), projects.tsv, and the published recount_qc files (not in git)

library("data.table")
setDTthreads(4)
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/gencode_latest")
dir_out <- file.path(dir_d, "20_compare_auc")
dir_qc <- file.path(dir_out, "recount_qc")
dir.create(dir_qc, showWarnings = FALSE, recursive = TRUE)

auc <- rbindlist(lapply(list.files(file.path(dir_d, "19_bigwig_auc"), "^auc", full.names = TRUE), fread, header = FALSE, sep = "\t", na.strings = "NA", colClasses = list(character = 1:4, numeric = 5:8)))
setnames(auc, c("organism", "source", "project", "sample", "auc", "errors", "status", "seconds"))
pilot <- fread(file.path(dir_d, "15_list_samples/pilot.tsv"))
stopifnot(!anyDuplicated(auc[, .(organism, source, project, sample)]))
message(nrow(auc), " samples of ", uniqueN(auc$project), " projects; the pilot has ", sum(pilot$samples), " of ", nrow(pilot))
message("Megadepth errors: ", sum(auc$errors > 0 | auc$status != 0 | is.na(auc$auc)), " samples; ", round(sum(auc$seconds) / 3600, 1), " core hours")

lo <- function(x) substring(x, nchar(x) - 1)
qc <- rbindlist(lapply(seq_len(nrow(pilot)), function(i) {
    p <- pilot[i]
    f <- file.path(dir_qc, sprintf("%s.recount_qc.%s.MD.gz", p$source, p$project))
    if (!file.exists(f)) {
        url <- sprintf("https://recount-opendata.s3.amazonaws.com/recount3/release/%s/data_sources/%s/metadata/%s/%s/%s", p$organism, p$source, lo(p$project), p$project, basename(f))
        if (system2("curl", c("-sSf", "--retry", "5", "-o", shQuote(f), shQuote(url))) != 0) {
            message("No recount_qc: ", p$project)
            return(NULL)
        }
    }
    x <- fread(cmd = sprintf("zcat '%s'", f), sep = "\t", quote = "", colClasses = "character")
    x[, .(organism = p$organism, source = p$source, project = p$project, sample = external_id, qc = as.numeric(bc_auc.all_reads_all_bases))]
}))

read_checks <- function(kind) {
    rbindlist(lapply(seq_len(nrow(pilot)), function(i) {
        p <- pilot[i]
        f <- file.path(dir_d, "16_count_projects", kind, "checks", sprintf("%s.%s.%s.tsv", p$organism, p$source, p$project))
        fread(f, colClasses = list(character = 1:2))[, .(organism = p$organism, source = p$source, project = p$project, sample, sum = as.numeric(sum_disjoint))]
    }))
}
key <- c("organism", "source", "project", "sample")
s <- merge(auc, qc, by = key, all.x = TRUE)
s <- merge(s, setnames(read_checks("new"), "sum", "new"), by = key, all.x = TRUE)
s <- merge(s, setnames(read_checks("old"), "sum", "old"), by = key, all.x = TRUE)
message("Samples without recount_qc: ", sum(is.na(s$qc)), "; without new sums: ", sum(is.na(s$new)), "; without old sums: ", sum(is.na(s$old)))
s[, `:=`(diff = auc - qc, rel_diff = fifelse(qc == auc, 0, abs(auc - qc) / pmax(auc, qc)), new_ratio = new / auc, old_ratio = old / auc)]
s[, result := fcase(
    is.na(qc), "no recount_qc", diff == 0, "equal", rel_diff < 1e-6, "rounding", default = "different"
)]
message("Total coverage of the BigWig file and recount_qc:")
print(dcast(s, organism + source ~ result, value.var = "sample", fun.aggregate = length))
print(s[result == "rounding", .(samples = .N, max_diff = max(abs(diff)), max_rel_diff = max(rel_diff), min_auc = min(auc))])
print(s[result == "different", c(key, "auc", "qc", "rel_diff"), with = FALSE], nrows = 50)
message("Outside of the bounds (new or old): ", s[auc > 0, sum(new > 2 * auc | old > 2 * auc | new < 0, na.rm = TRUE)], "; no coverage: ", sum(s$auc == 0), ", with sums above 0: ", s[auc == 0, sum(new > 0 | old > 0)])
message("Sum over the disjoint exons / total coverage:")
q <- function(x) as.list(setNames(round(quantile(x, c(0, .01, .5, .99, 1), na.rm = TRUE), 3), c("min", "q1", "median", "q99", "max")))
print(s[auc > 0, c(annotation = "new", n = .N, q(new_ratio)), by = organism])
print(s[auc > 0, c(annotation = "old", n = .N, q(old_ratio)), by = organism])
message("New / old:")
print(s[old > 0, c(n = .N, q(new / old)), by = organism])
print(s[old > 1e6][order(new / old)][c(1:4, .N - 3:0), c("project", "sample", "auc", "old", "new"), with = FALSE])
fwrite(s, file.path(dir_out, "samples.tsv.gz"), sep = "\t")
fwrite(s[, .(samples = .N, equal = sum(result == "equal"), rounding = sum(result == "rounding"), different = sum(result == "different"), no_qc = sum(result == "no recount_qc"), median_new_ratio = median(new_ratio, na.rm = TRUE), median_old_ratio = median(old_ratio, na.rm = TRUE)), by = .(organism, source, project)], file.path(dir_out, "projects.tsv"), sep = "\t")
