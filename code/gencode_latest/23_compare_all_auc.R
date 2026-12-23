## gencode_latest_counts_plan.md, before phase 3: compares the total coverage of the
## BigWig file of every sample (21_all_auc.sh) with its published recount_qc
## (22_get_recount_qc.sh), as 20_compare_auc.R did for the pilot. They must be
## equal if the file is the one of the sample and it is complete.
##
## Usage: Rscript 23_compare_all_auc.R [partial]
## (partial: a test with the samples done so far, which writes no files)
## Writes, in processed-data/gencode_latest/23_compare_all_auc: summary.tsv,
## different.tsv (the samples that are not equal), and samples.tsv.gz (not in git)

library("data.table")
library("parallel")
setDTthreads(1)
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
partial <- identical(commandArgs(trailingOnly = TRUE), "partial")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/gencode_latest")
dir_a <- file.path(dir_d, "21_all_auc")
dir_out <- file.path(dir_d, "23_compare_all_auc")
key <- c("organism", "source", "project", "sample")

files <- list.files(dir_a, "^auc[.][0-9]+[.]tsv$", full.names = TRUE)
if (partial) files <- c(files, list.files(list.files(dir_a, "^tmp", full.names = TRUE), "[.]done$", full.names = TRUE))
message(length(files), " files with total coverages")
auc <- rbindlist(mclapply(files, fread, header = FALSE, sep = "\t", na.strings = "NA", colClasses = list(character = 1:4, numeric = 5:8), mc.cores = cores))
setnames(auc, c(key, "auc", "errors", "status", "seconds"))
samples <- fread(cmd = sprintf("zcat '%s'", file.path(dir_d, "15_list_samples/bigwigs.tsv.gz")), sep = "\t", colClasses = "character")
if (!partial) stopifnot(length(files) == 400, nrow(auc) == nrow(samples))
stopifnot(!anyDuplicated(auc, by = key))
s <- merge(auc, samples, by = key)
stopifnot(nrow(s) == nrow(auc))
message(nrow(s), " samples of ", uniqueN(s$project), " projects, ", round(sum(s$seconds) / 3600), " core hours")

## A few files may not have all the columns
p <- unique(s[, .(organism, source, project)])
p[, f := file.path(dir_d, "22_get_recount_qc", organism, sprintf("%s.recount_qc.%s.MD.gz", source, project))]
message("Projects without recount_qc: ", sum(!file.exists(p$f)))
p <- p[file.exists(f)]
qc <- mclapply(seq_len(nrow(p)), function(i) {
    x <- fread(cmd = sprintf("zcat '%s'", p$f[i]), sep = "\t", quote = "", colClasses = "character", header = TRUE)
    if (!all(c("external_id", "bc_auc.all_reads_all_bases") %in% names(x))) stop("columns of ", p$f[i])
    x[, .(organism = p$organism[i], source = p$source[i], project = p$project[i], sample = external_id, qc = as.numeric(bc_auc.all_reads_all_bases))]
}, mc.cores = cores)
bad <- vapply(qc, inherits, logical(1), "try-error")
if (any(bad)) stop(sum(bad), " recount_qc files not read, such as ", p$f[which(bad)[1]], ": ", qc[[which(bad)[1]]])
qc <- rbindlist(qc)
stopifnot(!anyDuplicated(qc, by = key))
s <- merge(s, qc, by = key, all.x = TRUE)

s[, rel_diff := fifelse(auc == qc, 0, abs(auc - qc) / pmax(auc, qc))]
s[, result := fcase(
    is.na(auc) | errors > 0 | status != 0, "not read by megadepth",
    is.na(qc), "no recount_qc",
    auc == qc, "equal",
    qc == 0, "recount_qc is 0",
    auc == 0, "BigWig is empty",
    rel_diff < 1e-6, "rounding",
    default = "different"
)]
summary <- dcast(s, organism + source + from ~ result, value.var = "sample", fun.aggregate = length)
print(summary)
d <- s[result != "equal", c(key, "run", "from", "result", "auc", "qc", "rel_diff", "errors", "status", "where"), with = FALSE][order(organism, source, project, sample)]
message(nrow(d), " samples that are not equal, in ", uniqueN(d$project), " projects:")
print(d[, .(samples = .N, projects = uniqueN(project), median_rel_diff = median(rel_diff), max_rel_diff = max(rel_diff)), by = .(organism, source, result)])
print(head(d[order(result), !c("where", "source")], 60), nrows = 60)
if (!partial) {
    dir.create(dir_out, showWarnings = FALSE)
    fwrite(summary, file.path(dir_out, "summary.tsv"), sep = "\t")
    fwrite(d, file.path(dir_out, "different.tsv"), sep = "\t")
    fwrite(s[, !"where"], file.path(dir_out, "samples.tsv.gz"), sep = "\t")
}
