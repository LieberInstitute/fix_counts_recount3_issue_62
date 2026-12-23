## Compares the sums by chromosome of the published or remade files
## (02_published.sh) with those of the per-run files (03_per_run.sh).
##
## Usage: Rscript 04_compare.R <set of files> <organism> <sets of samples, separated by commas>
## Writes, in processed-data/chr_sums/04_compare/<set>.<organism>:
## * .projects.tsv: for each file with differences, the number of samples with
##   different sums, and the chromosomes
## * .samples.tsv.gz: 1 row per sample, type and chromosome that differs
## * .summary.tsv: files, samples compared, and samples not compared

library("data.table")
setDTthreads(4)
args <- commandArgs(trailingOnly = TRUE)
set <- args[1]
org <- args[2]
run_sets <- strsplit(args[3], ",")[[1]]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/chr_sums")
dir_out <- file.path(dir_d, "04_compare")
dir.create(dir_out, showWarnings = FALSE)
groups <- fread(file.path(dir_d, "00_rows", paste0(org, ".groups.tsv")))$name
G <- length(groups)

files <- fread(file.path(dir_d, "01_list_files", paste0(set, ".tsv")), header = FALSE, col.names = c("organism", "source", "project", "type", "where"))[organism == org]
dir_pub <- file.path(dir_d, "02_published", set)
files[, done := file.exists(file.path(dir_pub, paste(org, source, type, project, "tsv", sep = ".")))]
message(sum(files$done), " of ", nrow(files), " files read")

per_run <- rbindlist(lapply(run_sets, function(s) {
    f <- list.files(file.path(dir_d, "03_per_run"), sprintf("^%s\\.%s\\.[0-9]+\\.tsv\\.gz$", s, org), full.names = TRUE)
    message(s, ": ", length(f), " per-run files")
    rbindlist(lapply(f, fread, header = FALSE, sep = "\t", colClasses = list(character = 1:3, numeric = seq_len(2 * G) + 3)))
}))
setnames(per_run, c("project", "sample", "status", paste0("exon.", groups), paste0("gene.", groups)))
stopifnot(!anyDuplicated(per_run[, .(project, sample)]))
message("Samples by status of their per-run file:")
print(per_run[, .N, by = status])

## The file is empty when no read aligned, so all the sums should be 0
per_run[status == "empty", status := "ok"]

res <- lapply(unique(files$type), function(ty) {
    pub <- fread(
        cmd = sprintf("find '%s' -maxdepth 1 -name '%s.*.%s.*.tsv' -exec cat {} +", dir_pub, org, ty), header = FALSE, sep = "\t",
        colClasses = list(character = 1:3, numeric = seq_len(G) + 3), col.names = c("source", "project", "sample", groups)
    )
    stopifnot(!anyDuplicated(pub[, .(source, project, sample)]))
    m <- match(paste(pub$project, pub$sample), paste(per_run$project, per_run$sample))
    ok <- !is.na(m) & per_run$status[m] == "ok"
    A <- as.matrix(pub[ok, ..groups])
    B <- as.matrix(per_run[m[ok], paste0(ty, ".", groups), with = FALSE])
    w <- which(A != B, arr.ind = TRUE)
    d <- data.table(pub[ok, .(source, project, sample)][w[, 1]], type = ty, chr = groups[w[, 2]], published = A[w], expected = B[w])
    list(d = d, s = data.table(type = ty, files = uniqueN(pub[, .(source, project)]), samples = nrow(pub), compared = sum(ok), without_per_run = sum(is.na(m)), bad_per_run = sum(!is.na(m) & !ok), projects_differ = uniqueN(d$project), samples_differ = uniqueN(d[, .(project, sample)])))
})
summary <- rbindlist(lapply(res, `[[`, "s"))
d <- rbindlist(lapply(res, `[[`, "d"))
d[, rel_diff := abs(published - expected) / pmax(published, expected)]
print(summary)
out <- function(x) file.path(dir_out, paste0(set, ".", org, ".", x))
fwrite(summary, out("summary.tsv"), sep = "\t")
fwrite(d, out("samples.tsv.gz"), sep = "\t")
p <- d[, .(samples = uniqueN(sample), max_diff = max(abs(published - expected)), max_rel_diff = max(rel_diff), chromosomes = paste(intersect(groups, chr), collapse = ",")), by = .(source, project, type)]
fwrite(p, out("projects.tsv"), sep = "\t")
message("Differences by chromosome:")
print(d[, .(projects = uniqueN(project), samples = uniqueN(paste(project, sample)), median_rel_diff = median(rel_diff), max_rel_diff = max(rel_diff)), by = .(type, chr)], nrows = 100)
print(head(p[order(-samples)], 40))
