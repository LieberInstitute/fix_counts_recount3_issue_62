## gencode_latest_counts_plan.md, step 2.1: compares the G026 or M023 counts of a
## pilot project, made from its BigWig files (16_count_projects.sh old), with
## the published ones (see 17_compare_published.sh).
##
## The sums can only differ where a BigWig file, which stores the coverage of
## each base as a 32-bit float, cannot store it exactly (above 2^24).
##
## Usage: Rscript 17_compare_published.R <organism> <source> <project>
## Writes 1 row per sample and type (gene, exon) in
## processed-data/gencode_latest/17_compare_published/<organism>.<source>.<project>.tsv

library("data.table")
setDTthreads(4)

args <- commandArgs(trailingOnly = TRUE)
org <- args[1]
src <- args[2]
p <- args[3]
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/gencode_latest")
dir_out <- file.path(dir_d, "17_compare_published")
id <- if (org == "human") "G026" else "M023"
lo <- substring(p, nchar(p) - 1)

read_header <- function(f) strsplit(readLines(f, n = 3)[3], "\t")[[1]]
res <- rbindlist(lapply(c("gene", "exon"), function(type) {
    name <- sprintf("%s.%s_sums.%s.%s.gz", src, type, p, id)
    f_new <- file.path(dir_d, "16_count_projects/old", org, "data_sources", src, paste0(type, "_sums"), lo, p, name)
    f_pub <- file.path(dir_out, "published", org, name)
    h_new <- read_header(f_new)
    h_pub <- read_header(f_pub)
    stopifnot(h_new[1] == h_pub[1])
    samples <- intersect(h_pub[-1], h_new[-1])
    message(type, ": ", length(h_pub) - 1, " published samples, ", length(h_new) - 1, " new, ", length(samples), " in both")
    ids <- function(f) fread(f, skip = 2, header = TRUE, select = 1, sep = "\t")[[1]]
    ids_new <- ids(f_new)
    if (!identical(ids_new, ids(f_pub))) stop("different ", type, " ids")
    if (!length(samples)) return(NULL)
    rbindlist(lapply(split(samples, ceiling(seq_along(samples) / 50)), function(s) {
        new <- fread(f_new, skip = 2, header = TRUE, select = s, sep = "\t", colClasses = "numeric")
        pub <- fread(f_pub, skip = 2, header = TRUE, select = s, sep = "\t", colClasses = "numeric")
        rbindlist(lapply(s, function(k) {
            d <- abs(new[[k]] - pub[[k]])
            i <- which(d > 0)
            data.table(
                organism = org, source = src, project = p, sample = k, type = type,
                rows = length(d), nonzero = sum(pub[[k]] > 0), differ = length(i),
                differ_below_2_24 = sum(pmax(new[[k]], pub[[k]])[i] < 2^24),
                max_diff = max(d), max_rel_diff = if (length(i)) max(d[i] / pmax(new[[k]], pub[[k]])[i]) else 0,
                worst = if (length(i)) ids_new[which.max(d)] else "",
                sum_published = sum(pub[[k]]), sum_new = sum(new[[k]]),
                published_only = length(setdiff(h_pub[-1], h_new[-1])), new_only = length(setdiff(h_new[-1], h_pub[-1]))
            )
        }))
    }))
}))
fwrite(res, file.path(dir_out, sprintf("%s.%s.%s.tsv", org, src, p)), sep = "\t")
print(res[, .(
    samples = .N, equal = sum(differ == 0), differ = sum(differ), differ_below_2_24 = sum(differ_below_2_24),
    max_diff = max(max_diff), max_rel_diff = max(max_rel_diff)
), by = type])
