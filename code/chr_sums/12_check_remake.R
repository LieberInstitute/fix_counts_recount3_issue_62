## Checks the new files of 11_remake.sh:
## 1. Every project has its files, and the values changed only in the rows after
##    the point where the 2020 table changes from one sample to the next:
##    chr5:34,905,263 in tranche 4 (then chr6 to chr9, X, Y and M), chrY:25,455,294
##    in tranche 9, and chrY:90,422,417 in mouse tranche 8. The samples that change
##    must be the ones that the previous checks found.
## 2. In the projects of the pilot of gencode_latest_counts_plan.md, the new files
##    have the counts that 16_count_project.R made from the BigWig files.
## 04_compare.R (set remade_2) also compares all the sums by chromosome.
##
## Usage: Rscript 12_check_remake.R
## Writes, in processed-data/chr_sums/12_check_remake: summary.tsv (by set and
## annotation), unexpected.tsv, samples.tsv, and pilot.tsv

library("data.table")
setDTthreads(4)
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/chr_sums")
dir_r <- file.path(dir_d, "11_remake")
dir_out <- file.path(dir_d, "12_check_remake")
dir.create(dir_out, showWarnings = FALSE)

projects <- fread(file.path(dir_r, "projects.tsv"), header = FALSE, sep = "\t", col.names = c("organism", "project", "set", "samples", "published"))
projects[, changes := file.path(dir_r, "changes", paste0(organism, ".", project, ".tsv"))]
message(sum(file.exists(projects$changes)), " of ", nrow(projects), " projects made")
projects <- projects[file.exists(changes)]
files <- data.table(f = list.files(file.path(dir_r, "release"), "\\.gz$", recursive = TRUE))
files[, project := basename(dirname(f))]
## Not the gene files of SRP076277 (17_remake_genes.sh), which has its own checks
files <- files[project %in% projects$project]
n <- files[projects, on = "project", .N, by = .EACHI]$N
stopifnot(all(n == ifelse(projects$organism == "human", 6L, 2L)), sum(n) == nrow(files))
message(nrow(files), " files")

ch <- rbindlist(lapply(seq_len(nrow(projects)), function(i) {
    x <- fread(projects$changes[i], sep = "\t", colClasses = list(character = 1:3, integer = 4:6, numeric = 7:8))
    if (nrow(x)) x[, `:=`(set = projects$set[i], project = projects$project[i])]
    x
}), fill = TRUE)
## Rows can start before the point if some of their disjoint exons are after it, so
## their end is what has to be after it (for genes and exons)
ch[, expected := (set == "tranche4" & (chr %in% paste0("chr", c(6:9, "X", "Y", "M")) | (chr == "chr5" & start > 34500000L))) |
    (set == "tranche9" & chr == "chrY" & start >= 25000000L) |
    (set == "mouse8" & chr == "chrY" & start >= 90300000L)]
print(ch[, .(projects = uniqueN(project), samples = uniqueN(sample), rows = sum(as.numeric(rows_changed)), first_start = min(start), last_end = max(end)), by = .(set, annotation, chr, expected)][order(set, annotation, chr)], nrows = 200)
fwrite(ch[expected == FALSE], file.path(dir_out, "unexpected.tsv"), sep = "\t")
message(sum(!ch$expected), " unexpected changes")
fwrite(ch[, .(projects = uniqueN(project), samples = uniqueN(sample), rows = sum(as.numeric(rows_changed))), by = .(set, annotation)], file.path(dir_out, "summary.tsv"), sep = "\t")

## The samples that the previous checks found
found <- rbind(
    fread(file.path(dir_d, "04_compare/before_fix.human.samples.tsv.gz"))[, .(set = "tranche4", project, sample)],
    fread(file.path(main, "processed-data/human/08_chrY_exons/03_compare/samples.9.tsv.gz"), na.strings = "NA")[differ > 0, .(set = "tranche9", project, sample = run)],
    fread(file.path(dir_d, "04_compare/published.mouse.samples.tsv.gz"))[project %in% projects[set == "mouse8", project], .(set = "mouse8", project, sample)]
)
found <- unique(found)[project %in% projects$project]
changed <- unique(ch[, .(set, project, sample)])
s <- merge(found[, found := TRUE], changed[, changed := TRUE], by = c("set", "project", "sample"), all = TRUE)
message("Samples found by the previous checks, and changed:")
print(s[, .N, by = .(set, found, changed)])
fwrite(s, file.path(dir_out, "samples.tsv"), sep = "\t", na = "FALSE")

## The BigWig counts of the pilot
old <- file.path(main, "processed-data/gencode_latest/16_count_projects/old")
f <- files$f[file.exists(file.path(old, files$f))]
pilot <- rbindlist(lapply(f, function(x) {
    a <- fread(file.path(dir_r, "release", x), skip = 2, sep = "\t", header = TRUE)
    b <- fread(file.path(old, x), skip = 2, sep = "\t", header = TRUE)
    stopifnot(identical(a[[1]], b[[1]]), setequal(names(a), names(b)))
    s <- names(a)[-1]
    d <- vapply(s, function(i) sum(a[[i]] != b[[i]]), 1)
    w <- unique(unlist(lapply(s, function(i) a[[1]][a[[i]] != b[[i]]])))
    data.table(file = basename(x), rows = nrow(a), samples = length(s), samples_differ = sum(d > 0), rows_differ = length(w), examples = paste(head(w, 5), collapse = " "))
}))
print(pilot)
fwrite(pilot, file.path(dir_out, "pilot.tsv"), sep = "\t")
