## Check the published junctions of SRR6757165 (SRP133209), whose STAR
## junction file (sjout) in the backups is cut off in chr7 and ends with a
## glued line (../03_per_run/05_summarize_scan.R). Compares, by chromosome:
## * the published junctions of the sample (SRP133209 ALL.MM, ALL.RR and
##   ALL.ID files from the recount3 AWS mirror, downloaded by this script),
## * the junctions of its sjout file,
## * the reads with junctions of its bamcount_jx file (one line per read,
##   written by bamcount from the BAM file),
## and the share of published junction reads after chr7 in the other 35
## samples of the project. It also matches the published junctions of the
## sample with the lines of its sjout file, to see which sjout column the
## published counts come from and what was published for the glued line.
##
## Results, in processed-data/human/02_junctions/02_cut_sjout_sample/:
## * by_chromosome.tsv: for each chromosome of the STAR index with any
##   junction, the published junctions and reads of the sample, the sjout
##   lines and unique and multimapping reads, and the bamcount_jx reads.
## * project_samples.tsv: for each sample of SRP133209, its published
##   junction reads and the share in chromosomes after chr7.
## The downloaded files are in published/, which git ignores.
##
## Run it from this directory: Rscript 02_cut_sjout_sample.R
## At JHPCE, run it on a compute node with: module load conda_R/4.6

## Load required packages first
library("here") ## for using relative paths across the whole project
library("data.table") ## for reading and summarizing the tables
library("Matrix") ## for reading the Matrix Market file
library("sessioninfo") ## for reproducibility information

project <- "SRP133209"
run <- "SRR6757165"
rail_id <- 2501814L
attempt_dir <- "/dcs04/hansen/data/recount3/human_tranche_backups/sra_human_v3_9/09/SRP133209/65/SRR6757165/sra_human_v3_91_in19077_att0"
prefix <- file.path(attempt_dir, paste0(run, "!", project, "!hg38!sra"))

dir_out <- here("processed-data", "human", "02_junctions", "02_cut_sjout_sample")
dir_pub <- file.path(dir_out, "published")
dir.create(dir_pub, showWarnings = FALSE, recursive = TRUE)
chr_names <- readLines(here("raw-data", "recount3", "monorail-external", "hg38", "star_idx", "chrName.txt"))

## Published junction files of the project
url <- paste0(
    "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/junctions/",
    substr(project, nchar(project) - 1, nchar(project)), "/", project, "/sra.junctions.", project, ".ALL."
)
for (type in c("MM", "RR", "ID")) {
    f <- file.path(dir_pub, paste0("sra.junctions.", project, ".ALL.", type, ".gz"))
    if (!file.exists(f)) download.file(paste0(url, type, ".gz"), f, mode = "wb")
}
ids <- fread(file.path(dir_pub, paste0("sra.junctions.", project, ".ALL.ID.gz")))
rr <- fread(file.path(dir_pub, paste0("sra.junctions.", project, ".ALL.RR.gz")))
mm <- readMM(file.path(dir_pub, paste0("sra.junctions.", project, ".ALL.MM.gz")))
stopifnot(nrow(mm) == nrow(rr), ncol(mm) == nrow(ids))
col <- which(ids$rail_id == rail_id)
stopifnot(length(col) == 1)
message("Junctions: ", nrow(rr), ", samples: ", ncol(mm), ", column of ", run, ": ", col)

rr[, count := mm[, col]]
pub <- rr[count > 0]
pub[, chr_pos := match(chromosome, chr_names)]
message("Published junctions of ", run, ": ", nrow(pub), " with ", sum(pub$count), " reads; last chromosome: ", chr_names[max(pub$chr_pos)])

## sjout file (the glued last line has more than 9 fields)
sj_lines <- readLines(pipe(paste0("zstd -dc '", prefix, ".sjout.zst'")))
sj_fields <- strsplit(sj_lines, "\t", fixed = TRUE)
message("sjout lines: ", length(sj_lines), ", with 9 fields: ", sum(lengths(sj_fields) == 9))
print(sj_lines[lengths(sj_fields) != 9])
sj <- rbindlist(lapply(sj_fields, function(x) as.list(x[1:9])))
setnames(sj, c("chromosome", "start", "end", "strand", "motif", "annotated", "unique", "multi", "overhang"))
sj[, c("start", "end", "unique", "multi") := lapply(.SD, as.integer), .SDcols = c("start", "end", "unique", "multi")]

## bamcount_jx reads by chromosome
jx <- fread(cmd = paste0("zstd -dc '", prefix, ".bamcount_jx.tsv.zst' | cut -f 1 | sort | uniq -c | awk '{ print $2 \"\\t\" $1 }'"),
    header = FALSE, col.names = c("chromosome", "bamcount_jx_reads")
)

## Published counts against the sjout columns
m <- merge(pub[, .(chromosome, start, end, count)], sj[, .(chromosome, start, end, unique, multi)],
    by = c("chromosome", "start", "end"), all = TRUE
)
message("Published junctions not in the sjout file: ", m[is.na(unique), .N], ", sjout lines not published: ", m[is.na(count), .N])
both <- m[!is.na(count) & !is.na(unique)]
message(
    "Of the ", nrow(both), " junctions in both, published count equals sjout unique + multi for ",
    both[, sum(count == unique + multi)], ", unique for ", both[, sum(count == unique)]
)
message("Published count of the glued last junction (chr7:99409246-99410036):")
print(m[chromosome == "chr7" & start == 99409246 & end == 99410036])

## By chromosome
by_chr <- Reduce(function(a, b) merge(a, b, by = "chromosome", all = TRUE), list(
    pub[, .(published_junctions = .N, published_reads = sum(count)), by = chromosome],
    sj[, .(sjout_lines = .N, sjout_unique = sum(unique), sjout_multi = sum(multi, na.rm = TRUE)), by = chromosome],
    jx
))
by_chr[, chr_pos := match(chromosome, chr_names)]
setorder(by_chr, chr_pos)
for (j in setdiff(names(by_chr), "chromosome")) set(by_chr, which(is.na(by_chr[[j]])), j, 0L)
fwrite(by_chr, file.path(dir_out, "by_chromosome.tsv"), sep = "\t")
print(by_chr[chr_pos <= 25], nrows = 30)

## The other samples of the project: share of published junction reads after chr7
after <- rr[, match(chromosome, chr_names) > match("chr7", chr_names)]
samples <- data.table(
    rail_id = ids$rail_id,
    published_reads = colSums(mm),
    published_reads_after_chr7 = colSums(mm[after, , drop = FALSE])
)
samples[, share_after_chr7 := round(published_reads_after_chr7 / published_reads, 4)]
samples[, is_cut_sample := seq_len(.N) == col]
fwrite(samples, file.path(dir_out, "project_samples.tsv"), sep = "\t")
print(samples[order(share_after_chr7)])

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
