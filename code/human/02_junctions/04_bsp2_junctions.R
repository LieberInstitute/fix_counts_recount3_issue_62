## Step 1.4 of human_plan.md: the junction files of BSP2_DLPFC and BSP2_HIPPO
## (LIBD), whose ALL.ID files have rail ids that are not in their metadata
## (22 and 10, ../01_published), and which share 291 rail ids for different
## samples.
##
## Uses the published ALL.ID, ALL.RR and ALL.MM junction files and the
## recount_project and recount_qc metadata of the 2 projects, downloaded
## (1.04 GB) to processed-data/human/02_junctions/04_bsp2/published/ (not in
## git) with:
##   B=https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/LIBD
##   for each project (lo FC or PO): $B/junctions/<lo>/<project>/LIBD.junctions.<project>.ALL.{MM,RR,ID}.gz
##   and $B/metadata/<lo>/<project>/LIBD.{recount_project,recount_qc}.<project>.MD.gz
##
## Writes, to processed-data/human/02_junctions/04_bsp2/:
## * columns.tsv: for every column of each ALL.MM file, its rail id in
##   ALL.ID (if any), its sample in the metadata of either project, its
##   junctions and reads, and the junction_count and junction_coverage of the
##   recount_qc of its project
## * matching.tsv: how many metadata samples have junction totals equal to
##   their recount_qc junction_count and junction_coverage, with the columns
##   matched as recount3::create_rse() does, and with the rail ids matched to
##   the columns that have counts
## * shared_rails.tsv: for the rail ids in the ALL.ID files of both projects,
##   how many of their junction counts are the same in the 2 files
##
## Run from this directory, on a compute node with 64 GB:
##   module load conda_R/4.6; Rscript 04_bsp2_junctions.R

library("here")
library("data.table")
library("sessioninfo")

dir_in <- here("processed-data", "human", "02_junctions", "04_bsp2", "published")
dir_out <- here("processed-data", "human", "02_junctions", "04_bsp2")
projects <- c("BSP2_DLPFC", "BSP2_HIPPO")

read_mm <- function(p) {
    f <- file.path(dir_in, paste0("LIBD.junctions.", p, ".ALL.MM.gz"))
    hdr <- readLines(gzfile(f), n = 5)
    dims <- as.numeric(strsplit(hdr[!grepl("^%", hdr)][1], "\t| ")[[1]])
    mm <- fread(cmd = paste("zcat", f, "| grep -v '^%' | tail -n +2"), header = FALSE, col.names = c("i", "j", "x"))
    list(dims = dims, mm = mm)
}

md <- rbindlist(lapply(projects, function(p) {
    x <- fread(file.path(dir_in, paste0("LIBD.recount_project.", p, ".MD.gz")), select = c("rail_id", "external_id"))
    q <- fread(file.path(dir_in, paste0("LIBD.recount_qc.", p, ".MD.gz")))
    q <- q[, intersect(c("rail_id", "junction_count", "junction_coverage", "star.number_of_splices:_total"), names(q)), with = FALSE]
    x <- merge(x, q, by = "rail_id", all.x = TRUE)
    x[, project := p]
    x
}))
message("Metadata samples: ", nrow(md), "; rail ids in both projects: ", md[, sum(duplicated(rail_id))])

res <- list()
jx <- list()
for (p in projects) {
    ids <- fread(file.path(dir_in, paste0("LIBD.junctions.", p, ".ALL.ID.gz")))$rail_id
    rr <- fread(file.path(dir_in, paste0("LIBD.junctions.", p, ".ALL.RR.gz")), select = c("chromosome", "start", "end", "strand"))
    m <- read_mm(p)
    message(p, ": ALL.MM ", paste(m$dims, collapse = " x "), " (junctions, columns, entries); ALL.ID ", length(ids), " rail ids; ALL.RR ", nrow(rr), " junctions; entries read ", nrow(m$mm), "; columns with entries ", uniqueN(m$mm$j), " (max ", max(m$mm$j), ")")
    tot <- m$mm[, .(junctions = .N, reads = sum(as.numeric(x))), by = j]
    cols <- data.table(project = p, j = seq_len(m$dims[2]))
    cols[, rail_id := ids[j]]
    cols <- merge(cols, tot, by = "j", all.x = TRUE)
    cols <- merge(cols, md[project == p, .(rail_id, sample_here = external_id, qc_junction_count = junction_count, qc_junction_coverage = junction_coverage)], by = "rail_id", all.x = TRUE)
    cols <- merge(cols, md[project != p, .(rail_id, sample_other = external_id)], by = "rail_id", all.x = TRUE)
    setorder(cols, j)
    res[[p]] <- cols
    m$mm[, rail_id := ids[j]]
    m$mm[, key := paste(rr$chromosome[i], rr$start[i], rr$end[i], rr$strand[i], sep = ":")]
    jx[[p]] <- m$mm[!is.na(rail_id), .(rail_id, key, x)]
}
cols <- rbindlist(res)
fwrite(cols, file.path(dir_out, "columns.tsv"), sep = "\t")

message("\nColumns by whether they have a rail id and a sample:")
print(cols[, .N, by = .(project, has_rail = !is.na(rail_id), has_entries = !is.na(junctions), sample_here = !is.na(sample_here), sample_other = !is.na(sample_other))])
message("\nMetadata samples: published junction totals against recount_qc:")
print(cols[!is.na(sample_here), .(
    samples = .N,
    junction_count_equal = sum(junctions == qc_junction_count, na.rm = TRUE),
    junction_coverage_equal = sum(reads == qc_junction_coverage, na.rm = TRUE),
    no_entries = sum(is.na(junctions))
), by = project])
print(head(cols[!is.na(sample_here) & (is.na(reads) | reads != qc_junction_coverage)], 20))

## recount3::create_rse() takes column k of ALL.MM for the k-th rail id of
## ALL.ID (create_rse_manual.R). Here, the ALL.MM files have more columns than
## ALL.ID has rail ids (500 and 452, the RNums of the BrainSeq Phase 2 run
## lists, against 420 and 406), and only as many columns have counts. Compare
## both ways of matching the rail ids with the recount_qc totals:
## * recount3: rail id k of ALL.ID is column k
## * columns with counts: rail id k of ALL.ID is the k-th column with counts
matching <- rbindlist(lapply(projects, function(p) {
    x <- cols[project == p]
    ids <- x[!is.na(rail_id)][order(j), rail_id]
    e <- x[!is.na(junctions)][order(j), .(j, junctions, reads)]
    e[, rail_id := ids]
    q <- md[project == p, .(rail_id, external_id, junction_count, junction_coverage)]
    r3 <- merge(q, x[, .(rail_id, junctions, reads)], by = "rail_id", all.x = TRUE)
    wc <- merge(q, e[, .(rail_id, junctions, reads)], by = "rail_id", all.x = TRUE)
    eq <- function(y) y[, !is.na(junctions) & junctions == junction_count & reads == junction_coverage]
    data.table(
        project = p, samples = nrow(q),
        recount3_equal_qc = sum(eq(r3)), recount3_empty_column = r3[, sum(is.na(junctions))],
        columns_with_counts_equal_qc = sum(eq(wc))
    )
}))
fwrite(matching, file.path(dir_out, "matching.tsv"), sep = "\t")
message("\nJunction totals of the metadata samples against recount_qc, by how the columns are matched:")
print(matching)

## Rail ids in the ALL.ID files of both projects
shared <- intersect(jx[["BSP2_DLPFC"]]$rail_id, jx[["BSP2_HIPPO"]]$rail_id)
both <- merge(jx[["BSP2_DLPFC"]][rail_id %in% shared], jx[["BSP2_HIPPO"]][rail_id %in% shared],
    by = c("rail_id", "key"), all = TRUE, suffixes = c("_dlpfc", "_hippo"))
sr <- both[, .(
    junctions_dlpfc = sum(!is.na(x_dlpfc)), junctions_hippo = sum(!is.na(x_hippo)),
    junctions_both = sum(!is.na(x_dlpfc) & !is.na(x_hippo)),
    same_count = sum(x_dlpfc == x_hippo, na.rm = TRUE)
), by = rail_id]
sr <- merge(sr, md[project == "BSP2_DLPFC", .(rail_id, sample_dlpfc = external_id)], by = "rail_id", all.x = TRUE)
sr <- merge(sr, md[project == "BSP2_HIPPO", .(rail_id, sample_hippo = external_id)], by = "rail_id", all.x = TRUE)
fwrite(sr, file.path(dir_out, "shared_rails.tsv"), sep = "\t")
message("\nRail ids in both ALL.ID files: ", nrow(sr))
print(summary(sr[, .(junctions_dlpfc, junctions_hippo, junctions_both, same_count)]))
print(head(sr, 10))

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
