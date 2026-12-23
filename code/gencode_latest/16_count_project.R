## gencode_latest_counts_plan.md, phases 2 and 3: gene and exon counts of one
## project, in the format of recount3 (see 16_count_projects.sh).
##
## For each sample, megadepth sums the all.bw file over the disjoint exons of a
## set of annotations (14_count_maps.R), and the sum of each exon and gene is
## the sum of its disjoint exons. Samples are processed in chunks, whose columns
## are pasted at the end, so the memory does not depend on the project size.
##
## Usage: Rscript 16_count_project.R <set> <organism> <source> <project> <output folder>
## Writes, in <output folder>/<organism>/data_sources/<source>:
##   {gene,exon}_sums/<project lo>/<project>/<source>.{gene,exon}_sums.<project>.<annotation>.gz
## and <output folder>/checks/<organism>.<source>.<project>.tsv, with 1 row per
## sample: the sum over all the disjoint exons, and the seconds of megadepth.

library("data.table")
library("parallel")
setDTthreads(1)

args <- commandArgs(trailingOnly = TRUE)
names(args) <- c("set", "organism", "source", "project", "out")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/gencode_latest")
sif <- file.path(main, "processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif")
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))
chunk_size <- 100
tmp <- tempfile("count_")
dir.create(tmp)
options(scipen = 999)

maps <- readRDS(file.path(dir_d, "14_count_maps", paste0(args["set"], ".rds")))
bed <- file.path(tmp, "disjoint.bed")
stopifnot(file.copy(file.path(dir_d, "14_count_maps", paste0(args["set"], ".bed")), bed))
n_pieces <- length(readLines(bed))

samples <- fread(
    cmd = sprintf("zcat '%s'", file.path(dir_d, "15_list_samples/bigwigs.tsv.gz")), sep = "\t"
)[organism == args["organism"] & source == args["source"] & project == args["project"]]
stopifnot(nrow(samples) > 0, !anyDuplicated(samples$sample))
message(Sys.time(), " ", args["project"], ": ", nrow(samples), " samples, ", cores, " cores")

find_bigwig <- function(where) {
    if (grepl("\\.bw$", where)) return(where)
    f <- list.files(where, pattern = "[.]all[.]bw([.]zst)?$", full.names = TRUE)
    f <- f[file.size(f) > 0]
    bw <- grep("\\.bw$", f, value = TRUE)
    if (length(bw)) f <- bw
    if (length(f) != 1) stop(length(f), " BigWig files in ", where)
    f
}
sum_sample <- function(i) {
    f <- find_bigwig(samples$where[i])
    local <- file.path(tmp, paste0("s", i))
    on.exit(unlink(paste0(local, c(".bw", ".sums", ".log"))))
    if (grepl("\\.zst$", f)) {
        if (system2("zstd", c("-dcq", shQuote(f)), stdout = paste0(local, ".bw"), stdin = "/dev/null") != 0) stop("zstd failed: ", f)
        f <- paste0(local, ".bw")
    }
    t0 <- proc.time()[["elapsed"]]
    status <- system2("singularity", c(
        "exec", "-B", shQuote(tmp), "-B", shQuote(dirname(f)), shQuote(sif),
        "/recount-unify/rejoin/megadepth120", shQuote(f), "--annotation", shQuote(bed), "--sums-only"
    ), stdout = paste0(local, ".sums"), stderr = paste0(local, ".log"), stdin = "/dev/null")
    if (status != 0) stop("megadepth failed: ", f, "\n", paste(tail(readLines(paste0(local, ".log")), 5), collapse = "\n"))
    ## megadepth ends with status 0 when parts of the BigWig file cannot be read, and
    ## their sums are 0 or incomplete (SRR3647494, code/chr_sums/14_check_bigwig.sh)
    errors <- grep("error", readLines(paste0(local, ".log")), ignore.case = TRUE, value = TRUE)
    if (length(errors)) stop("megadepth could not read all of ", f, ": ", length(errors), " errors such as ", errors[1])
    x <- fread(paste0(local, ".sums"), header = FALSE)[[1]]
    if (length(x) != n_pieces || anyNA(x)) stop("wrong number of sums: ", f)
    cs <- c(0, cumsum(as.numeric(x)))
    range_sums <- function(r) cs[r$last + 1L] - cs[r$first]
    list(
        sums = lapply(maps, function(m) {
            list(
                gene = diff(c(0, c(0, cumsum(range_sums(m$block)))[m$gene_last_block + 1L])),
                exon = range_sums(m$exon)
            )
        }),
        check = data.table(
            run = samples$run[i], sample = samples$sample[i], bytes = file.size(f), sum_disjoint = cs[length(cs)],
            max_piece = max(x), seconds = proc.time()[["elapsed"]] - t0
        )
    )
}

chunks <- split(seq_len(nrow(samples)), ceiling(seq_len(nrow(samples)) / chunk_size))
checks <- list()
types <- c("gene", "exon")
chunk_file <- function(id, type, k) file.path(tmp, sprintf("%s.%s.%06d.tsv.gz", id, type, k))
for (k in seq_along(chunks)) {
    res <- mclapply(chunks[[k]], function(i) try(sum_sample(i)), mc.cores = cores, mc.preschedule = FALSE)
    bad <- vapply(res, function(r) is.null(r) || inherits(r, "try-error"), logical(1))
    if (any(bad)) {
        print(res[bad])
        stop(sum(bad), " samples failed: ", paste(samples$run[chunks[[k]]][bad], collapse = " "))
    }
    checks[[k]] <- rbindlist(lapply(res, `[[`, "check"))
    for (id in names(maps)) {
        for (type in types) {
            m <- lapply(res, function(r) r$sums[[id]][[type]])
            names(m) <- samples$sample[chunks[[k]]]
            fwrite(m, chunk_file(id, type, k), sep = "\t", quote = FALSE, nThread = cores, compress = "gzip", compressLevel = 1L)
        }
    }
    message(Sys.time(), " chunk ", k, " of ", length(chunks))
}

lo <- function(x) substring(x, nchar(x) - 1)
write_counts <- function(id, type) {
    ids <- file.path(tmp, paste(id, type, "ids", sep = "."))
    writeLines(c(
        if (type == "gene") "gene_id" else "chromosome|start_1base|end_1base|strand",
        maps[[id]][[paste0(type, "_ids")]]
    ), ids)
    head <- file.path(tmp, paste(id, type, "head", sep = "."))
    writeLines(c(paste0("##annotation=", id), paste0("##date.generated=", format(Sys.time()))), head)
    d <- file.path(args["out"], args["organism"], "data_sources", args["source"], paste0(type, "_sums"), lo(args["project"]), args["project"])
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
    f <- file.path(d, sprintf("%s.%s_sums.%s.%s.gz", args["source"], type, args["project"], id))
    chunk_files <- vapply(seq_along(chunks), function(k) chunk_file(id, type, k), "")
    cmd <- sprintf(
        "set -o pipefail; { cat %s; paste %s %s; } | pigz -p %d > %s && mv %s %s",
        head, ids, paste(sprintf("<(zcat %s)", chunk_files), collapse = " "), cores, shQuote(paste0(f, ".tmp")), shQuote(paste0(f, ".tmp")), shQuote(f)
    )
    script <- file.path(tmp, "paste.sh")
    writeLines(cmd, script)
    if (system2("bash", script) != 0) stop("could not write ", f)
    unlink(c(chunk_files, ids, head))
    message(basename(f), ": ", file.size(f), " bytes")
}
for (id in names(maps)) for (type in types) write_counts(id, type)

d <- file.path(args["out"], "checks")
dir.create(d, showWarnings = FALSE, recursive = TRUE)
fwrite(rbindlist(checks), file.path(d, paste0(paste(args[c("organism", "source", "project")], collapse = "."), ".tsv")), sep = "\t")
unlink(tmp, recursive = TRUE)
message(Sys.time(), " done")
