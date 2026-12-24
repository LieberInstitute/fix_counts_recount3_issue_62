## gencode_latest_counts_plan.md, phase 3: gene and exon counts of the projects of a
## task, in the format of recount3 (see 30_count_all.sh). The method is the one of
## the pilot, 16_count_project.R, which had 1 project per job.
##
## For each sample, megadepth sums the all.bw file over the disjoint exons of a
## set of annotations (14_count_maps.R), and the sum of each exon and gene is
## the sum of its disjoint exons. Samples are processed in chunks, whose columns
## are pasted at the end, so the memory does not depend on the project size.
## Projects with many samples use all the cores, 1 project at a time. The others
## use 1 core each. A project that fails does not stop the others.
##
## Usage: Rscript 30_count_all.R <list of tasks> <task> <output folder>
## Writes, in <output folder>/<organism>/data_sources/<source>:
##   {gene,exon}_sums/<project lo>/<project>/<source>.{gene,exon}_sums.<project>.<annotation>.gz
## and <output folder>/checks/<organism>.<source>.<project>.tsv, with 1 row per
## sample: the sum over all the disjoint exons, the seconds of megadepth, and the sums
## of each file. The files are read back to check that they have these sums and the
## right ids (30_check_counts.c). It's written last, so the projects that have it are
## done.

library("data.table")
library("parallel")
setDTthreads(1)

args <- commandArgs(trailingOnly = TRUE)
names(args) <- c("list", "task", "out")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_d <- file.path(main, "processed-data/gencode_latest")
sif <- file.path(main, "processed-data/mouse/01_setup/01_get_unify_image/recount-unify_1.1.1.sif")
all_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))
chunk_size <- 100
## Projects with at least this number of samples use all the cores
many_samples <- 3 * all_cores
options(scipen = 999)

check_file <- function(organism, source, project) file.path(args["out"], "checks", paste0(paste(organism, source, project, sep = "."), ".tsv"))
task_id <- as.integer(args["task"])
projects <- fread(args["list"], sep = "\t")[task == task_id]
stopifnot(nrow(projects) > 0, length(unique(projects$organism)) == 1)
org <- projects$organism[1]
message(Sys.time(), " task ", task_id, ": ", nrow(projects), " ", org, " projects, ", sum(projects$samples), " samples, ", all_cores, " cores")
projects <- projects[!file.exists(check_file(organism, source, project))]
message(nrow(projects), " projects to do")
if (!nrow(projects)) quit(save = "no")

maps <- readRDS(file.path(dir_d, "14_count_maps", paste0("new_", org, ".rds")))
bed <- file.path(tempdir(), "disjoint.bed")
stopifnot(file.copy(file.path(dir_d, "14_count_maps", paste0("new_", org, ".bed")), bed))
n_pieces <- length(readLines(bed))

all_samples <- fread(
    cmd = sprintf("zcat '%s'", file.path(dir_d, "15_list_samples/bigwigs.tsv.gz")), sep = "\t"
)[organism == org]
all_samples <- all_samples[projects[, .(source, project)], on = c("source", "project"), nomatch = NULL]

find_bigwig <- function(where) {
    if (grepl("\\.bw$", where)) return(where)
    f <- list.files(where, pattern = "[.]all[.]bw([.]zst)?$", full.names = TRUE)
    f <- f[file.size(f) > 0]
    bw <- grep("\\.bw$", f, value = TRUE)
    if (length(bw)) f <- bw
    if (length(f) != 1) stop(length(f), " BigWig files in ", where)
    f
}
sum_sample <- function(samples, i, tmp) {
    f <- find_bigwig(samples$where[i])
    local <- file.path(tmp, paste0("s", i))
    on.exit(unlink(paste0(local, c(".bw", ".sums", ".log"))))
    if (grepl("\\.zst$", f)) {
        if (system2("zstd", c("-dcq", shQuote(f)), stdout = paste0(local, ".bw"), stdin = "/dev/null") != 0) stop("zstd failed: ", f)
        f <- paste0(local, ".bw")
    }
    t0 <- proc.time()[["elapsed"]]
    status <- system2("singularity", c(
        "exec", "-B", shQuote(tmp), "-B", shQuote(dirname(bed)), "-B", shQuote(dirname(f)), shQuote(sif),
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

## Another try, since reading a file can fail for reasons other than the file
sum_sample_retry <- function(samples, i, tmp) {
    res <- try(sum_sample(samples, i, tmp), silent = TRUE)
    if (inherits(res, "try-error")) {
        message("Trying again: ", samples$run[i], ": ", res)
        Sys.sleep(30)
        res <- try(sum_sample(samples, i, tmp), silent = TRUE)
    }
    res
}

types <- c("gene", "exon")
lo <- function(x) substring(x, nchar(x) - 1)
write_counts <- function(id, type, src, project, chunk_files, expected, tmp, cores) {
    ids <- file.path(tmp, paste(id, type, "ids", sep = "."))
    writeLines(c(
        if (type == "gene") "gene_id" else "chromosome|start_1base|end_1base|strand",
        maps[[id]][[paste0(type, "_ids")]]
    ), ids)
    head <- file.path(tmp, paste(id, type, "head", sep = "."))
    writeLines(c(paste0("##annotation=", id), paste0("##date.generated=", format(Sys.time()))), head)
    d <- file.path(args["out"], org, "data_sources", src, paste0(type, "_sums"), lo(project), project)
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
    f <- file.path(d, sprintf("%s.%s_sums.%s.%s.gz", src, type, project, id))
    script <- file.path(tmp, "paste.sh")
    writeLines(sprintf(
        "set -o pipefail; { cat %s && paste %s %s; } | pigz -p %d > %s && mv %s %s",
        head, ids, paste(sprintf("<(zcat %s)", chunk_files), collapse = " "), cores, shQuote(paste0(f, ".tmp")), shQuote(paste0(f, ".tmp")), shQuote(f)
    ), script)
    if (system2("bash", script) != 0) stop("could not write ", f)

    ## Read the file back: the ids, and the number of columns and the sum of each sample
    sums_file <- file.path(tmp, "column_sums")
    writeLines(sprintf("set -o pipefail; zcat %s | %s %s > %s", shQuote(f), shQuote(file.path(Sys.getenv("TMPDIR"), "check_counts")), ids, sums_file), script)
    if (system2("bash", script) != 0) stop("the file is not right: ", f)
    x <- fread(sums_file, sep = "\t", header = FALSE, colClasses = list(character = 1, numeric = 2))
    if (!identical(x[[1]], names(expected)) || !all(x[[2]] == expected)) stop("the sums of the file are not right: ", f)
    unlink(c(chunk_files, ids, head, sums_file))
}

count_project <- function(src, p, cores) {
    samples <- all_samples[source == src & project == p]
    n <- projects[source == src & project == p]$samples
    if (nrow(samples) != n || anyDuplicated(samples$sample)) stop("wrong samples: ", p)
    tmp <- tempfile("count_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    chunks <- split(seq_len(n), ceiling(seq_len(n) / chunk_size))
    chunk_file <- function(id, type, k) file.path(tmp, sprintf("%s.%s.%06d.tsv.gz", id, type, k))
    checks <- list()
    for (k in seq_along(chunks)) {
        res <- mclapply(chunks[[k]], function(i) sum_sample_retry(samples, i, tmp), mc.cores = cores, mc.preschedule = FALSE)
        bad <- vapply(res, function(r) is.null(r) || inherits(r, "try-error"), logical(1))
        if (any(bad)) stop(sum(bad), " samples failed: ", paste(samples$run[chunks[[k]]][bad], collapse = " "), "\n", paste(unlist(res[bad]), collapse = "\n"))
        checks[[k]] <- rbindlist(lapply(res, `[[`, "check"))
        for (id in names(maps)) {
            for (type in types) {
                m <- lapply(res, function(r) r$sums[[id]][[type]])
                names(m) <- samples$sample[chunks[[k]]]
                set(checks[[k]], j = paste(id, type, sep = "."), value = vapply(m, sum, numeric(1)))
                fwrite(m, chunk_file(id, type, k), sep = "\t", quote = FALSE, nThread = cores, compress = "gzip", compressLevel = 1L)
            }
        }
        rm(res, m)
        if (length(chunks) > 1) message(Sys.time(), " ", p, " chunk ", k, " of ", length(chunks))
    }
    checks <- rbindlist(checks)
    for (id in names(maps)) {
        for (type in types) {
            expected <- setNames(checks[[paste(id, type, sep = ".")]], checks$sample)
            write_counts(id, type, src, p, vapply(seq_along(chunks), function(k) chunk_file(id, type, k), ""), expected, tmp, cores)
        }
    }
    f <- check_file(org, src, p)
    fwrite(checks, paste0(f, ".tmp"), sep = "\t")
    stopifnot(file.rename(paste0(f, ".tmp"), f))
    message(Sys.time(), " done: ", p, ", ", n, " samples")
    TRUE
}

run <- function(i, cores) {
    res <- try(count_project(projects$source[i], projects$project[i], cores), silent = TRUE)
    if (inherits(res, "try-error")) message(Sys.time(), " FAILED: ", projects$project[i], ": ", res)
    isTRUE(res)
}
large <- which(projects$samples >= many_samples)
small <- setdiff(seq_len(nrow(projects)), large)
ok <- c(
    vapply(large, run, logical(1), cores = all_cores),
    unlist(mclapply(small, run, cores = 1L, mc.cores = all_cores, mc.preschedule = FALSE))
)
left <- projects[!file.exists(check_file(organism, source, project))]
message(Sys.time(), " ", sum(ok), " projects done, ", nrow(left), " failed")
if (nrow(left)) stop("failed projects: ", paste(left$project, collapse = " "))
