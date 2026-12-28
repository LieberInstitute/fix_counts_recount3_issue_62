## The 38 mouse samples that were missing from the published gene, exon and junction
## files (../README.md) are also incomplete in their published recount_qc: 0 in
## intron_sum and the junction columns, and in 19 of them in the bc_auc columns too.
## See 03_fix_added_qc.sh, which runs this script.
##
## * bc_auc and intron_sum: from the QC tables that recount-unify made with our runs
##   (02_unify/01_unify.sh)
## * junction_count, junction_coverage and junction_avg_coverage: the number of
##   junctions, the sum of their counts and its mean, from our new junction files
##
## The 6 samples that had a cut-off STAR junction file, and new counts in the junction
## files, get new values in the junction columns too.
##
## Every other sample of these 33 projects has to have its published values, computed
## in the same way. Writes processed-data/mouse/07_fix_auc/03_fix_added_qc: checks.tsv,
## values.tsv and release (not in git)

library("data.table")
main <- system("git rev-parse --show-toplevel", intern = TRUE)
dir_m <- file.path(main, "processed-data/mouse")
dir_out <- file.path(dir_m, "07_fix_auc/03_fix_added_qc")
dir_jx <- file.path(dir_m, "03_sync/01_sync_to_recount3/release/mouse/data_sources")
dir.create(dir_out, showWarnings = FALSE)
added <- fread(file.path(main, "processed-data/gencode_latest/15_list_samples/added.tsv"), header = FALSE, col.names = c("project", "run"))
stopifnot(nrow(added) == 38)
replaced <- data.table(
    project = c("SRP029933", "SRP118713", "SRP126833", "SRP150473", "SRP200633", "SRP201993"),
    run = c("SRR985899", "SRR6061526", "SRR6378535", "SRR7319229", "SRR9209733", "SRR9331755")
)
lo <- function(x) substring(x, nchar(x) - 1)
num <- function(x) suppressWarnings(as.numeric(x))

auc_cols <- c(paste0("bc_auc.", c("all_reads_all_bases", "all_reads_annotated_bases", "unique_reads_all_bases", "unique_reads_annotated_bases", "all_%", "unique_%")))
intron_cols <- c("intron_sum", "intron_sum_%")
jx_cols <- c("junction_count", "junction_coverage", "junction_avg_coverage")
cols <- c(auc_cols, intron_cols, jx_cols)

projects <- unique(c(replaced$project, added$project))
one_project <- function(p) {
    name <- paste0("sra.recount_qc.", p, ".MD.gz")
    f_in <- file.path(dir_m, "07_fix_auc/02_fix_intron_name/release/sra/metadata", lo(p), p, name)
    lines <- readLines(gzfile(f_in))
    m <- do.call(rbind, strsplit(paste0(lines, "\t."), "\t", fixed = TRUE))
    m <- m[, -ncol(m)]
    colnames(m) <- m[1, ]
    m <- m[-1, , drop = FALSE]
    runs <- m[, "external_id"]
    stopifnot(all(cols %in% colnames(m)), !anyDuplicated(runs))

    ## Our values
    f_unify <- list.files(file.path(dir_m, "02_unify/01_unify", lo(p), p, "run_files"), "^qc_[0-9]+[.]tsv$", full.names = TRUE)
    u <- rbindlist(lapply(f_unify, fread, colClasses = "character"), fill = TRUE)
    u <- u[match(runs, sample), c(auc_cols, intron_cols), with = FALSE]
    f_jx <- function(x) list.files(dir_jx, paste0("^sra[.]junctions[.]", p, "[.]ALL[.]", x, "[.]gz$"), recursive = TRUE, full.names = TRUE)
    f_mm <- file.path(dir_jx, "sra/junctions", lo(p), p, paste0("sra.junctions.", p, ".ALL.", c("MM", "ID"), ".gz"))
    if (!all(file.exists(f_mm))) stop("no junction files: ", paste(f_mm, collapse = " "))
    id <- fread(f_mm[2])[[1]]
    jx <- fread(cmd = sprintf(
        "zcat '%s' | awk '/^%%/ { next } !dims { dims = 1; next } { n[$2]++; s[$2] += $3 } END { for (j in n) printf \"%%d\\t%%d\\t%%.0f\\n\", j, n[j], s[j] }'", f_mm[1]
    ), header = FALSE, col.names = c("j", "junction_count", "junction_coverage"))
    k <- match(match(m[, "rail_id"], id), jx$j)
    j_n <- fcoalesce(as.numeric(jx$junction_count[k]), 0)
    j_c <- fcoalesce(as.numeric(jx$junction_coverage[k]), 0)
    ours <- cbind(as.matrix(u), junction_count = sprintf("%.0f", j_n), junction_coverage = sprintf("%.0f", j_c), junction_avg_coverage = sprintf("%.12f", j_c / j_n))
    ours[j_n == 0, "junction_avg_coverage"] <- "-nan"

    ## The published values of the other samples, and those of the 38 that are not 0
    is_added <- runs %in% added[project == p, run]
    is_replaced <- runs %in% replaced[project == p, run]
    pub <- m[, cols, drop = FALSE]
    same <- pub == ours | (!is.na(num(pub)) & !is.na(num(ours)) & abs(num(pub) - num(ours)) <= ifelse(col(pub) %in% match(c("bc_auc.all_%", "bc_auc.unique_%", "intron_sum_%"), cols), 0.0101, 1e-6 * abs(num(pub))))
    same[is.na(same)] <- FALSE
    empty <- num(pub) %in% c(0, NaN, NA)
    dim(empty) <- dim(pub)
    checks <- rbindlist(lapply(seq_along(cols), function(i) {
        data.table(
            project = p, column = cols[i], others = sum(!is_added & !is_replaced), others_same = sum(same[!is_added & !is_replaced, i]),
            others_different = paste(head(runs[!is_added & !is_replaced & !same[, i]], 5), collapse = ","),
            added = sum(is_added), added_same = sum(same[is_added, i]), added_empty = sum(!same[is_added, i] & empty[is_added, i])
        )
    }))
    fill <- !same & ((is_added & empty) | (is_replaced & col(pub) %in% match(jx_cols, cols)))
    values <- data.table(project = p, run = runs[row(m)[, 1][row(pub)[fill]]], column = cols[col(pub)[fill]], published = pub[fill], new = ours[fill])

    new <- m
    new[, cols][fill] <- ours[fill]
    f_new <- file.path(dir_out, "release/sra/metadata", lo(p), p, name)
    dir.create(dirname(f_new), recursive = TRUE, showWarnings = FALSE)
    con <- gzfile(f_new, "w")
    writeLines(c(lines[1], apply(new, 1, paste, collapse = "\t")), con)
    close(con)
    back <- readLines(gzfile(f_new))
    changed <- which(back != lines) - 1
    stopifnot(length(back) == length(lines), setequal(runs[changed], c(added[project == p, run], replaced[project == p, run])))
    list(checks = checks, values = values)
}

res <- parallel::mclapply(projects, function(p) try(one_project(p)), mc.cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2")), mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
    print(vapply(res[bad], function(x) substring(x, 1, 200), ""))
    message(sum(bad), " projects failed")
}
checks <- rbindlist(lapply(res[!bad], `[[`, "checks"))
values <- rbindlist(lapply(res[!bad], `[[`, "values"))
fwrite(checks, file.path(dir_out, "checks.tsv"), sep = "\t")
fwrite(values, file.path(dir_out, "values.tsv"), sep = "\t")
print(checks[, lapply(.SD, sum), by = column, .SDcols = !c("project", "others_different")])
print(checks[others != others_same | added != added_same + added_empty])
print(values[run %in% replaced$run])
print(values[, .(values = .N, empty = sum(num(new) %in% c(0, NA, NaN))), by = column])
if (any(bad)) quit(status = 1)
