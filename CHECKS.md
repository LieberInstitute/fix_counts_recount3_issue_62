# How sure are we that the recount3 files are right?

This page lists every check of the human and mouse recount3 files that we ran while fixing [LieberInstitute/recount3#62](https://github.com/LieberInstitute/recount3/issues/62), from 2026-12-14 to 2026-12-30: what each one compared, what it found, and what it cannot tell. The corrected files, the new ones and how to use them are in [`release/README.md`](release/README.md).

Everything here is about the files **with the release applied**: the public files, after replacing those in `release/files`. The release has been on S3 since 2026-12-29, where [all its files are identical to ours](#11-the-public-files-after-the-upload). The copy at IDIES has had the [corrected files of its projects](#12-the-copy-at-idies) since 2026-12-30.

## Summary

* **98.5% of the samples were compared with independent data.** For 778,816 of the 790,961 human and mouse samples, the gene, exon and junction counts were compared with data that do not depend on the published files: the files that the pipeline wrote for each sample in 2019 and 2020, or the coverage (BigWig) file of the sample. After the corrections, all of them agree, except for the [known differences](#known-differences-that-we-kept) below. Every sample was compared for the main annotation (`G026` in human, `M023` in mouse). For the exons of the other human annotations, 27,000 samples were, see the table.
* **12,145 samples (1.5%) could only be checked in part.** Their coverage and per-run files no longer exist. Everything that can be compared agrees, and we have no sign of a problem in them. See [What we could not check](#what-we-could-not-check).
* **1 gene has known wrong counts that we did not change:** `ENSMUSG00000074994.5` (Qser1), only in the GENCODE M23 (`M023`) gene files of mouse. It includes the coverage of 154 bases more than it should. It is right in the new GENCODE M25 files.

| Data | Organism | Compared with | Samples | Result, after the corrections | Confidence |
|---|---|---|---|---|---|
| Gene counts, `G026` | human | Per-run files of 2019 and 2020, by chromosome | 347,005 | Equal, except for rounding in 9 samples | Very high |
| Gene counts, `G029`, `F006`, `R109`, and genes and exons of `ERCC` and `SIRV` | human | Per-run files, every row | 347,004 | Equal, except for rounding in 9 sample and annotation pairs | Very high |
| Gene and exon counts, `M023` | mouse | Per-run files, by chromosome | 416,841 | Equal, except for the Qser1 gene | Very high |
| Genes and exons of `ERCC` and `SIRV` | mouse | Per-run files, every row | 416,841 | Equal | Very high |
| Exon counts, `G026` | human | Per-run files, by chromosome | 347,004 | Equal | Very high |
| Exon counts, `G029`, `F006`, `R109` | human | Per-run files, every row | 7,463 of 200 projects chosen at random, and the 27,661 of the 805 corrected projects (some are in both) | Equal | High: they come from the same tables as `G026`, which is right in every sample |
| Gene and exon counts of the sources without per-run files | both | New counts made from the BigWig files | 14,970 | Equal in all the genes and exons that are in both annotations | Very high |
| Junction counts (`ALL`) | both | Totals in `recount_qc`, and the STAR junction files | 790,961 | Equal totals in the 788,142 with junctions. The other 2,819 have none | Very high |
| New counts: GENCODE v50, RefSeq `R202611`, GENCODE M25 | both | The published counts of the same genes and exons, and the coverage of each sample | 778,816 | Equal, except for rounding | Very high |
| BigWig files | both | Total coverage in `recount_qc` | 778,816 | Equal, or 15 bases apart at most (rounding), after replacing 271 files | Very high |
| `recount_qc` totals of coverage and junctions | both | BigWig and STAR junction files | The same samples | Equal, after the corrections | Very high |
| 12,145 samples without BigWig or per-run files | both | Each other: junctions with `recount_qc`, genes with exons | 12,145 | Agree | Moderate: a consistent error in both would not show |

"Per-run files" are the outputs of [recount-pump](https://github.com/langmead-lab/recount-pump) for each sample: the coverage of every disjoint exon (`exon_bw_count`), the junctions found by STAR (`sjout`), and the total coverage (`bamcount_auc`). The published files were made from them, by a different step ([recount-unify](https://github.com/langmead-lab/recount-unify)), and nearly all the errors that we found happened in that step.

## What was wrong

| Problem | Samples | Projects | Found by |
|---|---|---|---|
| Mouse gene and exon counts of another sample, from some row on ([issue 62](https://github.com/LieberInstitute/recount3/issues/62)) | 102,776 | 1,843 mouse | A recount3 user, then a check of chrM in every project |
| Mouse gene and exon counts of another sample at the end of chrY | 9,468 | 354 mouse | [Sums by chromosome](#2-sums-by-chromosome) |
| Human exon counts of another sample in part of chr5, and in chr6 to chr9, X, Y and M | 15,472 | 467 human | [chrM of every sample](#1-chrm-of-every-human-sample), and sums by chromosome |
| Human exon counts of another sample at the end of chrY | 7,751 | 338 human | Comparing counts from BigWig files with the published ones |
| Mouse samples missing from the count files | 38 | 28 mouse | [Samples of every file](#3-samples-in-every-file) |
| Incomplete junctions, as the STAR junction file was cut off | 9 | 8 mouse, 1 human | [STAR junction files](#4-star-junction-files) |
| Junction counts given to the wrong samples | 1,203 | 3 of LIBD | [Junction files](#5-junction-files) |
| Gene counts too small | 1 (SRR3647494) | 1 human | Sums by chromosome |
| Damaged or empty BigWig files | 264 | 27 mouse, 2 human | [Coverage of every BigWig file](#7-bigwig-files) |
| BigWig files of another alignment of the same sample | 7 | 2 mouse, 2 human | [Sizes of the public BigWig files](#7-bigwig-files) |
| Wrong or missing values in `recount_qc` | 48, and a column name in 10,088 mouse projects | 34 mouse, 2 human | Coverage of every BigWig file, and junction totals |

The exact files and samples are in `release/manifest.tsv.gz` and `release/changed_samples.tsv.gz`.

**The first 4 problems have the same form.** Each affected sample has its own values up to some row of the file, and those of another sample from there on. In the human tables of 2020, it is always the sample of the next column. This is why looking at a few genes or chromosomes is not enough, and why the checks below look at every chromosome, or at every row.

## The checks

### 1. chrM of every human sample

The 37 genes and 37 exons of chrM in the published `G026` files of 347,005 samples (8,742 projects, 319 GB), against the same sums made from the per-run file of each sample. A sample with the values of another one does not pass.

* Genes: all right. Exons: 15,472 samples wrong, all in 467 projects of the same batch (tranche 4).
* It only looks at chrM, so it missed the error at the end of chrY, and gave a wrong idea of which chromosomes had errors in tranche 4. Check 2 corrected both.
* Code: [`code/human/04_chrM`](code/human/04_chrM).

### 2. Sums by chromosome

For each sample and chromosome, the sum of all the published genes (or exons), against the same sum from the per-run file. They have to be identical. See [`code/chr_sums`](code/chr_sums/README.md).

| Files | Samples | Wrong |
|---|---|---|
| Mouse `M023` genes and exons, 10,088 projects | 416,803 | The 1,843 projects of issue 62, and 354 more |
| Human `G026` genes, 8,742 projects | 347,005 | 1 sample, SRR3647494. 9 more differ by rounding |
| Human `G026` exons, GTEx and TCGA | 30,562 | None |
| Human exon tables that the SRA files were made from, 10 tranches | 316,442 | Tranches 4 and 9 only |

* The corrected files, checked in the same way, have no differences.
* Corrected files were made from the per-run file of each sample, and compared row by row with the published ones: only the rows with errors changed. Every other value was made again and is identical to the published one.
* Errors that keep the sum of every chromosome in a sample would not show, such as rows of a chromosome in another order. The files of a set were all made with the same order of rows, and 3 comparisons of every row did not find any such error: the 3,002 corrected projects (2,197 of mouse and 805 of human), the 46 projects of [check 8](#8-the-new-counts), and the 200 human projects of [check 6](#6-every-row-with-checksums).

### 3. Samples in every file

* The column names of the 106,584 human gene and exon files, against the metadata of their projects: every sample is in every file ([`code/human/01_published`](code/human/01_published)).
* The mouse files of the 1,843 projects lacked 38 samples in 28 projects. They were added.
* After the release, every sample in the list of projects (`available_projects()`) is in the count files of its project, and there are no projects without files.
* 13,137 human samples of 423 projects are in the count files but not in the `recount_pred` metadata files. In 364 of these projects, the file has no samples, and recount3 loads all of them without predictions. In the other 59, recount3 dropped the 1,754 samples that lack them, without a message, until version 1.24.22 (1.25.25 in devel).

### 4. STAR junction files

All the junction files that STAR wrote (`sjout`) and that are at JHPCE were read completely: 763,845 files (human: 316,442 of SRA, 19,214 of GTEx and 11,348 of TCGA; mouse: 416,841).

* All decompress. A file that was cut off ends in the middle of a line, or lacks the junctions of the last chromosomes, so the scan looked for malformed lines, and compared the last chromosome with the reads that another program (bamcount) saw. 2,485 files that looked odd were compared in every chromosome.
* 9 files were cut off: 7 of mouse, found in the 1,843 projects first; SRR6757165 of human; and SRR6040024 of mouse (SRP117703), found on 2026-12-28 by this last scan. The other odd files are from samples with few junctions, or targeted experiments.
* The 9 samples were aligned again, with the same software and references. Each new file has all the lines of the old one, plus the missing ones.
* The number of junctions and of reads in the files are those of `recount_qc` in every other sample.
* Code: [`code/final_checks`](code/final_checks/README.md) (steps 1, 2 and 9), [`code/mouse/05_junctions`](code/mouse/05_junctions) and [`code/human/03_per_run`](code/human/03_per_run).

### 5. Junction files

The published junction files (`ALL.MM`, `ALL.ID`) of every human and mouse project: 37,895 files, 275 GB.

* For every sample, the number of junctions and the sum of its counts are those of its `recount_qc`: 788,142 samples, 0 different. This was read as recount3 does, so it also checks that each column is given to the right sample. The files of 38 projects are those of the release (step 17), and the others are the public ones (step 11).
* The 3 LIBD projects BSP1_DLPFC, BSP2_DLPFC and BSP2_HIPPO had columns without counts that are not in the list of samples, so recount3 gave most samples the counts of another one. They were corrected, and pass the same check. 32 columns of the 2 BSP2 projects are of samples that are not in recount3's metadata, so it does not use them.
* 2,519 samples are not in the junction files because they have no junctions, and recount3 gives them counts of 0. Another 300 samples are of 16 projects (14 human and 2 mouse) without junction files, as none of their samples have junctions.
* The merged junction table of human SRA (228,692,736 junctions) has no malformed rows, and its 8,183 counts above 1 million are those of the STAR files. In mouse, 2 junctions had a coordinate pasted into the count. They were corrected.
* The `UNIQUE` junction files, which recount3 does not use by default and only 205 human projects have, were only checked for their dimensions, and in the 3 LIBD projects against `ALL`.
* Code: [`code/final_checks`](code/final_checks/README.md) (steps 11 and 17) and [`code/human/02_junctions`](code/human/02_junctions).

### 6. Every row, with checksums

A checksum per sample that changes if any count changes, or moves to another row: the sum of each count times a random 64-bit number of its row. The same checksum can be calculated from the per-run file of the sample, without the published files. Two different columns have the same checksum by chance about once in 10^19 times.

| Files | Samples | Different |
|---|---|---|
| Human `G029`, `F006` and `R109` genes, all projects with per-run files | 346,976 | 9 sample and annotation pairs, by 1 to 14 in sums of more than 2 billion (rounding) |
| Human and mouse `ERCC` and `SIRV`, genes and exons, all projects with per-run files | 754,906 | 0 |
| Human `G026`, `G029`, `F006` and `R109` exons of 200 SRA projects chosen at random, 20 of each tranche | 7,463 | 0 |

* Not in this table: the samples of the projects whose files are replaced by the release, as their new files were made from the per-run files (28 mouse projects for `ERCC` and `SIRV`, with 8,939 samples, and SRP076277 for the genes of human).
* The per-run files themselves were read completely: 763,421 are complete, 415 are empty because the samples have no aligned reads (their BigWig files have no coverage either), and 9 were cut off. These are samples of issue 62 whose counts were made again from their BigWig files.
* Code: [`code/final_checks`](code/final_checks/README.md) (steps 6, 7, 8 and 10).

### 7. BigWig files

* The total coverage of the BigWig files of all the samples that have one, against the `bc_auc.all_reads_all_bases` of `recount_qc`, calculated in 2020 from the alignments. No file has the coverage of another sample. 28 were damaged at JHPCE, and 237 more were all zeros or empty. These samples were aligned again, like others with incomplete files, and the 264 that are also wrong in the public copy are in the release. See [`gencode_latest_counts_plan.md`](gencode_latest_counts_plan.md).
* The size of the public BigWig files against the ones that we read: equal in all the ones compared (778,241), except 7, which differ by 2 to 2,686 bytes. These 7 are from samples that were aligned twice in 2019 and 2020, with tiny differences (less than 5 in a million of their coverage): the public BigWig file came from one alignment, and the counts and `recount_qc` from the other. The release replaces them with the file that matches the counts. To see if there were more, the public files of all the 6,622 samples aligned more than once were compared by checksum: only these 7 are different.
* Not compared by size: 50 files that are in other folders at JHPCE.
* 901 public BigWig files were not of samples in recount3's lists: 507 of LIBD, 205 of human SRA, 139 of mouse SRA and 50 of TCGA. 263 of LIBD are the project DGGCL, which has count files and metadata but was missing from the list of projects. The release adds it. The others have no metadata, so recount3 does not use them.

### 8. The new counts

GENCODE v50 and RefSeq `R202611` for human, and GENCODE M25 for mouse, made from the BigWig file of each sample.

* **The method gives the published counts.** With the old annotations, in 46 projects and 4,080 samples, all the genes and exons had the published counts, except for rounding, Qser1, and the errors that we corrected. This is how we found the errors at the end of chrY.
* **The new files agree with the old ones.** For the 14,970 samples without per-run files, and for the 8 projects loaded with recount3, the genes with the same exons in both annotations (29,466 in human and 55,266 in mouse), and the exons in both (502,864 and 447,280), have the same counts.
* megadepth does not always report a damaged file, so the total coverage of each file was checked, not only its messages.
* The sum over the disjoint exons of a sample, where each base counts only once, is never larger than its total coverage. The total of its gene or exon counts can be larger, as genes and exons overlap. This is expected, see [the recount3 documentation](https://rna.recount.bio/docs/raw-files.html#overlapping-genes).
* Code: [`code/gencode_latest`](code/gencode_latest).

### 9. Sources without per-run files

The per-run files of LIBD, ega, ANSWER_ALS, TARGET_ALS, and of the 125 human and 28 mouse SRA projects added to recount3 after 2020 are not at JHPCE.

* **14,970 samples with BigWig files:** their published `G026` and `M023` counts, against the new counts made from their BigWig files, in all the genes with the same exons and all the exons that are in both annotations. 0 differences.
* **All the samples, also those without BigWig files:** a gene with a single exon segment must have the count of its exon, in another file. 0 differences.
* The junction totals are those of `recount_qc` (check 5).
* The gene and exon files of the other annotations of these projects (`G029`, `F006`, `R109`) were not compared.

### 10. The release

* All the files were read completely, decompress, and have the md5 sums of the manifest. The files that replace a public one are different from it, and the others were not public before the upload.
* recount3 loads projects of each type of change from the release folder, with all their samples: [`07_test_release.R`](code/release/07_test_release.R).
* The files downloaded from S3 for these checks have the checksums that S3 lists, for the files uploaded in one part.

### 11. The public files, after the upload

Chris Wilks uploaded the release to S3 on 2026-12-29. On 2026-12-30:

* **All the 73,498 files on S3 are identical to those of the release.** 49,076 have the same md5 sum, and the 24,422 that were uploaded in parts have the same checksum of their parts, calculated again from our files: [`12_verify_s3.sh`](code/release/12_verify_s3.sh), [log](code/release/logs/12_verify_s3.txt).
* **recount3 1.24.23 and 1.25.26 pass `R CMD check` with the public files**, with no errors, warnings or notes. This runs the examples, tests and vignettes, with the default address of the package (`duffel`). 1.24.23 started with an empty cache. The 7 files of the release that each check downloaded, with the gene counts of SRP009615 for GENCODE v50 and RefSeq `R202611`, have the md5 sums of the manifest. Both were checked with R 4.6.2 and Bioconductor 3.24, not with Bioconductor devel.
* **recount3 1.24.23 replaces the old files of a user's cache.** With the old gene counts, `recount_qc` file and list of projects of mouse, downloaded between 2026-12-12 and 15, it downloaded the 3 files again and they are the corrected ones. The next time it didn't download them. The sums of the gene counts of the 2 samples of SRP001983 went from 1,035,640,990 and 969,229,599 to 46,594,415 and 17,599,410. The new GENCODE M25 counts, made from the BigWig files, have nearly the same sums: 46,584,647 and 17,580,468. See [`13_test_old_cache.R`](code/release/13_test_old_cache.R).
* The logs of the upload are in [`code/release/logs`](code/release/logs) (`upload_to_s3.*.txt`).
* The exon counts of the new annotations were not loaded from the public files, only from the release folder (check 10), which has the same files.

### 12. The copy at IDIES

IDIES only has the projects of the original recount3 release. Chris Wilks copied the release from S3 on 2026-12-30, and compared it with the manifest with `verify_upload.py` ([result](code/release/logs/s3_to_idies.verify.tsv)):

* **The 73,341 files of the release that IDIES has are identical to ours:** they have the md5 sums of the manifest, 18,191 corrected and 55,150 new ones.
* **The other 157 files are not there, as expected.** They are all the files of the release of the 169 human and mouse projects that IDIES does not have: 80 of human SRA, 23 of LIBD, 20 of TARGET_ALS, 12 of ANSWER_ALS, 12 of ega and 10 of mouse SRA. We checked that none of them is at IDIES.
* **The list of mouse samples was replaced on 2026-12-31.** The copy had the one of S3, with 28 projects that IDIES does not have, so recount3 listed them there, but could not load them. IDIES now has [its own list](release/README.md#uploading), identical to ours (md5 sum `89f4f61238737717db2a42a604e42ad4`), with its 10,088 projects.
* **recount3 1.24.26 loads the new files from IDIES.** It lists 10,088 mouse projects (416,841 samples) and 8,742 human ones (347,005 samples), and loads SRP170963 with `M023` and `M025`, where SRR8249477 has a total of 878, like on S3.

## Known differences that we kept

* **Qser1 (`ENSMUSG00000074994.5`), `M023` gene files.** The 2020 software gave it the counts of `ENSMUSG00000118575.1`, which has the same coordinates and strand and 1 more exon segment, chr2:104,794,504-104,794,657. All the projects have this, so we kept it in the corrected ones to make them comparable. The exon counts are right. To correct a sample, subtract the coverage of that segment, or use GENCODE M25. In the 16 samples of SRP071205, it makes 4 of them about 0.02% larger, and does not change the others. See [`code/mouse/README.md`](code/mouse/README.md#qser1-and-bx908741.1).
* **`bp_length` of 40 genes.** In the public annotation files of `G026` (39 genes) and `M023` (1), it is not the length of the union of the exons. It does not change the counts, only the RPKM and TPM of those genes.
* **6 microRNA genes of `R109`,** such as `MIR877.chr6`, have the counts of the whole hairpin, unlike the others.
* **Rounding.** BigWig files keep the coverage as 32-bit numbers, so exons with sums above 16,777,216 can differ by a few units from sums made from the alignments. The largest difference that we saw is 16.

## What we could not check

* **12,145 samples without BigWig or per-run files**: 10,609 of 105 human SRA projects and 705 of 23 mouse SRA projects added after 2020, and 831 of ANSWER_ALS. We checked that their files are complete, that their junctions agree with `recount_qc`, and their genes with their exons. A sample that had the counts of another one in both the gene and the exon files, all over the genome, would not show. They are not in the new annotations. The list is in `release/samples_without_new_counts.tsv.gz`.
* **SRR4343918** (SRP090849) has no per-run exon file, so its counts for `G029`, `F006`, `R109`, `ERCC` and `SIRV` were not compared.
* **The alignments.** We checked that the public files have the results of the pipeline, not the results themselves. We aligned 303 runs again, with the software of 2020, because some of their files were damaged. The parts of their old files that recount3 uses and that were not damaged are the same in the new ones.
* **Sample metadata from other sources**, like the SRA metadata, the predictions (`recount_pred`) and the sequencing quality files (`recount_seq_qc`).
* **Rat, pig and rabbit**, and the additional human annotations and collections.
* **The files at IDIES that did not change.** We compared with the files on S3, and at IDIES only the files of the release were compared with the manifest.

## Where the results are

| Folder | Contents |
|---|---|
| [`code/final_checks`](code/final_checks/README.md) | The last checks, of every sample, on 2026-12-28 and 29 |
| [`code/chr_sums`](code/chr_sums/README.md) | Sums by chromosome, and the files made again from per-run files |
| [`code/mouse`](code/mouse/README.md) | The correction of issue 62 |
| [`human_plan.md`](human_plan.md) | The checks and corrections of human, in the order in which we made them |
| [`gencode_latest_counts_plan.md`](gencode_latest_counts_plan.md) | The new counts, and the check of the BigWig files |
| [`code/release`](code/release) | The release and its checks |

The tables of results are in the same folders of `processed-data`. The large ones are only at JHPCE.
