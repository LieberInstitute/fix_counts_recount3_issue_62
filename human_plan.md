# Plan: checking the human recount3 projects

Status: proposed on 2026-12-16. Phase 0 and steps 1.1 to 1.4 are done for the sources with per-run files at JHPCE.

## What we know

The human gene counts are very likely free of the mouse problem, but this has not been proven. The check in recount3 ([`data-raw/wrong_counts_projects`](https://github.com/LieberInstitute/recount3/tree/devel/data-raw/wrong_counts_projects)) compared the chrM gene counts (G026) of the first and last sample of each project with their BigWig files:

* 8,775 of the 8,882 human projects were checked and none was affected. In mouse, affected projects had at least 27 of 74 chrM counts wrong, and the shift reached chrM in every affected sample. In human, every project had 0 wrong counts except SRP007605 and SRP151026, which had 1 each.
* 107 projects could not be checked: 105 SRA projects have no BigWig files on S3, and the BigWig files of ANSWER_ALS and ANSWER_ALS_V5 are not where recount3 expects them.

What that check does not cover:

* **Exon counts.** In mouse, the exon counts were wrong in the same projects as the gene counts, since both come from the same per-run files. So the human exon counts are probably fine too, but nothing has checked them.
* **Samples other than the first and last of each project**, chromosomes other than chrM, and the annotations other than G026 (human has 6 gene and 6 exon annotations: G026, G029, R109, F006, ERCC and SIRV).
* **Samples missing from the published files.** In mouse, 38 samples in 28 projects were missing from the gene, exon and junction files, which made `create_rse()` fail.
* **Junction counts.** In mouse, 7 STAR junction files were cut off in 2020, which left their samples with incomplete junction counts, and 2 junctions had bogus counts (133,294,088 instead of 27, and 51,464,263 instead of 51).

### Lessons from mouse

Each mouse problem suggests a human check:

| Mouse problem | Human check |
|---|---|
| Shifted gene and exon counts (tranches 3 and 5) | Every sample's chrM gene and exon counts against its BigWig file (step 1.3) |
| Samples missing from the published files | Metadata samples against the columns of every published file (step 1.1) |
| Truncated per-run `exon_bw_count` files, some with missing blocks and glued lines | Scan of every per-run file (step 1.2) |
| Cut-off STAR junction files and glued last lines | Scan of every `sjout` file, and of the merged junction table for impossible counts (steps 1.2 and 1.4) |
| Qser1 gets the counts of BX908741.1 with the 2020 unifier | Only matters if we remake files: look for genes with identical coordinates in each human annotation before a pilot (phase 2) |
| Download timeouts, the unifier's attempt-name clash, junction files too large to remake | Already fixed in the mouse code, which phase 2 reuses |

## Human data

| Source | Projects | Samples | Per-run files at JHPCE |
|---|---|---|---|
| sra | 8,802 | 329,276 | Yes: `/dcs04/hansen/data/recount3/human_tranche_backups/sra_human_v3_{0..9}`, about 320,600 runs with `all.exon_bw_count.zst`, `sjout.zst` and BigWig files |
| gtex | 32 | 19,214 | Yes: `gtex_monorail_output/recount_pump_output/gtexv8` (and `gtexv6`) |
| tcga | 33 | 11,348 | Not found yet: `tcga_monorail_output` has unifier outputs, but no per-run folders were obvious |
| LIBD, ega, ANSWER_ALS, TARGET_ALS | 15 | 12,898 | Not found: probably processed later (ask Chris) |

Also at JHPCE (`/dcs04/hansen/data/recount3`):

* The tranche-level unifier outputs of 2020 for SRA (`srav3_human_gene_sums`, `srav3_human_exons`, and `srav3_human_junctions/all.sjs.merged.annotated.latest.tsv.gz`, 138 GB), and for GTEx and TCGA (`*_monorail_output/recount_unify_output`).
* What we would need to remake files: the hg38 recount-pump references (`monorail-external/hg38`), the hg38 unifier references (`monorail-external/hg38_unify`) and the recount-rs5 images.

Published files per project: 6 gene and 6 exon files, and the junction files `ALL.ID`, `ALL.RR` and `ALL.MM` (no `UNIQUE` files, as in mouse). For a 75-sample project, the exon files of the 6 annotations take 425 MB, so all human exon files would be about 1.9 TB: the checks below avoid downloading them all.

## Phase 0: separate mouse and human in this repository

Done on 2026-12-16, with the full split. The top-level README describes the layout.

Move the mouse work into its own folders, so human gets the same layout next to it:

* `code/<step>` → `code/mouse/<step>`, and `processed-data/<step>` → `processed-data/mouse/<step>` (on JHPCE, `mv` within `/dcs07` is instant for the 424 GB of results). `plots/` likewise.
* Update the paths in the scripts (`here("processed-data", ...)` and `${MAINDIR}/processed-data/...`). The absolute paths stored in `realigned_runs.tsv` would also need updating, or a note that they point to the old location.
* The top-level README becomes an overview; the mouse details move to `code/mouse/README.md`.
* Commits: the renames alone first (easy to review), then the path changes, then the README. Check by running `03_final_check.sh` on the moved mouse results, which reads every project's outputs.

Alternative with less churn: leave mouse where it is and put human under `code/human` and `processed-data/human`. The layout would then be lopsided, so I recommend the full split.

## Phase 1: checks, without remaking anything

Each check gets its own script, results folder and commit. Ordered from cheapest to most expensive.

1. **Samples in every published file.** For each of the 8,882 projects, compare the samples of its recount3 metadata with the columns of its 12 gene and exon files and its junction `ALL.ID` file. Only the header lines are needed, which can be streamed from the start of each file and then cut off, so this downloads about 1 MB per file instead of the whole file. Also compare with the sample counts of `available_projects()`. Output: every missing sample, and in which files it is missing.
   * Done on 2026-12-16 (`code/human/01_published`, 4.7 GB downloaded with 64 KB range requests). Every gene and exon file of every project (106,584 files) has all the samples of its metadata, and the metadata of every project has the number of samples of `available_projects()`. The junction files are not complete: 14 SRA projects have none (404), 71 SRA projects have 698 samples missing from their `ALL.ID` file (up to 143 of the 200 samples of SRP194624), and BSP2_DLPFC and BSP2_HIPPO (LIBD) have 22 and 10 samples that are not in their metadata. Next: check whether the missing samples have junctions in their STAR files (step 4).
2. **Scan of the per-run files** (SRA and GTEx, and TCGA if its files are found). Reuses the mouse checks:
   * `all` and `unique` `exon_bw_count` files: decompress fully, have one row per hg38 disjoint exon, no malformed or glued lines.
   * `bamcount_auc.tsv`: not empty.
   * `sjout`: malformed lines, the last chromosome, and for files that end before the unplaced contigs, the junction reads after it in `bamcount_jx.tsv.zst` (as `05_junctions/02_scan_sjout.sh` and `03_check_sjout_ends.sh` do for mouse).
   This reads about 1 million files on DCS04, so it runs as an array job with few tasks at a time.
   * Done on 2026-12-16 for SRA (`code/human/03_per_run`, summary in `processed-data/human/03_per_run/05_summarize_scan`). Of the 329,290 SRA samples:
     * 316,300 are complete: both exon files decompress and have the 2,158,139 disjoint exons with the right coordinates, `bamcount_auc.tsv` has reads, and the STAR junction file has no malformed lines and is not cut short.
     * 12,847 (125 projects) have no backup at JHPCE. These are exactly the 125 SRA projects whose published files were made after 2020 (2021 to 2025), which were added to recount3 later, with every sample missing, so their per-run files are not at JHPCE.
     * 141 (23 projects) have no reads aligned: empty exon files and no bases in `bamcount_auc.tsv`, so their published sums of 0 are right.
     * 2 have problems:
       * SRR6757165 (SRP133209): its STAR junction file is cut off in chr7 and ends with a glued line (`...0 19chr7 99409246...`), like the 6 mouse files. bamcount saw 273,457 reads with junctions in chr8 to chrM, and the file has 31% of the splices in STAR's log (median of the project: 78%). So its published junction counts are probably missing chr8 to chrM (to check in step 4).
       * SRR6496905 (SRP131037): its `bamcount_auc.tsv` holds 142 blank bytes and its `unique` exon file is corrupt partway through (zstd error after 1,696,222 rows). Its published `recount_qc` has `bc_auc` = 0, so `transform_counts()` gives Inf or NaN for this sample. Its `all` exon file is complete, so its gene and exon sums should be right.
   * 1,516 runs have 2 to 4 finished attempts (`*_att*.done`); they were scanned again attempt by attempt (`runs.multi_attempt.tsv`). Each has a complete attempt; the 1,636 other markers have no directory, as only one attempt per run was backed up. 56 complete runs (with two attempts, or backups in two tranches) have AUCs that differ by less than 0.01% between attempts, as independent alignments do.
   * The mouse rule for cut STAR junction files (ends in chr1 to chrX, more than 100 bamcount reads with junctions in later chromosomes up to chrM) flagged 13 human files. 12 are from samples with few or targeted junctions (SRP132535, SRP091981, SRP121075, ERP017126, SRP068660), whose share of STAR's splices in the file is typical of their project (`04_star_splices.sh`). So a file is called cut short only if its share is less than half its project's median, with at least 1,000 splices. The 3 SRP068660 files (ending in chrX, with most later reads in chrM) have 71% to 81% of their splices, against a median of 107% in their project, so they are the least clear.
3. **Every sample's chrM counts against its BigWig file, for genes and exons.** For each project, stream the published G026 gene and exon files (not stored, about 400 GB of transfer in total) and keep only the chrM rows. Compare them with the chrM coverage of every sample's local BigWig file (megadepth on files at JHPCE is much faster than on remote files). Also compare each sample's totals with its `recount_qc` AUC. This extends the recount3 check from 2 samples per project to all of them, and from genes to exons. The other annotations come from the same per-run files, so they get the header check (1.1) plus a full check on a random set of projects.
   * Written and tested on 2026-12-17 (`code/human/04_chrM`). Instead of megadepth on the BigWig files, the published sums are rebuilt from the chrM rows of each sample's `all.exon_bw_count` file (the coverage of the 162 chrM disjoint exons, made from the BigWig file by the pump, which the unifier summed into the published files). So they should be equal, and a shift of samples or rows, as in mouse, would show. The disjoint exons are disjoint only within each strand, so they are matched to genes and exons by strand (from `exons.w_header.bed.gz`, which has the rows in the same order). The AUC comparison is left out, as 1.2 already checked every `bamcount_auc.tsv`.
   * `00_published_sizes.sh`: the published G026 gene and exon files of the 8,882 projects add up to 340.5 GB (HEAD requests only): 294.5 GB for SRA, 24.5 GB for GTEx, 14.6 GB for TCGA and 6.8 GB for the rest. About 90% of it is the exon files.
   * Test on SRP149665, SRP133209 and SRP194624 (the files of these 3 projects, 62 MB, were streamed): all 37 chrM genes and 37 chrM exons of all 240 samples equal the rebuilt sums, including SRR6757165 and the samples without aligned reads. The samples without per-run files at JHPCE are listed as such.
   * Test on GTEx STUDY_NA and FALLOPIAN_TUBE and TCGA CHOL (95 MB streamed), after fixing how GTEx sample ids without a run accession are matched: all 187 samples match (133 + 7 in the GTEx v6 layout, 2 in the v8 layout, 45 in TCGA).
   * The full run skips the projects without per-run files at JHPCE (the 125 SRA projects added after 2020, 14.4 GB, and LIBD, ega, ANSWER_ALS and TARGET_ALS, 6.9 GB), as there is nothing here to compare them with; they are listed in `skipped.<task>.tsv` and are left for item 5 (remote BigWig files).
   * Done on 2026-12-17 (jobs 38404936 and 38404937): the 17,484 published G026 gene and exon files of the 8,742 projects with per-run files at JHPCE were streamed completely (319.2 GB) and compared with the per-run files of 347,005 samples (`processed-data/human/04_chrM/02_compare_chrM`). The chrM tables themselves (572 MB) stay at JHPCE.
     * All 37 chrM gene sums of every sample are right.
     * The chrM exon sums of all 19,214 GTEx samples, all 11,348 TCGA samples and 300,971 SRA samples are right.
     * **The exon sums of 15,472 SRA samples (467 projects, all in tranche 4, `sra_human_v3_4`) are wrong: each sample has the exon sums of another sample.** In the 2020 unifier exon table of tranche 4 (`srav3_human_exons/all.exon_counts.rejoined.4.tsv.gz`, whose columns are ordered by the last 2 digits of the run), every sample's published values are the values of the next column, from column 16,622 (SRR4888684 of SRP092544, after SRR7667384 of SRP157044) to the last column (32,095), whose sample (SRR1502799 of SRP043694) got a column of zeros (`03_unifier_chrM.sh`, `04_tranche4_shift.R`). As neighboring columns are usually from different projects, most of these samples have the exon counts of a sample from another project. The unifier table itself is right (it has each sample's rebuilt values), so the shift happened when the exon table was split into the per-project files, as if one sample was missing from the list of column names from column 16,622 on. The gene sums of these samples, made separately, are right.
     * The affected samples are the tranche 4 runs whose accession ends in 84 (part) or 85 to 99 in projects ending in 44, and all the runs of the projects ending in 54, 64, 74, 84 and 94: 439 projects have all their samples affected and 28 have some.
   * Done on 2026-12-17 for the other 5 annotations (`05_other_annotations.sh` and `.R`, with the 10 exon files of SRP026454 and SRP150244, 70.5 MB): the 6 shifted samples of these projects have the next column's values in their G029, F006, R109 and ERCC exon sums too, on every row where the two columns differ (chrM, and ERCC for SRR924258), while the unaffected sample of SRP150244 (SRR7290300) has its own values. SIRV is all zeros in these samples, so it cannot tell, but it comes from the same table. So all the exon files of the 467 projects are affected, and none of their gene files.
   * Fix (phase 2): remake the exon files of all 6 annotations of the 467 projects with the right columns of the unifier tables (or from the per-run files, which are all at JHPCE and complete), and check them against the per-run files as in `02_compare_chrM.R`. The other tranches' exon files were checked on chrM only, which would show any sample shift like this one.
4. **Junctions.**
   * Scan the merged 2020 junction table (`all.sjs.merged.annotated.latest.tsv.gz`, local) for impossible counts, such as a count equal to one of the junction's coordinates or larger than the sample's total reads. The 2 mouse bogus counts would have been caught this way.
   * For the samples that 1.1 finds missing from the junction files, check whether their STAR files have junctions.
   * For the samples whose STAR files 1.2 finds cut off or malformed, download their projects' published junction files and compare.
   * Done on 2026-12-16 for the samples missing from the junction files (`code/human/02_junctions/01_missing_samples_sjout.sh`): the STAR junction files of all 969 samples (the 698 missing from `ALL.ID` files and the 271 of the 14 projects without junction files) are empty, so they were left out on purpose, as recount3 does for samples without junctions. Their BAM files have at most 7 junctions, which STAR filters out. So no human sample is missing from the junction files; the 22 and 10 extra samples of BSP2_DLPFC and BSP2_HIPPO remain to be explained.
   * BSP2_DLPFC and BSP2_HIPPO (2026-12-17, from their small published `ALL.ID` and metadata files and the run lists of https://github.com/LieberInstitute/brainseq_phase2): the metadata has one row per RNum, and many RNums had more than 1 sequencing run, which LIBD added up by RNum (55 DLPFC and 29 HIPPO samples of recount3, with 66 and 29 extra runs). But the extra rail ids of the junction files do not match these runs one to one, and 291 rail ids are used by both projects for different samples (rail 3318460 is R3517 in DLPFC and R5417 in HIPPO). 14 of the 22 DLPFC extras are HIPPO samples and 4 of the 10 HIPPO extras are DLPFC samples, and rail 3320516 is extra in both. So the junction files of the two projects may have been made together.
   * Done on 2026-12-17 for BSP2 (`04_bsp2_junctions.R`, with the 2 projects' junction and metadata files, 1.04 GB): **recount3 gives most BSP2 samples the junction counts of another sample, or none.** Their `ALL.MM` files have 500 and 452 columns (the RNums of the BrainSeq Phase 2 run lists), but their `ALL.ID` files list only the 420 and 406 columns that have counts, and `recount3::create_rse()` takes column k of `ALL.MM` for the k-th rail id of `ALL.ID`. Matched that way, only 26 of the 398 DLPFC samples and 5 of the 396 HIPPO samples have junction totals equal to their `recount_qc` `junction_count` and `junction_coverage`, and 58 and 40 samples get an empty column. Matching the `ALL.ID` rail ids to the columns with counts instead gives all 398 and 396 samples their `recount_qc` totals, so the counts themselves are right. Fix (phase 2): remove the empty columns from the 2 `ALL.MM` files. The rail ids shared by the 2 projects do not affect `create_rse()`, which matches them within each project.
   * The 291 shared rail ids (`05_bsp2_rail_ids.R`, with the BrainSeq Phase 2 phenotype table): they are not the same donors in the 2 brain regions (none of the 291 pairs has the same BrNum, and none of the 316 donors with a sample of each region has the same rail id twice). Instead, all 291 pairs have RNums ending in the same 2 digits, and within each ending both projects use the same sequence of rail ids (for RNums ending in 12: 829604, 829605, 1659210, 1659211, 3318420). So the LIBD rail ids were assigned separately for each project, from the last 2 digits of the sample id and its place among the samples with those digits, and rail_id is not a unique sample key across these 2 projects.
   * Done on 2026-12-18 for every project (`07_mm_dimensions.sh`, with the first 8 KB of each `ALL.MM` file, 71 MB in all): **BSP1_DLPFC has the same problem** (494 `ALL.MM` columns, 409 rail ids in `ALL.ID`). The `ALL.MM` columns equal the `ALL.ID` rail ids in the other 8,865 projects with junction files (8,788 SRA, 32 GTEx, 33 TCGA, 4 ANSWER_ALS, 5 TARGET_ALS and 3 ega); the 14 SRA projects without junction files have no `ALL.MM` either. So the 3 LIBD projects are the only ones, and the fix (drop the empty columns) applies to BSP1_DLPFC too, after checking its counts against its `recount_qc` totals as for BSP2.
   * Done on 2026-12-17 (`03_scan_merged_table.sh`): the merged 2020 SRA junction table (138 GB, 228,692,736 junctions, 315,479 rail ids) has no malformed rows, no rail twice in a junction, and no sample count or coverage sum that differs from its entries. 47 counts equal a junction coordinate, all small counts (such as 54 or 69) of junctions that start near the beginning of an unplaced contig or of chrEBV, each in a different sample: coincidences, not the mouse problem. There is no merged junction table for GTEx or TCGA at JHPCE.
   * Done on 2026-12-18 (`06_check_large_counts.sh`): **all 8,183 counts of 1 million or more (in 2,070 samples) are right.** Each equals the unique plus multimapping reads of the same junction in the sample's STAR junction file, and none is larger than the sample's input reads (the largest share is 99% of the reads of SRR7540959, a targeted experiment). The largest are at hemoglobin alpha (chr16) and the SMN1/SMN2 region (chr5). So, unlike mouse, the merged human junction table has no bogus counts.
   * Done on 2026-12-16 for SRR6757165 (`code/human/02_junctions/02_cut_sjout_sample.R`, with the 20 MB of SRP133209 junction files): its published junctions are exactly the 50,147 lines of its cut STAR file, all in chr1 to chr7, with counts equal to STAR's unique plus multimapping reads (the glued last line was read correctly, with count 1). The other 35 samples of SRP133209 have 57% to 59% of their junction reads after chr7, and bamcount saw 314,000 reads with junctions there for SRR6757165. So its published junctions miss chr8 to chrM, more than half of them. Its gene and exon sums are not affected. Fix in phase 2: realign SRR6757165 and replace its junctions in the SRP133209 files.
   * GTEx: the per-run files of all 19,214 recount3 GTEx samples are at JHPCE in `gtex_monorail_output/recount_pump_output`: 9,911 in `gtexv6/82/SRP012682/<last 2>/<run accession>` (SRA layout, including the 146 samples sequenced more than once and the 133 of STUDY_NA) and 9,303 in `gtexv8/v8/gtexv8/<last 2>/<sample id>` (files named `<sample id>!gtexv8!hg38!rsync.*`). The originals at `/dcl02` were moved to JADE under Kasper's dbGaP DUA 8716; the scan reads only the exon count, STAR junction, bamcount AUC and junction files and STAR logs of this copy. `01_scan_runs.sh` and `02_check_sjout_ends.sh` take `SOURCE=gtex` (`00_list_samples_gtex.sh` lists the samples).
   * Done on 2026-12-16 for GTEx (summary in `processed-data/human/03_per_run/05_summarize_scan_gtex`): all 19,214 samples are complete. 40 runs have a second done marker without a directory, and none of the 96 STAR junction files that end before the unplaced contigs is flagged by the mouse rule.
   * TCGA: the per-run files of all 11,348 recount3 TCGA samples are at JHPCE in `tcga_monorail_output/recount_pump_output/ga/tcga/<last 2>/<GDC file id>` (files named `<id>!tcga!hg38!gdc.*`, 7.0 TB), plus 25 folders of samples that are not in recount3. `00_list_samples_tcga.sh` lists the samples from the TCGA metadata (0.3 MB), and the scripts take `SOURCE=tcga`.
   * Done on 2026-12-17 for TCGA (summary in `processed-data/human/03_per_run/05_summarize_scan_tcga`): all 11,348 samples are complete, each with one finished attempt, and none of their STAR junction files ends before the unplaced contigs.
5. **Sources without files at JHPCE** (LIBD, ega, ANSWER_ALS, TARGET_ALS). Checks 1.1 and 1.3 still work with the remote BigWig files. Ask Chris where their per-run files are.

Then a summary of what is wrong, if anything, before deciding on any fix.

## Phase 2: fixes, only for what phase 1 finds

Phase 1 found 4 problems to fix (the other checks found nothing wrong). Gene sums and BigWig files need no changes. All fixes go to one release folder with the mouse files (phase 3).

1. **Exon sums of the 467 tranche 4 projects** (15,472 samples with the values of the next sample, in all 6 annotations). The 2020 unifier table (`srav3_human_exons/all.exon_counts.rejoined.4.tsv.gz`, 57 GB at JHPCE) has the right values, so the fix takes each sample's own column from it instead of remaking anything (code in `code/human/05_fix_exons`):
   * `01_split_rejoined4.sh`: reads the unifier table and writes one file per project with its samples' own columns (`col_rebuilt` of `04_tranche4_shift/columns.tsv.gz`), for all the samples of the 467 projects (affected or not), keyed by exon id.
   * `02_make_exon_sums.R`: writes the 6 exon files of each project in the published layout (same 2 `##` lines, same rows in the same order, same sample columns), by exon id.
   * Checks: the samples that are not affected (16,559 in tranche 4, 1 or more in the 28 partly affected projects) must be identical to their published values, and every sample's chrM exon sums must equal the ones rebuilt from its per-run file in step 1.3. A pilot with SRP026454 (3 affected samples) and SRP150244 (3 affected samples and 1 that is not) compares the full files of all 6 annotations first.
   * Checked on 2026-12-18 (instead of the Qser1 check, which was about gene sums, which this does not remake): the published exon files have many rows with the same exon id (for example 730,576 of 1,377,602 rows in G029, and 3,042,146 of 4,304,592 in F006), since exons of several transcripts share coordinates, but such rows always have the same values (in SRP150244, all 4 annotations with repeated ids), and the row order is the same in every project (SRP026454 and SRP150244 have identical row ids in G029). So filling the rows by exon id is safe.
   * Size: 59 GB of new exon files (the published files of these projects are 70 GB, from `00_download_published.sh`, all 2,802 checked with their sizes and `gzip -t`).
   * Done on 2026-12-21. The pilot matched its expectations (SRR7290300, not affected, is identical in all 6 annotations). The full build (`02_make_exon_sums.sh`, 200 samples at a time) wrote the 2,802 files of the 467 projects to `processed-data/human/05_fix_exons/02_make_exon_sums/release` (not in git), with one comparison per project in `02_make_exon_sums/comparisons`.
   * Uncertain columns: the build found 115 unaffected samples of SRP157044 whose values changed. `04_tranche4_shift.R` gives each sample the first unifier column with its chrM values, which is wrong when those values are not unique (for example all zeros). 206 samples in 11 projects are in that case (137 unaffected, 69 affected, 2 of them with no column at all). `03_candidate_columns.R` lists, for each, the columns no other sample uses in its block of the unifier table (443 columns), `03_extract_candidates.sh` reads them, and `04_match_candidates.R` finds the one whose values (or the next one's, for an affected sample) equal its published G026 values on all 626,403 exons. Each sample matched exactly 1 column (the next best differs on at least 1,519 exons), no column is used twice, and 171 samples got a new column. The 11 projects were split and rebuilt again with the new map (`04_match_candidates/columns.tsv.gz`).
   * Result: in all 467 projects, no sample that is not affected changes in any annotation, and every affected sample changes in G026, G029, F006 and R109 (only ERCC and SIRV, mostly zeros, stay the same for some).
2. **Junction files of BSP1_DLPFC, BSP2_DLPFC and BSP2_HIPPO**: drop the empty columns of `ALL.MM`, so that column k has the counts of the k-th rail id of `ALL.ID`, after checking BSP1_DLPFC against its `recount_qc` totals like BSP2 (about 0.5 GB to download for BSP1_DLPFC).
   * Done on 2026-12-21 (`code/human/02_junctions/08_bsp_fix_mm.R`, after downloading the 576 MB of BSP1_DLPFC files): in each of the 3 projects, the number of columns with counts equals the number of rail ids of `ALL.ID` (409, 420 and 406), and the k-th column with counts has the junction totals of the `recount_qc` of the k-th rail id for every metadata sample (409, 398 and 396; the published files, as `recount3::create_rse()` reads them, give the right totals to only 3, 26 and 5). The new `ALL.MM` files keep only those columns, in the same order, with the same header lines and entries; read back as `create_rse()` does, all metadata samples have their `recount_qc` totals. `ALL.ID` and `ALL.RR` stay as published. The files are in `processed-data/human/02_junctions/08_bsp_fix_mm/release/LIBD/junctions/` (1.1 GB, not in git), and the checks in `08_bsp_fix_mm/checks.tsv`.
   * The `UNIQUE.MM` files of the 3 projects have the same problem (same dimensions as `ALL.MM`, and `UNIQUE.ID` is the same as `ALL.ID`). `recount_qc` has no totals for them, so `09_bsp_fix_unique.R` (after downloading the 1.39 GB of `UNIQUE.MM` and `UNIQUE.ID` files) checks them against `ALL.MM`: the same columns have counts, and every `UNIQUE` entry has an `ALL` entry in the same row and column with a count that is not larger, so each column is the same sample in both. The new `UNIQUE.MM` files (1.1 GB) are next to the `ALL.MM` ones, and the checks in `08_bsp_fix_mm/checks_unique.tsv`. A scan of the `UNIQUE.MM` headers of all projects (`07_mm_dimensions.sh` with `TYPE=UNIQUE`) found no other project with this problem: the 202 projects with `UNIQUE` files other than these 3 have as many columns as rail ids (8,677 SRA projects have no `UNIQUE` files).
3. **SRR6757165** (SRP133209): realign it with the recount-rs5 image and the hg38 references (as in `code/mouse/06_realign`; its FASTQ files need your approval to download), then replace its junctions in the SRP133209 junction files (`04_patch_junctions.R`, or remake the 3 files for this 36-sample project).
4. **SRR6496905** (SRP131037): its `bamcount_auc.tsv` is blank, so its `recount_qc` `bc_auc` values are 0. Compute them from its BigWig files (as the other samples' AUC values match their BigWig files; to check on a few samples first) and fix the SRP131037 `recount_qc` metadata file.

## Phase 3: release

Final check, release manifest and md5 sums, and an email to Chris et al., like for mouse. Human files would go to `release/human/...`, next to the mouse ones.

## Rough costs

| Step | Work | Estimate |
|---|---|---|
| 0 | Renames and path changes | A few hours |
| 1.1 | About 115,000 streamed file headers | A few hours |
| 1.2 | About 1 million files read on DCS04 | About a day |
| 1.3 | 319.2 GB streamed, about 360,000 local exon count files read | 1 to 2 days |
| 1.4 | One 138 GB local file, plus the flagged projects' junction files | Hours |
| 2 | Exon files: 3 passes over the 57 GB unifier table, 70 GB downloaded and 59 GB written (done on 2026-12-21); the rest is small | A few days |

## Decisions needed

* The repository layout: the full mouse/human split (recommended) or human next to the current mouse layout.
* Whether to check the 4 large annotations in full (1.3), or G026 in full plus a random set of projects for the others (proposed).
* Whether to ask Chris now about the per-run files of TCGA and the sources added after the original release.
