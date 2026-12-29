# Gene and exon counts for the latest GENCODE releases

Status: proposed on 2026-12-21. Phase 1 and the timing of megadepth (part of step 2.2) ran on 2026-12-22. The realignment of the 237 mouse samples with broken BigWig files finished on the same day, and the pilot (phase 2) on 2026-12-23. The full run (phase 3) finished on 2026-12-25. The LIBD project DGGCL was added on 2026-12-29. For a summary of all the checks, see [`CHECKS.md`](CHECKS.md).

Decided on 2026-12-21: GENCODE M25 for mouse; the GTEx and TCGA BigWig files at JHPCE can be used, as the same files are public on the recount3 mirrors; the BigWig files of samples without files at JHPCE (human and mouse) can be downloaded to JHPCE; no newer RefSeq or FANTOM annotations for now.

Decided on 2026-12-22: add the latest human RefSeq (`GCF_000001405.40-RS_2026_11`), summed together with GENCODE v50; one row per unique exon in the new exon files; and realign the 237 mouse samples whose BigWig files are broken.

## Why

recount3's human gene and exon counts use GENCODE v26 (`G026`, 2017) and v29 (`G029`, 2018), and its mouse counts use GENCODE M23 (`M023`, 2019). GENCODE has grown a lot since then, mostly in the last 2 years. In human, v47 added 15,638 genes, 15,624 of them long noncoding RNA genes, for 78,733 genes in v50. From v46 to v50 the number of transcripts rose from 254,070 to 644,292 (GENCODE human release statistics). The recount3 gene and exon count files have not been updated in a long time.

## Goal

Add gene and exon count files for the latest GENCODE annotation for every recount3 sample whose BigWig coverage files we can reach. The new annotation is added next to the current ones, as `G029` was added next to `G026`. Users would pick it with `recount3::create_rse(annotation = "gencode_v50")`, and nothing they use today changes:

* Human: GENCODE v50 (June 2026, GRCh38), the latest release, with the comprehensive annotation (for the reference chromosomes alone, `gencode.v50.annotation.gtf.gz`, 124.5 MB). Step 1.3 checks which GTF file `G026` came from (it has 63,856 genes, more than the reference chromosomes of v26), so that v50 uses the same kind of file. Suggested short name: `G050`.
* Mouse: GENCODE M25 (April 2020), the last release on GRCm38 (see [Mouse: GRCm38 or GRCm39](#mouse-grcm38-or-grcm39)). Comprehensive annotation, `gencode.vM25.annotation.gtf.gz`, 28.5 MB. Suggested short name: `M025`. It will also be useful to anyone who still works with GRCm38 and wants its latest GENCODE annotation.

The junction files do not change, since junction counts do not depend on the annotation. The only part of them that does is which junctions `ALL.RR` marks as annotated, which could be updated later (out of scope here).

## Mouse: GRCm38 or GRCm39

recount3 aligned the mouse samples to GRCm38, so the mouse BigWig files have GRCm38 coordinates. GENCODE moved mouse to GRCm39 at M26 (2021), and the latest release is M39. **M25 (April 2020) is the last GENCODE mouse release on GRCm38.**

Lifting M39 over to GRCm38 (UCSC chains or Liftoff) would only be an approximation. Some genes would not map back, or would map split up. It would also miss what aligning to GRCm39 would change: regions fixed or added in GRCm39 are not in GRCm38 at all, and reads that align better to the new assembly would still be where GRCm38 placed them. So the options were:

1. **GENCODE M25 on the current GRCm38 BigWig files.** Chosen on 2026-12-21, as switching to another assembly is a much larger change. This is a smaller step from M23 than v50 is from v26 in human, but it uses the same method and the same checks as human, and the counts would be exact.
2. **Realign all mouse samples to GRCm39** with recount-pump, and then use M39. That gives new BigWig, junction and count files for every mouse sample (about 418,000), much like making a new recount3 mouse release. It is a separate project with its own plan, and is not part of this one.
3. No new mouse annotation in this update: human only.

Human has no such problem: GRCh38 is still the current human assembly, and the recount3 hg38 reference uses GENCODE's chromosome names (`chr1`, ..., `chrM`).

## Method: counts from the BigWig files

The 2020 per-run `exon_bw_count` files only have the coverage of the disjoint exons of the 2020 annotations, so they cannot give counts for new exons. The base-level coverage of every sample is in its BigWig files, though, so the counts of any annotation on the same assembly can be computed from them.

Monorail already has a workflow for this, [`monorail-external/reannotation`](https://github.com/langmead-lab/monorail-external/tree/master/reannotation) (Chris Wilks, last updated in March 2026):

1. `exons_from_GTF2monorail_input_BED_file.py` turns the GTF file into a BED file of exon segments, labeled with their genes and exons.
2. megadepth 1.2.0 (`--annotation <bed> --sums-only`) sums the coverage of each segment from each sample's `all.bw` file. recount3's sums come from all the reads, so `unique.bw` is not used.
3. `sum_by_gene_and_exon.py --integers-only` adds the segments up into gene and exon sums. As in recount3, a segment shared by overlapping genes counts towards each of them.
4. **Not written yet (a TODO in its README):** putting the per-sample sums together into one gene and one exon matrix per project. We would write this step in the recount3 format (file names, the 2 `##` header lines, rows matching the annotation's GTF file, columns by `rail_id`), and offer it to monorail-external as a pull request.

This is the same idea as the megadepth rebuilds of the mouse fix (`code/mouse/02_unify/01_unify.sh`), which reproduced the 2020 per-run files exactly from the BigWig files. So we don't need the recount-unify unifier for the gene and exon sums. Nor do we need any of the adjustments made to match the 2020 files (the Qser1 and BX908741.1 counts, row orders copied from the published files, rebuilt per-run files, realigned runs).

Known difference: BigWig files store coverage as 32-bit floats, so megadepth can be off by 1 for exons whose sum is above 16,777,216 (exon 137,147 of ERR590405 in mouse: 2,000,495,442 instead of 2,000,495,443). The 2020 sums were computed from the BAM files, not from the BigWig files. Step 2.1 measures how often this happens.

## Which samples have BigWig files at JHPCE

From step 1.1, on 2026-12-22 (`processed-data/gencode_latest/02_bigwig_summary/summary.tsv`). A sample counts as having a BigWig file if its `all.bw` file (or `all.bw.zst`) starts as a BigWig file.

| Organism | Source | Samples in recount3 | With a BigWig file at JHPCE | Size of these files | Without |
|---|---|---|---|---|---|
| human | sra | 329,290 | 316,442 (8,677 projects) | 17.2 TB | 12,848 |
| human | gtex | 19,214 | 19,214 | 2.8 TB | 0 |
| human | tcga | 11,348 | 11,348 | 1.9 TB | 0 |
| human | LIBD, ega, ANSWER_ALS, TARGET_ALS | 12,898 | none: no per-run files at JHPCE | | 12,898 |
| mouse | sra | 417,966 | 416,622 (30,382 of them only as `.all.bw.zst`) | 15.8 TB | 1,344 |

The samples without a BigWig file at JHPCE (`missing_by_project.tsv`, 163 projects):

* human SRA: 12,847 samples of the 125 projects added after 2020, which have no files at JHPCE, and 1 sample of SRP090849 whose file is not a BigWig file;
* mouse: 1,107 samples of 28 projects with no folder at JHPCE; 232 samples of 9 projects whose `all.bw` files are all zeros (SRP002888, SRP011988, SRP019988, SRP031888, SRP049508, SRP164888, SRP165908, SRP188988, SRP223888: the files were decompressed in 2020 and the decompression failed; the `.zst` files are gone); 5 samples with an empty file.

Folders: 1,493 human SRA samples and 40 GTEx samples have their files in a different attempt folder than the one the earlier scans picked (that folder no longer exists); the inventory uses any attempt folder that has the file.

## Phase 1: inventory and annotation

1. **BigWig inventory** (`code/gencode_latest/01_bigwig_inventory.sh` and `02_bigwig_summary.sh`). For every sample of the recount3 metadata, look for its `all.bw` file at JHPCE (or `all.bw.zst`), in the folders that the earlier scans used (`code/human/03_per_run`; for mouse, the realigned runs of `code/mouse/06_realign` first, then the backups), or in any other attempt folder of the run. Only the first 4 bytes of each file are read, to check that it starts as a BigWig (or zstd) file. Only `all.bw` is needed: the counts come from all reads, and GTEx keeps `unique.bw` only as `.zst`. Done on 2026-12-22; results in [the table above](#which-samples-have-bigwig-files-at-jhpce).
2. **Samples without BigWig files at JHPCE** (human and mouse). recount3 serves the BigWig files of every sample on its mirrors (`.../base_sums/...`). Download the `all.bw` file of each of them to JHPCE (decided on 2026-12-21). First list their URLs and sizes with HEAD requests (the total goes in this plan before downloading), then download with resumable, checked transfers, as for the FASTQ files of `code/human/07_realign`. They are the human samples of LIBD, ega, ANSWER_ALS, TARGET_ALS and the 125 SRA projects added after 2020, and any human or mouse samples that 1.1 finds without files. The ANSWER_ALS BigWig files are not where recount3 expects them, which we need to check with Chris.
   * Listed on 2026-12-22 with HEAD requests to S3 (`code/gencode_latest/04_list_missing_urls.sh`). 14,945 of the 27,090 samples have their `all.bw` file on S3, about 1.28 TB:

     | Source | On S3 | GB | Not on S3 |
     |---|---|---|---|
     | human sra | 2,239 (21 projects) | 205.3 | 10,609 (105 projects) |
     | human ANSWER_ALS | 1,398 | 414.7 | 831 (ANSWER_ALS and ANSWER_ALS_V5) |
     | human LIBD | 1,203 | 341.2 | 0 |
     | human TARGET_ALS | 683 | 228.8 | 0 |
     | human ega | 8,783 | 59.9 | 0 |
     | mouse sra | 639 (14 projects) | 34.8 | 705 (23 projects) |

   * All the SRA projects that are not on S3 were added to recount3 after 2020: the 105 human projects are among the 125 above, and the files of the 23 mouse projects were made from 2021 to 2025. IDIES has less data than S3, and the per-run files of the samples processed after 2020 were not kept, so we don't expect to find these 12,145 files. The only way to include these samples would be to align them again.
   * Downloaded on 2026-12-22 (`10_download_bigwigs.sh` and `11_check_downloads.sh`), with checks of the size, the S3 checksum and the BigWig magic number: 14,708 of the 14,945 files are complete (1.28 TB), including all the human ones.
   * **The other 237 files are broken on S3 too**: they are all zeros, or empty (`10_download_bigwigs/not_ok.tsv`). They are exactly the 232 zeroed and 5 empty mouse files at JHPCE, from 9 projects (SRP002888, SRP011988, SRP019988, SRP031888, SRP049508, SRP164888, SRP165908, SRP188988 and SRP223888), so the BigWig files that recount3 serves for these samples have been unusable since they were uploaded. They need to be realigned, both for `M025` and to replace the public files: started on 2026-12-22 with `code/mouse/06_realign/04_realign_runs.sh` (runs of `10_list_broken_bigwigs.sh`, 355 GB of `.sra` files), checked against their other 2020 files with `11_check_rebuilt_bigwigs.sh`. All 237 have the same exon sums, junctions and AUC file as in 2020, and a BigWig file with the same total coverage (19 differ by 1 to 5 bases out of 409 million or more, from float rounding).
   * In total, 361,310 of the 372,750 human samples and 417,024 of the 417,966 mouse samples now have a BigWig file at JHPCE. Without one: 11,440 human samples (10,609 SRA and 831 ANSWER_ALS) and 942 mouse samples (705 not on S3 and the 237 broken ones).
3. **Annotation files.**
   * Find which GENCODE GTF file `G026` and `M023` were made from (reference chromosomes only, with the scaffolds, or with the patches and haplotypes), by comparing their genes with the published recount3 GTF files, and use the same kind of file for the new release.
   * Download the GTF files: human v50, 124.5 MB for the reference chromosomes; mouse M25, 28.5 MB; and v26 and M23 for the checks of phase 2.
   * Make the BED files with step 1 of the workflow.
   * Count genes, transcripts, exons and exon segments by gene type. This gives the size of the new files: for a 75-sample project, today's 6 human exon files take 425 MB.
   * Compare with `G026`: which genes are new, which are gone, and which have the same exons in both. The last group is the basis of check 2.3.
   * Done on 2026-12-22 (`05_get_annotations.sh`, `06_make_beds.sh` and `07_annotation_files.sh`):
     * `G026` was made from the `chr_patch_hapl_scaff` file of v26, and `M023` from the `primary_assembly` file of M23: they have the same genes and exon rows.
     * 5,637 genes of `G026` are on scaffolds, patches and haplotypes, with GENCODE names that are not in the genome we aligned to. They have no counts in the 2 projects checked (SRP149665 and SRP133209), and cannot have any. So `G050` uses the `primary_assembly` file of v50, with the scaffolds renamed as in that genome (`chr16_KI270728v1_random` for `KI270728.1`).
     * Sizes:

       | | v26 (`G026`) | v50 (`G050`) | M23 (`M023`) | M25 (`M025`) |
       |---|---|---|---|---|
       | Genes | 63,856 | 78,941 | 55,421 | 55,487 |
       | Transcripts | 217,780 | 646,577 | 142,446 | 142,699 |
       | Exon rows (one per exon and transcript) | 1,299,686 | 5,087,789 | 841,916 | 843,712 |
       | Unique exons | 626,403 | 1,122,047 | 447,558 | 447,978 |

     * v50 against the v26 genes on chromosomes: 29,288 genes have the same exons, 27,205 have different exons, 22,448 are new (21,648 of them lncRNA), and 1,726 gene ids are gone. M25 against M23: 55,270 the same, 136 different, 81 new and 15 gone.
4. **recount3 output for the annotation itself.** Write the gene and exon GTF files that recount3 reads (`human/annotations/gene_sums/human.gene_sums.G050.gtf.gz` and `.../exon_sums/human.exon_sums.G050.gtf.gz`), with the columns of the current files (such as `bp_length`, the length of the union of a gene's exons) and the same rules for exon ids and repeated exons.

   * Done on 2026-12-22 (`07_annotation_files.R`). The same code rebuilds all the exon rows of the published `G026` and `M023` GTF files. The gene rows are the same but for the `bp_length` of 39 human genes and 1 mouse gene, which in the published files is not the length of the union of their exons (ENSG00000273071.1 has 1,027 instead of 573; the unifier's disjoint exons also give 573). This affects RPKM and TPM values of these genes, not their counts.
   * `create_rse()` needs the count rows in the same order as the GTF rows. The first files had one exon row per transcript, as in `G026`.
   * **Unique exons and RefSeq** (`13_unique_exons.sh`, 2026-12-22, which replaces the `G050` and `M025` files above). Each row of the exon files is a unique exon (`recount_exon_id`), with all its gene, transcript and exon ids separated by commas, so an exon of 2 or more genes has several ids in `gene_id` (to document for users). `rtracklayer::import()` reads the same ids in the same order. `R202611` is a provisional name for the new RefSeq annotation.

     | | `G050` | `R202611` | `M025` |
     |---|---|---|---|
     | Genes | 78,941 | 59,274 | 55,487 |
     | Exon rows with repeats | 5,087,789 | 2,142,048 | 843,712 |
     | Unique exons | 1,122,047 | 388,596 | 447,978 |
     | Exons of 2 or more genes | 12,787 | 2,844 | 2,136 |

   * RefSeq: 8,258 of its 67,532 genes are on patches and alternate sequences that are not in the genome we aligned to, and are left out. 15,546 genes, nearly all pseudogenes, have no exon rows, so the whole gene is used as 1 exon, as in `R109`.
   * megadepth sums the BigWig files over the disjoint exons: 1,336,907 for `G050` and `R202611` together (11% more than for `G050` alone), and 476,472 for `M025`. The `exon_map` and `gene_map` files have the first and last disjoint exon of each exon and gene block; the lengths of the pieces add up to the length of every exon and gene.

## Phase 2: checks of the method, on a pilot

Pilot projects: as in mouse, a few dozen projects of each source and size, including the largest samples (for the float rounding), samples without aligned reads, SRR6757165 and SRR6496905.

1. **Same method, old annotation.** Run the workflow with the GENCODE v26 GTF (human) and M23 (mouse), and compare with the published `G026` and `M023` gene and exon sums. For the projects fixed in this repository, compare with the fixed files instead. The sums should be equal, apart from float rounding above 16,777,216. Any other difference means the workflow does not compute sums the way recount3 does (for example, segments shared by overlapping genes, or exons in more than one gene), and must be understood before going on.
   * Done on 2026-12-22 for 46 projects, 4,080 samples (`15_list_samples.sh` picks them, `14_count_maps.R` and `16_count_project.R` make the counts, and `17_compare_published.R` compares them). `16_count_project.R` replaces the workflow: it sums the disjoint exons with megadepth and writes the gene and exon files of a project in the recount3 format.
   * **Damaged BigWig files** (2026-12-23): megadepth ends normally when it can't read parts of a file, and gives sums that are 0 or incomplete. SRR3647494 (SRP076277) is a case, in chr21, chr22 and chrX (`code/chr_sums/14_check_bigwig.sh`). `16_count_project.R` now stops when megadepth reports an error. The run was realigned on the same day (`human_plan.md`, phase 2, item 5), and `15_list_samples.sh` now lists its new BigWig file. The pilot ran before this change and did not keep the megadepth messages.
   * In 31 projects, every gene and exon sum of every sample is the published one. The differences in the other 15 are:
     * Float rounding above 16,777,216, of up to 16, in SRP219514.
     * `ENSMUSG00000074994.5`, in 8 mouse projects: its published sum includes chr2:104,794,504-104,794,657, an exon of only `ENSMUSG00000118575.1`, whose published `bp_length` is wrong (checked in the 49 samples of 2 projects). It also differs in 2 samples of SRP002888.
     * SRP113763 has the wrong counts of issue 62. Its new gene sums are those of the file remade in `code/mouse/02_unify`.
     * **An error of the published files at the end of chrY**, in SRP101669, SRP136989 and SRP178269 (exons), and SRP002888 and SRP019988 (genes and exons, mouse). The per-run files have the new values. See `human_plan.md` for the human projects and `code/mouse/README.md` for mouse: all the projects with this error were found and remade on 2026-12-23 (`code/chr_sums`).
2. **Time and space.** Time megadepth per sample with the v50 BED file, and estimate the full run. Also estimate the size of the new files.
   * First timing, on 2026-12-22 (`code/gencode_latest/03_time_megadepth.sh`): megadepth 1.2.0 (`--annotation --sums-only`) with the current unifier exon BED files (hg38: 2,158,139 rows; GRCm38: 710,078 rows), on 10 samples of each group, picked across file sizes from the smallest to the largest. All 50 runs worked, including the GTEx, TCGA and `.zst` files.
   * The time per sample is about a fixed part plus a part per GB of BigWig file (linear fits with R² from 0.81 to 0.99):

     | Group | Samples | Seconds per sample (mean of the 10) | Fixed part | Per GB | Core hours |
     |---|---|---|---|---|---|
     | human sra | 316,442 | 52.6 | 48.6 s | 73 s | 4,621 |
     | human gtex | 19,214 | 68.8 | 55.3 s | 93 s | 367 |
     | human tcga | 11,348 | 72.6 | 55.7 s | 100 s | 229 |
     | mouse sra (`bw`) | 386,240 | 15.8 | 12.5 s | 89 s | 1,700 |
     | mouse sra (`.zst`, with decompression) | 30,382 | 16.2 | 11.8 s | 96 s | 136 |
     | **Total** | 763,626 | | | | **7,053** |

   * The fixed part is reading the BED file, and grows with its rows: about 23 µs per row in human and 17 µs in mouse. The current BED files have the exons of every recount3 annotation; the BED file that the workflow makes for v50 has 2,283,946 rows, and for M25 833,421, both more than the current ones.
   * **Disjoint exons** (`08_disjoint_exons.sh`), as in the unifier: splitting all the exons of v50 at every exon start and end gives 1,203,460 pieces that do not overlap, and each exon or gene sum is the sum of its pieces. On 3 samples (30 MB, 317 MB and 1.5 GB), all the exon and gene sums are the same as with the BED file of the workflow, and megadepth takes 46 instead of 71 seconds (34% less). So the full run should use disjoint exons, which would lower the human part to about 3,600 core hours.
   * **RefSeq too** (`09_time_refseq.sh`), with RefSeq 109 as a stand-in for the latest release: v50 and RefSeq 109 together have 1,396,744 disjoint exons (16% more), and take 48.4 instead of 46.7 seconds per sample (about 160 core hours more for the 347,004 human samples at JHPCE).
   * About 7,000 core hours is about 1.5 days with 200 cores at a time, or 3 days with 100, before the aggregation into project matrices and the checks. The downloads of phase 1.2 add about 27,000 samples (some 400 core hours more at these rates).
   * Pilot: 30 core hours of megadepth for 4,080 samples with the new annotations (26 seconds per sample).
3. **New annotation.**
   * Run the pilot with v50 and M25.
   * Genes with the same exons in v26 and v50 must have the same sums in both.
   * Each sample's total must fit its `recount_qc` AUC.
   * `recount3::create_rse()` must load each project with all its samples, through `recount3_url` pointing to a local copy of the recount3 layout, as in the mouse test.
   * Done on 2026-12-22 for `G050`, `R202611` and `M025` (`18_test_create_rse.R`). The gene and exon files of 4 human projects (SRA, GTEx and TCGA) and 2 mouse projects load with `create_rse_manual()`, with the new annotation names added to `annotation_options()` and `annotation_ext()` of recount3 1.22.0, and `transform_counts()` works. The 29,494 genes with the same exons in v26 and v50, and the 55,272 in M23 and M25, have the same counts.
   * **Comparison with `recount_qc`**, done on 2026-12-23 (`19_bigwig_auc.sh` and `20_compare_auc.R`). The total coverage of the BigWig file of each sample was compared with its published `bc_auc.all_reads_all_bases`, which is a stricter check than the fit of the sums. They are **equal in 4,079 of the 4,080 samples**, of all the sources, without any rounding, and megadepth had no errors. The other one is SRR6496905, whose published value is 0 (`human_plan.md`, phase 2, item 4), and its total is the corrected value. So each file is the one of its sample, and complete.
   * The sums over the disjoint exons fit these totals in every sample. Their median is 68% of the total coverage in human (59% with `G026`) and 78% in mouse (the same with `M023`).
   * Large changes from the old to the new annotation come from ribosomal and other very abundant RNAs. In mouse, the sums are up to 25% lower with M25, which does not have 3 genes on the ribosomal RNA locus of chr17 (`Gm26917`, `Gm42418` and `AY036118`). In human, they are up to 2.6 times higher in SRP178269, because of `ENSG00000310376` (on `KI270733.1`, with ribosomal RNA repeats), `ENSG00000282885` (chr14, which overlaps `RN7SL2`, a 7SL RNA) and the ribosomal RNA genes of RefSeq (`RNA45SN4`, `RNA28SN4` and others). Users who compare library sizes between annotations need to know this, so it should be in the documentation of the release.

## Check of every BigWig file (done on 2026-12-23)

Before the full run, the total coverage of the BigWig files of all 778,571 samples was compared with their published `bc_auc.all_reads_all_bases` (`21_all_auc.sh` to `23_compare_all_auc.R`; 779 core hours; tables in `processed-data/gencode_latest/23_compare_all_auc`):

| Result | Samples |
| --- | --- |
| Equal | 777,379 |
| Different by at most 15 (rounding), and SRR6329241 | 1,106 |
| Damaged BigWig file | 28 |
| Not in the published metadata | 56 |
| Published value is 0 | 2 |

* No readable file has the coverage of another sample.
* **28 damaged files**: 14 human (13 of SRP090849 and ERR2136250 of ERP104464) and 14 mouse (8 of SRP150473, and 1 each of SRP079238, SRP106908, SRP124513, SRP126053, SRP128877 and SRP170013). They were realigned from their `.sra` files (`24_list_damaged.sh` to `26_realign.sh`). In all 28, the new `exon_bw_count`, junction and `bamcount_auc.tsv` files and STAR statistics are identical to the original ones, and the new BigWig files have no errors, the same exon sums and the expected total coverage (`27_check_realigned.sh`). A few lines of the featureCounts files differ, which recount3 does not use.
* **megadepth does not always report the damage**: with SRR6461393, SRR7313500 and SRR7322716, it gives wrong sums for 2,156 to 9,993 exons with no error and exit status 0. So the total coverage has to be checked, not only the log.
* **15 of the public files are damaged too** (the 14 mouse ones and ERR2136250; same S3 checksums as the files at JHPCE), and have to be replaced in the release. The public files of the 13 SRP090849 runs are right: they are identical, byte by byte, to the realigned ones, so only the copies at JHPCE were damaged, after the upload. See `28_public_damaged/public.tsv`.
* **SRR7334195** (mouse, SRP150473): its `bamcount_auc.tsv` is empty, so its published `recount_qc` has 0 in 7 columns. Fixed in `code/mouse/07_fix_auc`. The other sample with 0 is SRR6496905, which `code/human/06_fix_auc` fixed.
* **SRR6329241** (mouse, SRP120006) was aligned in tranches 5 and 6, and the published files are from tranche 6. `15_list_samples.sh` now uses that copy.
* **56 runs of SRP150473** have files in the backups, but are not in its published metadata or count files. `15_list_samples.sh` now leaves them out, so 778,515 samples are listed.
* The published `recount_qc` files of 10,088 mouse projects have a typo in a column name, `Iintron_sum_%` instead of `intron_sum_%`. The values are right. The other 28 mouse projects and all the human projects have the right name. Fixed on 2026-12-24 in `code/mouse/07_fix_auc/02_fix_intron_name.sh`: the new files (96 MB) will be released with the other fixes. `recount3` 1.25.25 and 1.24.22 also rename the column when reading older copies of the files.

## Phase 3: full run

* SLURM array jobs: one task per group of projects, as for `code/human/04_chrM`.
  * The per-sample sums go to the node's local disk, and only the per-project matrices are kept, with md5 sums.
  * The run can be restarted project by project.
* Check every project:
  * the total coverage of the BigWig file of each sample is its published `bc_auc.all_reads_all_bases`, as in the pilot (`19_bigwig_auc.sh`), to find damaged or wrong files. Done for all of them (see above);
  * every sample of the metadata is a column, or is listed with the reason it is not;
  * the rows match the GTF files;
  * `create_rse()` reads the files, as `code/mouse/03_sync/03_final_check.sh` checks.
* Then the samples of phase 1.2 that can be reached remotely. Not needed: they were downloaded, so they are part of the run.
* Started on 2026-12-24, for 778,515 samples of 18,869 projects:
  * `29_list_tasks.sh` groups the projects into 654 tasks of about 1 hour with 8 cores. The largest projects have their own task, and go first.
  * `30_count_all.sh` and `30_count_all.R` make the counts, with the method of the pilot. They run 25 tasks at a time (200 cores). A project that fails does not stop the others, and running a task again only does the projects that are left. A sample that fails is tried twice.
  * Each file is read back after writing it (`30_check_counts.c`): it needs the ids of the annotation in the right order, a count for each sample in every row, and the sum that each sample had in memory.
  * Test: the 130 files of 41 projects of the pilot (1,250 samples) are the same as those of the pilot (`31_compare_pilot.sh test`).
* Finished on 2026-12-25: 654 tasks, 5,382 core hours, no failures. The new files take 738 GB.
* Checks after the run:
  * `31_compare_pilot.sh all`: all 146 files of the pilot are the same.
  * `33_check_samples.sh`: every project has all its files, with the samples of its published `recount_qc` file. It found 38 mouse samples of 28 projects that were not in the sample list, because the overall list of mouse samples of recount3 (`sra.recount_project.MD.gz`) does not have them. They are the samples that the mouse fixes add back to the published files. `15_list_samples.sh` now adds them, and the 28 projects (8,939 samples) were counted again on 2026-12-28. **The new files had 778,553 samples of 18,869 projects** (778,816 of 18,870 with DGGCL, see below). The only published samples of these projects that they do not have are 665 of ANSWER_ALS_V5, which have no BigWig files. They are part of the 12,145 samples of recount3 without BigWig files (11,440 human and 705 mouse, see phase 1.2), which are not in the new files.
  * `36_added_auc.sh`: the BigWig files of the 38 samples can be read without errors.
  * `32_check_totals.sh`: no sample has more counts than its total coverage. The exons have 87.0% of the human coverage and 82.5% of the mouse coverage. 16 samples with very little coverage have 0 counts (11 of SRP041796, 4 of SRP144485 and 1 of SRP144016). The 28 realigned samples were not compared.
  * `35_low_samples.sh`: 778 samples have less than 5% of their coverage on the exons. Of the 772 that could be read, 759 have most of it on ERCC or SIRV spike-ins, which are not in the new annotations.
  * `34_test_create_rse.sh`: `recount3` loads 14 projects, from all the data sources. In the 4 with older counts to compare, the genes with the same exons have the same counts.
* The published `recount_qc` files have 0 in the intron and junction columns of the 38 samples, and 19 of them also in `bc_auc`, so `transform_counts()` could not scale them. `code/mouse/07_fix_auc/03_fix_added_qc.sh` fills them in, and updates the junction columns of 6 samples whose junctions were repaired. Its 33 files replace those of `01_fix_auc` and `02_fix_intron_name` in the release.
* **DGGCL**, added on 2026-12-29: this LIBD project (263 samples) has count, metadata and BigWig files on S3, but is missing from the list of LIBD samples of recount3 (`human/data_sources/LIBD/metadata/LIBD.recount_project.MD.gz`), which this plan started from. It was found when comparing all the public files with the lists (`code/final_checks`). Its 263 BigWig files were downloaded (`code/final_checks/13_download_bigwigs.sh`), have the coverage of its `recount_qc` file, and were counted as task 655 (`code/final_checks/14_add_DGGCL.sh`). The checks above were run again with it. The release has its 4 new files, and a list of LIBD samples with it (`code/release/10_libd_project_list.py`).

## Phase 4: release

* Done on 2026-12-28: the release folder has these files and all the fixes, with a manifest and md5 sums. See [`release/README.md`](release/README.md). It includes the overall `sra.recount_project.MD.gz` of mouse with the 38 samples added (`code/release/01_project_list.py`), which `available_projects()` uses for the number of samples.
* To do: upload the files (`release/files`), with the scripts of the `release` folder. Adding files does not touch any file that users have cached.
* recount3 R package: versions 1.24.23 (Bioconductor 3.24) and 1.25.26 (devel) add `gencode_v50 = "G050"` and `refseq_r202611 = "R202611"` for human, and `gencode_v25 = "M025"` for mouse. They are ready, and will be released after the upload.
  * The package only lets users pick the annotations it lists for the recount3 servers, so the new files are only usable with a version that lists them. The change can go to both Bioconductor devel and the current release branch (`RELEASE_3_24`), so users get it with a package update within days of the files being uploaded, without waiting for the next Bioconductor release. The fixes reach the users who had not downloaded the old files as soon as they are replaced. The others need 1.24.23 or 1.25.26, which download again the cached files that changed. Older versions do not check it, so their users keep the old files until they remove them, for example with `recount3_cache_rm()`.
* Documentation at <https://rna.recount.bio> (the annotations table and the GTF files).
* Pull request to `monorail-external/reannotation` with the aggregation step (and any fixes to the earlier steps that phase 2 finds).

## Decisions

Decided on 2026-12-21: mouse uses M25; the GTEx and TCGA BigWig files at JHPCE can be used; the BigWig files of samples without files at JHPCE can be downloaded; no newer RefSeq (`R109`) or FANTOM6 (`F006`) annotations for now.

Decided on 2026-12-23: the new RefSeq annotation is `R202611` in recount3.

Decided on 2026-12-28: one update with all the fixes and the new annotations.
