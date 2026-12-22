# Plan: gene and exon counts for the latest GENCODE releases

Status: proposed on 2026-12-21. Only step 1.1 (BigWig inventory) has run.

Decided on 2026-12-21: GENCODE M25 for mouse; the GTEx and TCGA BigWig files at JHPCE can be used, as the same files are public on the recount3 mirrors; the BigWig files of samples without files at JHPCE (human and mouse) can be downloaded to JHPCE; no newer RefSeq or FANTOM annotations for now.

## Why

recount3's human gene and exon counts use GENCODE v26 (`G026`, 2017) and v29 (`G029`, 2018), and its mouse counts use GENCODE M23 (`M023`, 2019). GENCODE has grown a lot since then, mostly in the last 2 years. In human, v47 added 15,638 genes, 15,624 of them long noncoding RNA genes, for 78,733 genes in v50. From v46 to v50 the number of transcripts rose from 254,070 to 644,292 (GENCODE human release statistics). As Andrew Jaffe noted, the recount3 gene and exon count files have not been updated in a long time.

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

| Organism | Source | Samples in recount3 | With BigWig files at JHPCE |
|---|---|---|---|
| human | sra | 329,290 | _step 1.1_ |
| human | gtex | 19,214 | _step 1.1_ |
| human | tcga | 11,348 | _step 1.1_ |
| human | LIBD, ega, ANSWER_ALS, TARGET_ALS | 12,898 | none: no per-run files at JHPCE |
| mouse | sra | 417,966 | _step 1.1_ |

## Phase 1: inventory and annotation

1. **BigWig inventory** (`code/gencode_latest/01_bigwig_inventory.sh` and `02_bigwig_summary.sh`). For every sample of the recount3 metadata, look for its `all.bw` and `unique.bw` files at JHPCE, in the folders that the earlier scans used (`code/human/03_per_run`; for mouse, the realigned runs of `code/mouse/06_realign` first). For SRA, only the first 4 bytes are read, to check that the file starts as a BigWig file. The GTEx and TCGA files were only listed, not opened; since 2026-12-21 they can be used, as the same BigWig files are public on the recount3 mirrors, so the pilot checks that they open.
2. **Samples without BigWig files at JHPCE** (human and mouse). recount3 serves the BigWig files of every sample on its mirrors (`.../base_sums/...`). Download the `all.bw` file of each of them to JHPCE (decided on 2026-12-21). First list their URLs and sizes with HEAD requests (the total goes in this plan before downloading), then download with resumable, checked transfers, as for the FASTQ files of `code/human/07_realign`. They are the human samples of LIBD, ega, ANSWER_ALS, TARGET_ALS and the 125 SRA projects added after 2020, and any human or mouse samples that 1.1 finds without files. The ANSWER_ALS BigWig files are not where recount3 expects them, which we need to check with Chris.
3. **Annotation files.**
   * Find which GENCODE GTF file `G026` and `M023` were made from (reference chromosomes only, with the scaffolds, or with the patches and haplotypes), by comparing their genes with the published recount3 GTF files, and use the same kind of file for the new release.
   * Download the GTF files: human v50, 124.5 MB for the reference chromosomes; mouse M25, 28.5 MB; and v26 and M23 for the checks of phase 2.
   * Make the BED files with step 1 of the workflow.
   * Count genes, transcripts, exons and exon segments by gene type. This gives the size of the new files: for a 75-sample project, today's 6 human exon files take 425 MB.
   * Compare with `G026`: which genes are new, which are gone, and which have the same exons in both. The last group is the basis of check 2.3.
4. **recount3 output for the annotation itself.** Write the gene and exon GTF files that recount3 reads (`human/annotations/gene_sums/human.gene_sums.G050.gtf.gz` and `.../exon_sums/human.exon_sums.G050.gtf.gz`), with the columns of the current files (such as `bp_length`, the length of the union of a gene's exons) and the same rules for exon ids and repeated exons.

## Phase 2: checks of the method, on a pilot

Pilot projects: as in mouse, a few dozen projects of each source and size, including the largest samples (for the float rounding), samples without aligned reads, SRR6757165 and SRR6496905.

1. **Same method, old annotation.** Run the workflow with the GENCODE v26 GTF (human) and M23 (mouse), and compare with the published `G026` and `M023` gene and exon sums. For the projects fixed in this repository, compare with the fixed files instead. The sums should be equal, apart from float rounding above 16,777,216. Any other difference means the workflow does not compute sums the way recount3 does (for example, segments shared by overlapping genes, or exons in more than one gene), and must be understood before going on.
2. **Time and space.** Time megadepth per sample with the v50 BED file, and estimate the full run. Chris's README says a few seconds to 1 to 2 minutes per sample: at 1 minute, the about 778,000 samples at JHPCE take about 13,000 core hours. Also estimate the size of the new files.
3. **New annotation.**
   * Run the pilot with v50 and M25.
   * Genes with the same exons in v26 and v50 must have the same sums in both.
   * Each sample's total must fit its `recount_qc` AUC.
   * `recount3::create_rse()` must load each project with all its samples, through `recount3_url` pointing to a local copy of the recount3 layout, as in the mouse test.

## Phase 3: full run

* SLURM array jobs: one task per group of projects, as for `code/human/04_chrM`.
  * The per-sample sums go to the node's local disk, and only the per-project matrices are kept, with md5 sums.
  * The run can be restarted project by project.
* Check every project:
  * every sample of the metadata is a column, or is listed with the reason it is not;
  * the rows match the GTF files;
  * `create_rse()` reads the files, as `code/mouse/03_sync/03_final_check.sh` checks.
* Then the samples of phase 1.2 that can be reached remotely.

## Phase 4: release

* Upload the new files next to the current ones (`release/human/...` and `release/mouse/...`), with a manifest and md5 sums, as for the fixes. Adding files does not touch any file that users have cached.
* recount3 R package:
  * add `gencode_v50 = "G050"` (human) and `gencode_v25 = "M025"` (mouse) to the annotations of the recount3 servers (`.builtin_annotations()` in `R/utils-organisms.R`, which `annotation_options()` lists);
  * update the documentation, NEWS and tests.
  * The package only lets users pick the annotations it lists for the recount3 servers, so the new files are only usable with a version that lists them. As a new feature, it would go to Bioconductor devel, and reach most users with the next Bioconductor release. The fixes, in contrast, reach every user as soon as the files are replaced, with no package update.
* Documentation at <https://rna.recount.bio> (the annotations table and the GTF files), and an email draft to Chris et al.
* Pull request to `monorail-external/reannotation` with the aggregation step (and any fixes to the earlier steps that phase 2 finds).

## Open questions

Decided on 2026-12-21: mouse uses M25; the GTEx and TCGA BigWig files at JHPCE can be used; the BigWig files of samples without files at JHPCE can be downloaded; no newer RefSeq (`R109`) or FANTOM6 (`F006`) annotations for now.

Still open:

1. Timing: release the fixes of `human_plan.md` and the mouse fix first, or wait and send one update with the fixes and the new annotation? The new annotation adds files and changes none, and users only get it with a recount3 package release (see [Phase 4](#phase-4-release)), while the fixes reach users as soon as the files are uploaded.
