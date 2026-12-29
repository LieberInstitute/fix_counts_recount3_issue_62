# Final checks of all the files

The checks of 2026-12-28 and 29, before the release: they fill the gaps of the earlier ones. What they mean, with the results of all the checks, is in [`CHECKS.md`](../../CHECKS.md).

The scripts run on JHPCE as SLURM jobs, from this folder. Their outputs go to `processed-data/final_checks/<step>`; the large ones are not in git.

## Junctions of STAR

1. `01_scan_sjout.sh` (`scan_sjout.c`): reads all the STAR junction files at JHPCE, and counts their malformed lines, junctions, reads, and the last chromosome of each one.
2. `02_compare_junctions.py`: compares them with `recount_qc`, and lists the files that could be cut off (`flagged.tsv`). `02_check_flagged.sh` compares those with the junctions that bamcount saw, by chromosome. A file is cut off if it lacks the end (`missing.tsv`).
9. `09_download_SRR6040024.sh` and `09_fix_qc_SRR6040024.py`: the only new one, SRR6040024 (SRP117703, mouse). It was aligned again with `code/mouse/06_realign/04_realign_runs.sh`, its junctions were replaced with `code/mouse/05_junctions/04_patch_junctions.sh`, and these scripts download its reads and update its `recount_qc`.

## Public files

3. `03_list_public.py`: lists all the public human and mouse files, with their sizes and checksums (1,101,156 files).
4. `04_list_files.py`: the files to compare, in 4 sets. `05_download.sh` downloads them to JHPCE. They were deleted after the checks.

    | Set | Files | Contents |
    |---|---|---|
    | `junctions` | 37,895 | `ALL.MM` and `ALL.ID` of every project |
    | `genes` | 101,431 | Genes of `G029`, `F006` and `R109`; genes and exons of `ERCC` and `SIRV` |
    | `newer` | 339 | `G026` and `M023` of the projects without per-run files at JHPCE |
    | `exons` | 798 | Exons of `G026`, `G029`, `F006` and `R109` of 200 human SRA projects chosen at random, 20 of each tranche |

## Counts, with a checksum per sample

The checksum of a sample is the sum of each count times a random 64-bit number of its row, modulo 2^64. As the count of a gene is the sum of its disjoint exons, the checksum of the published file can also be calculated from the per-run file of the sample. A count that changes, or that is in another row or sample, changes the checksum.

6. `06_weights.sh` (`06_weights.R`, `06_weights.py`): the random number of each row of each annotation, and the ones of each disjoint exon.
7. `07_per_run.sh` (`fingerprint.c`): the checksums from the per-run files of all the samples.
8. `08_read_public.sh <set>`: the checksums of the public files. It also compares the files with the checksums of S3, and fails if a file does not decompress.
10. `10_compare_counts.py`: compares them. For the set `newer`, it compares the genes and exons that are also in the new annotations with the new counts, which were made from the BigWig files, and the genes with 1 exon segment with their exon.
11. `11_compare_mm.py`: junctions and reads of each sample in the public junction files, read as recount3 does, against its `recount_qc` (downloaded by `11_get_recount_qc.sh`).
17. `17_release_junctions.sh`: the same, for the junction files of the 38 projects that the release replaces.

## BigWig files

12. `12_zst_sizes.sh` and `12_bigwig_sizes.py`: sizes of the public BigWig files, against the ones at JHPCE that the new counts were made from.
13. `13_download_bigwigs.sh`: downloads the 7 files with another size, and the 263 files of the LIBD project DGGCL, which was not in recount3's list of projects.
14. `14_add_DGGCL.sh`: checks the coverage of these files, and adds DGGCL to the new counts (`code/gencode_latest`).
15. `15_other_attempts.sh`: some runs were aligned more than once in 2019 and 2020. This compares, by checksum, the public BigWig files of all of them with the ones that have the coverage of `recount_qc`, as another attempt can give a file of the same size with other contents. Of 6,622 runs, only the 7 of step 12 are different.
16. `16_copy_bigwigs.sh`: copies the files of these 7 runs that match their counts, for the release.
