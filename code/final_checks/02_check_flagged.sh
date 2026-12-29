#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=8G
#SBATCH --job-name=02_check_flagged
#SBATCH -c 16
#SBATCH -t 0-02:00:00
#SBATCH -o logs/02_check_flagged.txt
#SBATCH -e logs/02_check_flagged.txt

## For the samples flagged by 02_compare_junctions.py: reads with junctions in each
## chromosome of the STAR junction file, and of the bamcount file of the same run, which
## was written independently. A file with a missing part has no (or few) reads in some
## chromosomes where bamcount has many.
##
## Writes processed-data/final_checks/02_compare_junctions/by_chromosome.tsv.gz: organism,
## source, project, sample, chromosome, reads of the STAR and bamcount files; and
## missing.tsv: the samples with a chromosome with at least 1,000 bamcount reads (and 1%
## of those of the sample), and a ratio of STAR to bamcount reads less than 10% of the
## one of the whole sample
## Usage: sbatch 02_check_flagged.sh

set -e -o pipefail
date
P="$(git rev-parse --show-toplevel)/processed-data"
D="${P}/final_checks/02_compare_junctions"
one() {
    local sj jx
    sj=$(find "$5" -maxdepth 1 -name '*.sjout.zst')
    jx=$(find "$5" -maxdepth 1 -name '*.bamcount_jx.tsv.zst')
    awk -F'\t' -v OFS='\t' -v id="$1"$'\t'"$2"$'\t'"$3"$'\t'"$4" '
        FILENAME == "/dev/fd/63" || FNR == NR { if (NF == 9) { a[$1] += $7 + $8; c[$1] = 1 }; next }
        { b[$1]++; c[$1] = 1 }
        END { for (k in c) print id, k, a[k] + 0, b[k] + 0 }' <(zstd -dcq "${sj}" 2> /dev/null) <(zstd -dcq "${jx}" 2> /dev/null)
}
export -f one
zcat "${P}/gencode_latest/15_list_samples/bigwigs.tsv.gz" |
    awk -F'\t' -v OFS='\t' 'NR == FNR { if ($0 !~ /why/ && $21 != "unordered lines") f[$1, $3, $4] = 1; next } ($1, $3, $7) in f { print $1, $2, $3, $7, $5 }' "${D}/flagged.tsv" - |
    xargs -P 16 -d '\n' -n 1 bash -c 'IFS=$'"'\t'"' read -r a b c d e <<< "$1"; one "$a" "$b" "$c" "$d" "$e"' _ |
    LC_ALL=C sort | gzip > "${D}/by_chromosome.tsv.gz"
zcat "${D}/by_chromosome.tsv.gz" | awk -F'\t' -v OFS='\t' '
    BEGIN { print "organism", "source", "project", "sample", "chromosome", "star_reads", "bamcount_reads", "ratio", "sample_ratio" }
    { k = $1 FS $2 FS $3 FS $4 }
    k != last { flush() ; last = k; n = 0; a = 0; b = 0 }
    { n++; chr[n] = $5; s[n] = $6; r[n] = $7; a += $6; b += $7 }
    END { flush() }
    function flush(i) { for (i = 1; i <= n; i++) if (r[i] >= 1000 && r[i] >= b / 100 && a && s[i] / r[i] < 0.1 * a / b) print last, chr[i], s[i], r[i], s[i] / r[i], a / b }' > "${D}/missing.tsv"
echo "Samples checked: $(zcat "${D}/by_chromosome.tsv.gz" | cut -f 1-4 | uniq | wc -l)"
echo "Samples with a chromosome with a part missing: $(tail -n +2 "${D}/missing.tsv" | cut -f 1-4 | uniq | wc -l)"
tail -n +2 "${D}/missing.tsv" | cut -f 5 | sort | uniq -c
date
