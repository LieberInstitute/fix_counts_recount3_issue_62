/* Scans STAR junction files (see 01_scan_sjout.sh). Compile with gcc -O2.
 *
 * scan_sjout <chrName.txt> <n main chromosomes> < list
 *   list: organism, source, project, sample, and folder with a *.sjout.zst file.
 * Writes one line per sample: those 4 columns, status (ok, no file, zstd failed),
 * lines, malformed lines, lines out of order, junctions with reads, their unique and
 * multimapping reads, last chromosome and, for files that end in a main chromosome,
 * the reads with junctions of the bamcount_jx file in later main chromosomes, and in
 * later contigs (-1: no file or not needed). */
#define _GNU_SOURCE
#include <glob.h>
#include <search.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char *chr[4096];
static int n_chr;
static int chr_index(const char *s, size_t n) {
    static int last = 0;
    if (strlen(chr[last]) == n && !memcmp(chr[last], s, n)) return last;
    for (int i = 0; i < n_chr; i++)
        if (strlen(chr[i]) == n && !memcmp(chr[i], s, n)) return last = i;
    return -1;
}
static FILE *open_one(const char *dir, const char *pattern) {
    char cmd[8192];
    glob_t g;
    snprintf(cmd, sizeof cmd, "%s/%s", dir, pattern);
    if (glob(cmd, 0, NULL, &g) || g.gl_pathc != 1) return NULL;
    snprintf(cmd, sizeof cmd, "zstd -dcq '%s' 2> /dev/null", g.gl_pathv[0]);
    globfree(&g);
    return popen(cmd, "r");
}
int main(int argc, char **argv) {
    char *line = NULL, *row = NULL;
    size_t cap = 0, rcap = 0;
    ssize_t len;
    int n_main = atoi(argv[2]);
    FILE *f = fopen(argv[1], "r");
    if (!f) return 1;
    while ((len = getline(&line, &cap, f)) > 0) {
        line[strcspn(line, "\n")] = 0;
        chr[n_chr++] = strdup(line);
    }
    fclose(f);
    while ((len = getline(&row, &rcap, stdin)) > 0) {
        row[strcspn(row, "\n")] = 0;
        char *dir = strrchr(row, '\t');
        *dir++ = 0;
        long n = 0, bad = 0, unordered = 0, with = 0, main_after = -1, other_after = -1, pstart = -1;
        long long uniq = 0, multi = 0;
        int last = -1;
        const char *status = "ok";
        if (!(f = open_one(dir, "*.sjout.zst"))) {
            printf("%s\tno file\t0\t0\t0\t0\t0\t0\t\t-1\t-1\n", row);
            continue;
        }
        while ((len = getline(&line, &cap, f)) > 0) {
            n++;
            char *p = strchr(line, '\t');
            int c = p ? chr_index(line, p - line) : -1;
            long v[8];
            int k = 0;
            while (p && *p == '\t' && k < 8) {
                char *s = ++p;
                v[k] = 0;
                while (*p >= '0' && *p <= '9') v[k] = v[k] * 10 + (*p++ - '0');
                if (p == s) break;
                k++;
            }
            if (c < 0 || k != 8 || (*p != '\n')) { bad++; continue; }
            if (c < last || (c == last && v[0] < pstart)) unordered++;
            last = c;
            pstart = v[0];
            if (v[5] + v[6] > 0) with++;
            uniq += v[5];
            multi += v[6];
        }
        if (pclose(f)) status = "zstd failed";
        if (last >= 0 && last < n_main && (f = open_one(dir, "*.bamcount_jx.tsv.zst"))) {
            main_after = other_after = 0;
            while (getline(&line, &cap, f) > 0) {
                int c = chr_index(line, strcspn(line, "\t"));
                if (c > last) { if (c < n_main) main_after++; else other_after++; }
            }
            if (pclose(f)) main_after = -2;
        }
        printf("%s\t%s\t%ld\t%ld\t%ld\t%ld\t%lld\t%lld\t%s\t%ld\t%ld\n", row, status, n, bad, unordered, with, uniq, multi,
               last < 0 ? "" : chr[last], main_after, other_after);
    }
    return 0;
}
