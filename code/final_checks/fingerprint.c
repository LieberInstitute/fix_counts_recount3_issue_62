/* Checksums of the counts of each sample, for gene and exon files and for the per-run
 * files they were made from (see README.md). Compile with gcc -O2.
 *
 * The checksum of a sample is the sum, modulo 2^64, of each count multiplied by the
 * weight of its row, a fixed random 64-bit number. A gene or exon count is the sum of
 * its disjoint exons, so the same checksum can be calculated from the per-run file: the
 * weight of a disjoint exon is the sum of those of the rows that contain it. Any wrong
 * count changes the checksum, and also the plain sum in most cases.
 *
 * fingerprint counts <rows file> < file
 *   file: a gene_sums or exon_sums file, decompressed. rows file: id and weight of each
 *   of its rows, in the same order. Rows with a weight of 0 are not used.
 *   Writes sample, checksum and sum.
 * fingerprint per_run <pieces file> <weights file>... < list
 *   pieces file: chr|start|end of each row of the per-run files. weights file: binary,
 *   for each piece, its weight (uint64) and number of rows (uint64).
 *   list: project, sample and folder. Writes project, sample, status, and the checksum
 *   and sum for each weights file.
 * fingerprint junctions < file
 *   file: an ALL.MM file, decompressed. Writes a line with the rows, columns, entries,
 *   entries found and bad entries, and for each column, its entries and their sum. */
#define _GNU_SOURCE
#include <glob.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char *line;
static size_t cap;
static void die(const char *msg, long i) {
    fprintf(stderr, "fingerprint: %s (row %ld)\n", msg, i);
    exit(1);
}
static uint64_t number(char **p, const char *what, long i) {
    char *s = *p;
    uint64_t x = 0;
    while (*s >= '0' && *s <= '9') x = x * 10 + (*s++ - '0');
    if (s == *p || (*s != '\t' && *s != '\n' && *s != ' ' && *s != 0)) {
        double d = strtod(*p, &s);
        if (s == *p || d < 0) die(what, i);
        x = (uint64_t)(d + 0.5);
    }
    *p = s;
    return x;
}
static int counts(const char *rows_file) {
    FILE *rows = fopen(rows_file, "r");
    char **names = NULL, *row = NULL, *p;
    size_t rcap = 0;
    uint64_t *hash = NULL, *sum = NULL;
    long n = 0, i = 0;
    if (!rows) die("cannot open the rows", 0);
    while (getline(&line, &cap, stdin) > 0) {
        if (line[0] == '#' && line[1] == '#') continue;
        if (!names) {
            line[strcspn(line, "\n")] = 0;
            for (p = line; (p = strchr(p, '\t')); p++) n++;
            names = malloc((n + 1) * sizeof(char *));
            hash = calloc(n + 1, 8);
            sum = calloc(n + 1, 8);
            strtok(line, "\t");
            for (long j = 0; j < n; j++) names[j] = strdup(strtok(NULL, "\t"));
            continue;
        }
        i++;
        if (getline(&row, &rcap, rows) <= 0) die("more rows than expected", i);
        char *t = strchr(row, '\t');
        size_t len = t - row;
        if (strncmp(line, row, len) || line[len] != '\t') die("another row was expected", i);
        uint64_t w = strtoull(t + 1, NULL, 10);
        p = line + len;
        for (long j = 0; j < n; j++) {
            if (*p != '\t') die("too few columns", i);
            p++;
            uint64_t x = number(&p, "not a count", i);
            hash[j] += w * x;
            if (w) sum[j] += x;
        }
        if (*p != '\n') die("too many columns", i);
    }
    if (!names || getline(&row, &rcap, rows) > 0) die("fewer rows than expected", i);
    for (long j = 0; j < n; j++) printf("%s\t%" PRIx64 "\t%" PRIu64 "\n", names[j], hash[j], sum[j]);
    return 0;
}
static int per_run(int n_sets, char **files, const char *pieces) {
    char **ids = NULL, *row = NULL;
    size_t rcap = 0;
    long n = 0, size = 0;
    ssize_t len;
    FILE *f = fopen(pieces, "r");
    if (!f) die("cannot open the pieces", 0);
    while ((len = getline(&line, &cap, f)) > 0) {
        if (n == size) ids = realloc(ids, (size = size ? size * 2 : 1 << 20) * sizeof(char *));
        line[strcspn(line, "\t\n")] = 0;
        ids[n++] = strdup(line);
    }
    fclose(f);
    /* Interleaved by piece */
    uint64_t *w = malloc(n * n_sets * 16), *hash = malloc(n_sets * 8), *sum = malloc(n_sets * 8), v[2];
    for (int s = 0; s < n_sets; s++) {
        if (!(f = fopen(files[s], "rb"))) die("cannot open the weights", s);
        for (long i = 0; i < n; i++) {
            if (fread(v, 8, 2, f) != 2) die("short weights file", s);
            memcpy(w + 2 * (i * n_sets + s), v, 16);
        }
        if (fgetc(f) != EOF) die("long weights file", s);
        fclose(f);
    }
    while (getline(&row, &rcap, stdin) > 0) {
        row[strcspn(row, "\n")] = 0;
        char *dir = strrchr(row, '\t'), cmd[8192];
        const char *status = "ok";
        glob_t g;
        long i = 0;
        *dir++ = 0;
        memset(hash, 0, n_sets * 8);
        memset(sum, 0, n_sets * 8);
        snprintf(cmd, sizeof cmd, "%s/*.all.exon_bw_count.zst", dir);
        if (glob(cmd, 0, NULL, &g) || g.gl_pathc != 1) { printf("%s\tno single file", row); goto end; }
        snprintf(cmd, sizeof cmd, "zstd -dcq '%s' 2> /dev/null", g.gl_pathv[0]);
        globfree(&g);
        f = popen(cmd, "r");
        while ((len = getline(&line, &cap, f)) > 0) {
            if (i >= n) { status = "more rows"; break; }
            char *p = line, *q = ids[i];
            size_t l = strlen(q);
            for (int t = 0; t < 2; t++) if ((p = strchr(p, '\t'))) *p = '|'; else break;
            if (!p || strncmp(line, q, l) || line[l] != '\t') { status = "other rows"; break; }
            p = line + l + 1;
            if (*p < '0' || *p > '9') { status = "not a number"; break; }
            uint64_t x = number(&p, "not a count", i);
            if (x) for (int s = 0; s < n_sets; s++) {
                hash[s] += x * w[2 * (i * n_sets + s)];
                sum[s] += x * w[2 * (i * n_sets + s) + 1];
            }
            i++;
        }
        int code = pclose(f);
        if (!strcmp(status, "ok")) status = code ? "zstd failed" : i == n ? "ok" : i ? "fewer rows" : "empty";
        printf("%s\t%s", row, status);
end:
        for (int s = 0; s < n_sets; s++) printf("\t%" PRIx64 "\t%" PRIu64, hash[s], sum[s]);
        putchar('\n');
    }
    return 0;
}
static int junctions(void) {
    long rows = -1, cols = 0, entries = 0, n = 0, bad = 0;
    uint64_t *count = NULL, *sum = NULL;
    while (getline(&line, &cap, stdin) > 0) {
        if (line[0] == '%') continue;
        char *p = line;
        uint64_t v[3];
        for (int k = 0; k < 3; k++) {
            while (*p == ' ' || *p == '\t') p++;
            v[k] = number(&p, "bad line", n);
        }
        if (rows < 0) {
            rows = v[0]; cols = v[1]; entries = v[2];
            count = calloc(cols + 1, 8);
            sum = calloc(cols + 1, 8);
            continue;
        }
        n++;
        if (v[0] < 1 || v[0] > (uint64_t)rows || v[1] < 1 || v[1] > (uint64_t)cols) { bad++; continue; }
        if (v[2]) count[v[1]]++;
        sum[v[1]] += v[2];
    }
    printf("#\t%ld\t%ld\t%ld\t%ld\t%ld\n", rows, cols, entries, n, bad);
    for (long j = 1; j <= cols; j++) printf("%" PRIu64 "\t%" PRIu64 "\n", count[j], sum[j]);
    return 0;
}
int main(int argc, char **argv) {
    if (argc == 3 && !strcmp(argv[1], "counts")) return counts(argv[2]);
    if (argc > 3 && !strcmp(argv[1], "per_run")) return per_run(argc - 3, argv + 3, argv[2]);
    if (argc == 2 && !strcmp(argv[1], "junctions")) return junctions();
    die("see the usage", 0);
}
