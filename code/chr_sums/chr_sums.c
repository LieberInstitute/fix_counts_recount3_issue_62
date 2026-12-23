/* Sums of each sample by chromosome, for the published counts and for the
 * per-run files of the same samples (see README.md).
 *
 * chr_sums published <rows.tsv> <n_groups> <kept rows file> < file
 *   file: a recount3 gene_sums or exon_sums file, decompressed. Its rows must be
 *   those of rows.tsv (id, group, keep), in that order. Writes one line per
 *   sample: sample, and its sum in each group. The rows with keep = 1 are written
 *   to the kept rows file, with the header.
 *
 * chr_sums per_run <pieces.tsv> <n_groups> < list
 *   list: 3 columns, project, sample and folder with a
 *   *.all.exon_bw_count.zst file. Its rows must be those of pieces.tsv
 *   (chr <tab> start <tab> end, group, exons and genes that contain it, with
 *   "|" between chr, start and end). Writes one line per sample: project,
 *   sample, status (ok, or what is wrong), the exon sums of each group, and the
 *   gene sums of each group.
 *
 * chr_sums table <rows.tsv> <n_groups> < file
 *   file: a 2020 unifier table of exon sums, decompressed: 6 columns (the 2nd
 *   to 4th are chr, start and end, and the 6th is the strand) and 1 per sample,
 *   without header. Its rows must be those of rows.tsv, as for published. Writes
 *   one line per column of the samples: its number, and its sum in each group.
 *
 * Usage: see 02_published.sh, 03_per_run.sh and 05_human_tables.sh. Compile with
 * gcc -O2.
 */
#define _GNU_SOURCE
#include <glob.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { char *id; int len, group, a, b; } row_t;
static row_t *rows;
static long n_rows;

static void die(const char *msg, long i) {
    fprintf(stderr, "chr_sums: %s (row %ld)\n", msg, i);
    exit(1);
}
static void read_rows(const char *file, int fields) {
    FILE *f = fopen(file, "r");
    char *line = NULL;
    size_t cap = 0;
    long size = 1 << 20;
    if (!f) die("cannot open the rows", 0);
    rows = malloc(size * sizeof(row_t));
    while (getline(&line, &cap, f) > 0) {
        if (n_rows == size) rows = realloc(rows, (size *= 2) * sizeof(row_t));
        row_t *r = &rows[n_rows];
        char *t = strchr(line, '\t');
        if (!t) die("bad rows file", n_rows + 1);
        *t++ = 0;
        r->id = strdup(line);
        r->len = strlen(line);
        r->b = 0;
        if (sscanf(t, "%d\t%d\t%d", &r->group, &r->a, &r->b) != fields) die("bad rows file", n_rows + 1);
        n_rows++;
    }
    fclose(f);
}
/* Counts are integers, but other numbers are also read */
static double number(char **p) {
    char *s = *p;
    double x = 0;
    while (*s >= '0' && *s <= '9') x = x * 10 + (*s++ - '0');
    if (s == *p || (*s != '\t' && *s != '\n' && *s != 0)) x = strtod(*p, &s);
    if (s == *p) die("not a number", 0);
    *p = s;
    return x;
}

static int published(int n_groups, const char *kept) {
    char *line = NULL, **names = NULL, *p;
    size_t cap = 0;
    ssize_t len;
    long i = 0, n = 0, j;
    double *sums = NULL;
    FILE *out = fopen(kept, "w");
    if (!out) die("cannot write the kept rows", 0);
    while ((len = getline(&line, &cap, stdin)) > 0) {
        if (line[0] == '#' && line[1] == '#') continue;
        if (!names) {
            fwrite(line, 1, len, out);
            if (line[len - 1] == '\n') line[len - 1] = 0;
            for (p = line; (p = strchr(p, '\t')); p++) n++;
            names = malloc((n + 1) * sizeof(char *));
            strtok(line, "\t");
            for (j = 0; j < n; j++) names[j] = strdup(strtok(NULL, "\t"));
            sums = calloc(n * n_groups, sizeof(double));
            continue;
        }
        if (i >= n_rows) die("more rows than expected", i + 1);
        row_t *r = &rows[i];
        if (strncmp(line, r->id, r->len) || line[r->len] != '\t') die("another row was expected", i + 1);
        if (r->a) fwrite(line, 1, len, out);
        p = line + r->len;
        for (j = 0; j < n; j++) {
            if (*p != '\t') die("too few columns", i + 1);
            p++;
            sums[j * n_groups + r->group] += number(&p);
        }
        if (*p != '\n' && *p != 0) die("too many columns", i + 1);
        i++;
    }
    if (i != n_rows) die("fewer rows than expected", i);
    for (j = 0; j < n; j++) {
        fputs(names[j], stdout);
        for (int g = 0; g < n_groups; g++) printf("\t%.0f", sums[j * n_groups + g]);
        putchar('\n');
    }
    return fclose(out) || fflush(stdout);
}

static const char *one_run(const char *dir, int n_groups, double *ex, double *ge) {
    static char *line = NULL;
    static size_t cap = 0;
    char cmd[8192];
    glob_t g;
    long i = 0;
    const char *status = "ok";
    memset(ex, 0, n_groups * sizeof(double));
    memset(ge, 0, n_groups * sizeof(double));
    snprintf(cmd, sizeof cmd, "%s/*.all.exon_bw_count.zst", dir);
    if (glob(cmd, 0, NULL, &g) || g.gl_pathc != 1) return "no single file";
    snprintf(cmd, sizeof cmd, "zstd -dcq '%s' 2> /dev/null", g.gl_pathv[0]);
    globfree(&g);
    FILE *f = popen(cmd, "r");
    if (!f) return "cannot read";
    while (getline(&line, &cap, f) > 0) {
        if (i >= n_rows) { status = "more rows"; break; }
        row_t *r = &rows[i++];
        char *p = line;
        for (int t = 0; t < 2; t++) if ((p = strchr(p, '\t'))) *p = '|'; else break;
        if (!p || strncmp(line, r->id, r->len) || line[r->len] != '\t') { status = "other rows"; break; }
        p = line + r->len + 1;
        char *end;
        double x = strtod(p, &end);
        if (end == p) { status = "not a number"; break; }
        ex[r->group] += x * r->a;
        ge[r->group] += x * r->b;
    }
    int code = pclose(f);
    if (strcmp(status, "ok")) return status;
    if (code) return "zstd failed";
    if (i != n_rows) return i ? "fewer rows" : "empty";
    return "ok";
}
static int per_run(int n_groups) {
    char *line = NULL;
    size_t cap = 0;
    double *ex = malloc(n_groups * sizeof(double)), *ge = malloc(n_groups * sizeof(double));
    while (getline(&line, &cap, stdin) > 0) {
        char *project = strtok(line, "\t\n"), *run = strtok(NULL, "\t\n"), *dir = strtok(NULL, "\t\n");
        if (!dir) die("bad list", 0);
        printf("%s\t%s\t%s", project, run, one_run(dir, n_groups, ex, ge));
        for (int g = 0; g < n_groups; g++) printf("\t%.0f", ex[g]);
        for (int g = 0; g < n_groups; g++) printf("\t%.0f", ge[g]);
        putchar('\n');
    }
    return fflush(stdout);
}

static int table(int n_groups) {
    char *line = NULL, *p;
    char id[512];
    size_t cap = 0;
    long i = 0, n = -1, j;
    double *sums = NULL;
    while (getline(&line, &cap, stdin) > 0) {
        if (i >= n_rows) die("more rows than expected", i + 1);
        char *f[6];
        p = line;
        for (j = 0; j < 6; j++) {
            f[j] = p;
            if (!(p = strchr(p, '\t'))) die("too few columns", i + 1);
            *p++ = 0;
        }
        snprintf(id, sizeof id, "%s|%ld|%s|%s", f[1], atol(f[2]) + 1, f[3], f[5]);
        if (strcmp(id, rows[i].id)) die("another row was expected", i + 1);
        if (n < 0) {
            char *q = p;
            for (n = 1; (q = strchr(q, '\t')); q++) n++;
            sums = calloc(n * n_groups, sizeof(double));
        }
        double *x = sums + n * rows[i].group;
        for (j = 0; j < n; j++) {
            x[j] += number(&p);
            if (j < n - 1 && *p++ != '\t') die("too few columns", i + 1);
        }
        if (*p != '\n' && *p != 0) die("too many columns", i + 1);
        i++;
    }
    if (i != n_rows) die("fewer rows than expected", i);
    for (j = 0; j < n; j++) {
        printf("%ld", j + 1);
        for (int g = 0; g < n_groups; g++) printf("\t%.0f", sums[n * g + j]);
        putchar('\n');
    }
    return fflush(stdout);
}

int main(int argc, char **argv) {
    if (argc == 5 && !strcmp(argv[1], "published")) {
        read_rows(argv[2], 2);
        return published(atoi(argv[3]), argv[4]) != 0;
    }
    if (argc == 4 && !strcmp(argv[1], "per_run")) {
        read_rows(argv[2], 3);
        return per_run(atoi(argv[3])) != 0;
    }
    if (argc == 4 && !strcmp(argv[1], "table")) {
        read_rows(argv[2], 2);
        return table(atoi(argv[3])) != 0;
    }
    fprintf(stderr, "See the usage at the top of chr_sums.c\n");
    return 2;
}
