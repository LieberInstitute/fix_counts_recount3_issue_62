/* Makes the published gene and exon sums files of a project again from the
 * all.exon_bw_count.zst files of its samples (11_remake.sh).
 *
 * remake <pieces.tsv> <samples.tsv> <files.tsv> <changes.tsv> <threads>
 *   pieces.tsv: the rows of the per-run files, in their order: chr|start|end, and
 *     the position of the disjoint exon when sorted by chr, strand and start
 *   samples.tsv: sample and folder of its per-run file
 *   files.tsv: annotation, map, published file and new file. The map has the rows
 *     of the published file, in their order: id, chromosome, number of ranges, and
 *     the first and last disjoint exon (sorted positions, from 0) of each range
 * The new files have the same comments, header, rows and columns as the published
 * ones. The value of a row is the sum of its disjoint exons.
 *   changes.tsv: for each annotation, sample and chromosome with changes: the
 *     number of rows that changed, their first and last base (1-based), and the
 *     sum of the published and new values of the changed rows
 * It stops if a per-run file or a published file is not as expected.
 *
 * Compile with gcc -O2 -fopenmp.
 */
#define _GNU_SOURCE
#include <glob.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { char *id; int len; long k; } piece_t;
typedef struct { char *id, *chr; int len, n, group; long *r; } map_t;
typedef struct { long rows, start, end; double before, after; } change_t;
static piece_t *pieces;
static long n_pieces, n_samples, *p_start, *p_end;
static char **names, **dirs;
static uint64_t *cs; /* cumulative sums: (n_pieces + 1) rows of n_samples */

static void die(const char *msg, const char *what, long i) {
    fprintf(stderr, "remake: %s: %s (row %ld)\n", msg, what, i);
    exit(1);
}
static FILE *open_file(const char *f) {
    FILE *x = fopen(f, "r");
    if (!x) die("cannot open", f, 0);
    return x;
}
static void *grow(void *p, long n, size_t size) {
    if (n && (n & (n - 1))) return p;
    p = realloc(p, (n ? 2 * n : 1) * size);
    if (!p) die("no memory", "", n);
    return p;
}
static void read_pieces(const char *file) {
    FILE *f = open_file(file);
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        char *t = strchr(line, '\t');
        if (!t) die("bad file", file, n_pieces + 1);
        *t++ = 0;
        pieces = grow(pieces, n_pieces, sizeof(piece_t));
        pieces[n_pieces++] = (piece_t){strdup(line), strlen(line), atol(t)};
    }
    fclose(f);
    p_start = malloc(n_pieces * sizeof(long));
    p_end = malloc(n_pieces * sizeof(long));
    char *seen = calloc(n_pieces, 1);
    for (long i = 0; i < n_pieces; i++) {
        long k = pieces[i].k;
        char *e = strrchr(pieces[i].id, '|');
        if (k < 0 || k >= n_pieces || seen[k]++ || !e) die("bad position", file, i + 1);
        *e = 0;
        p_start[k] = atol(strrchr(pieces[i].id, '|') + 1) + 1;
        *e = '|';
        p_end[k] = atol(e + 1);
    }
    free(seen);
}
static void read_run(long s) {
    char cmd[8192], *line = NULL;
    size_t cap = 0;
    long i = 0;
    glob_t g;
    snprintf(cmd, sizeof cmd, "%s/*.all.exon_bw_count.zst", dirs[s]);
    if (glob(cmd, 0, NULL, &g) || g.gl_pathc != 1) die("no single per-run file", names[s], 0);
    snprintf(cmd, sizeof cmd, "zstd -dcq '%s'", g.gl_pathv[0]);
    globfree(&g);
    FILE *f = popen(cmd, "r");
    if (!f) die("cannot read", names[s], 0);
    while (getline(&line, &cap, f) > 0) {
        if (i >= n_pieces) die("more rows than expected", names[s], i + 1);
        char *p = line, *end;
        for (int t = 0; t < 2; t++) if ((p = strchr(p, '\t'))) *p = '|'; else die("bad row", names[s], i + 1);
        if (strncmp(line, pieces[i].id, pieces[i].len) || line[pieces[i].len] != '\t') die("another row was expected", names[s], i + 1);
        p = line + pieces[i].len + 1;
        uint64_t x = strtoull(p, &end, 10);
        if (end == p || (*end != '\n' && *end != 0)) die("not an integer", names[s], i + 1);
        cs[(pieces[i].k + 1) * n_samples + s] = x;
        i++;
    }
    /* the file is empty when no read aligned */
    if (pclose(f) || (i && i != n_pieces)) die("incomplete per-run file", names[s], i);
    if (!i) fprintf(stderr, "No reads: %s\n", names[s]);
    free(line);
}

static void remake(char *annotation, const char *map_file, const char *in, const char *out, FILE *changes) {
    char cmd[8192], *line = NULL, buf[32];
    size_t cap = 0;
    ssize_t len;
    map_t *map = NULL;
    long n_map = 0, i = 0, *col = malloc(n_samples * sizeof(long)), j;
    char **chr = NULL;
    int n_chr = 0;
    FILE *f = open_file(map_file);
    while (getline(&line, &cap, f) > 0) {
        map = grow(map, n_map, sizeof(map_t));
        map_t *m = &map[n_map++];
        char *t = strtok(line, "\t\n");
        m->id = strdup(t);
        m->len = strlen(t);
        t = strtok(NULL, "\t\n");
        for (m->group = 0; m->group < n_chr && strcmp(chr[m->group], t); m->group++);
        if (m->group == n_chr) {
            chr = realloc(chr, ++n_chr * sizeof(char *));
            chr[n_chr - 1] = strdup(t);
        }
        m->n = atoi(strtok(NULL, "\t\n"));
        m->r = malloc(2 * m->n * sizeof(long));
        for (j = 0; j < 2 * m->n; j++) {
            if (!(t = strtok(NULL, "\t\n"))) die("bad map", map_file, n_map);
            m->r[j] = atol(t);
            if (m->r[j] < 0 || m->r[j] >= n_pieces) die("bad map", map_file, n_map);
        }
    }
    fclose(f);
    change_t *ch = calloc(n_samples * n_chr, sizeof(change_t));
    uint64_t *x = malloc(n_samples * sizeof(uint64_t));

    snprintf(cmd, sizeof cmd, "gzip -dc '%s'", in);
    FILE *fi = popen(cmd, "r");
    snprintf(cmd, sizeof cmd, "pigz -p 4 > '%s'", out);
    FILE *fo = popen(cmd, "w");
    if (!fi || !fo) die("cannot open", in, 0);
    int header = 0;
    while ((len = getline(&line, &cap, fi)) > 0) {
        if (!header) {
            fwrite(line, 1, len, fo);
            if (line[0] == '#') continue;
            char *used = calloc(n_samples, 1);
            strtok(line, "\t\n");
            for (j = 0; j < n_samples; j++) {
                char *t = strtok(NULL, "\t\n");
                if (!t) die("fewer samples than expected", in, 0);
                long s = 0;
                while (s < n_samples && strcmp(names[s], t)) s++;
                if (s == n_samples || used[s]++) die("sample not expected", t, 0);
                col[j] = s;
            }
            if (strtok(NULL, "\t\n")) die("more samples than expected", in, 0);
            free(used);
            header = 1;
            continue;
        }
        if (i >= n_map) die("more rows than expected", in, i + 1);
        map_t *m = &map[i++];
        if (strncmp(line, m->id, m->len) || line[m->len] != '\t') die("another row was expected", in, i);
        memset(x, 0, n_samples * sizeof(uint64_t));
        for (int r = 0; r < m->n; r++) {
            uint64_t *a = cs + m->r[2 * r] * n_samples, *b = cs + (m->r[2 * r + 1] + 1) * n_samples;
            for (j = 0; j < n_samples; j++) x[j] += b[j] - a[j];
        }
        fwrite(line, 1, m->len, fo);
        char *p = line + m->len;
        for (j = 0; j < n_samples; j++) {
            if (*p++ != '\t') die("fewer columns than expected", in, i);
            int l = strcspn(p, "\t\n");
            char *q = buf + sizeof buf;
            uint64_t v = x[col[j]];
            do *--q = '0' + v % 10; while (v /= 10);
            int nl = buf + sizeof buf - q;
            putc_unlocked('\t', fo);
            fwrite_unlocked(q, 1, nl, fo);
            if (nl != l || memcmp(p, q, l)) {
                change_t *c = &ch[col[j] * n_chr + m->group];
                long s = p_start[m->r[0]], e = p_end[m->r[2 * m->n - 1]];
                if (!c->rows || s < c->start) c->start = s;
                if (e > c->end) c->end = e;
                c->rows++;
                c->before += strtod(p, NULL);
                c->after += x[col[j]];
            }
            p += l;
        }
        if (*p != '\n' && *p != 0) die("more columns than expected", in, i);
        putc_unlocked('\n', fo);
    }
    if (!header || i != n_map) die("fewer rows than expected", in, i);
    if (pclose(fi)) die("cannot read all", in, i);
    if (pclose(fo)) die("cannot write", out, i);
    for (long s = 0; s < n_samples; s++) for (int g = 0; g < n_chr; g++) {
        change_t *c = &ch[s * n_chr + g];
        if (c->rows) fprintf(changes, "%s\t%s\t%s\t%ld\t%ld\t%ld\t%.0f\t%.0f\n", annotation, names[s], chr[g], c->rows, c->start, c->end, c->before, c->after);
    }
    for (i = 0; i < n_map; i++) { free(map[i].id); free(map[i].r); }
    free(map); free(ch); free(x); free(col); free(line);
}

int main(int argc, char **argv) {
    char *line = NULL;
    size_t cap = 0;
    if (argc != 6) die("see the usage in remake.c", "", 0);
    read_pieces(argv[1]);
    FILE *f = open_file(argv[2]);
    while (getline(&line, &cap, f) > 0) {
        names = grow(names, n_samples, sizeof(char *));
        dirs = grow(dirs, n_samples, sizeof(char *));
        names[n_samples] = strdup(strtok(line, "\t\n"));
        dirs[n_samples++] = strdup(strtok(NULL, "\t\n"));
    }
    fclose(f);
    if (!n_samples) die("no samples", argv[2], 0);
    cs = calloc((size_t)(n_pieces + 1) * n_samples, sizeof(uint64_t));
    if (!cs) die("no memory", "", 0);
#pragma omp parallel for schedule(dynamic) num_threads(atoi(argv[5]))
    for (long s = 0; s < n_samples; s++) read_run(s);
    for (long k = 1; k <= n_pieces; k++) {
        uint64_t *a = cs + k * n_samples, *b = a - n_samples;
        for (long s = 0; s < n_samples; s++) a[s] += b[s];
    }
    FILE *changes = fopen(argv[4], "w");
    if (!changes) die("cannot write", argv[4], 0);
    fputs("annotation\tsample\tchr\trows_changed\tstart\tend\tpublished\tnew\n", changes);
    f = open_file(argv[3]);
    while (getline(&line, &cap, f) > 0) {
        char *a[4];
        for (int t = 0; t < 4; t++) if (!(a[t] = strtok(t ? NULL : line, "\t\n"))) die("bad list of files", argv[3], 0);
        remake(a[0], a[1], a[2], a[3], changes);
    }
    fclose(f);
    if (fclose(changes)) die("cannot write", argv[4], 0);
    return 0;
}
