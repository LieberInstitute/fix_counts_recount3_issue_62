/* Checks a gene or exon count file of recount3 (without compression, from stdin),
 * for 30_count_all.R. The first column has to be the lines of the ids file, and all
 * the rows need the same number of columns, with only digits. Prints the name and the
 * sum of each column.
 *
 * Usage: zcat <file> | 30_check_counts <ids file>
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void die(const char *what, long row) {
    fprintf(stderr, "check_counts: %s in row %ld\n", what, row);
    exit(1);
}

int main(int argc, char **argv) {
    char *line = NULL, *id = NULL, **names;
    size_t size = 0, id_size = 0;
    ssize_t len, id_len;
    long row = 0, n = 0, i;
    unsigned long long *sums;
    FILE *ids = argc == 2 ? fopen(argv[1], "r") : NULL;
    if (!ids) die("no ids file", 0);
    setvbuf(stdin, NULL, _IOFBF, 1 << 20);
    for (i = 0; i < 2; i++)
        if (getline(&line, &size, stdin) < 2 || strncmp(line, "##", 2)) die("no ## line", i);

    /* Column names */
    if ((len = getline(&line, &size, stdin)) < 1 || line[len - 1] != '\n') die("no header", 0);
    line[len - 1] = '\0';
    for (char *p = line; *p; p++) n += *p == '\t';
    if (!n) die("no samples", 0);
    names = malloc(n * sizeof(char *));
    sums = calloc(n, sizeof(*sums));
    char *header = strdup(line), *p = strtok(header, "\t");
    if ((id_len = getline(&id, &id_size, ids)) < 1) die("no ids", 0);
    id[id_len - 1] = '\0';
    if (strcmp(p, id)) die("wrong name of the first column", 0);
    for (i = 0; i < n; i++)
        if (!(names[i] = strtok(NULL, "\t"))) die("empty sample name", 0);

    while ((len = getline(&line, &size, stdin)) > 0) {
        row++;
        if (line[len - 1] != '\n') die("incomplete line", row);
        if ((id_len = getline(&id, &id_size, ids)) < 1) die("too many rows", row);
        id_len--; /* without the end of the line */
        if (len <= id_len || memcmp(line, id, id_len) || line[id_len] != '\t') die("wrong id", row);
        char *c = line + id_len + 1;
        for (i = 0; i < n; i++) {
            unsigned long long x = 0;
            char *start = c;
            while (*c >= '0' && *c <= '9') x = 10 * x + (*c++ - '0');
            if (c == start) die("not a count", row);
            if (*c++ != (i == n - 1 ? '\n' : '\t')) die("wrong number of columns or not a count", row);
            sums[i] += x;
        }
        if (c != line + len) die("too many columns", row);
    }
    if (getline(&id, &id_size, ids) > 0) die("missing rows after the last one", row);
    for (i = 0; i < n; i++) printf("%s\t%llu\n", names[i], sums[i]);
    return 0;
}
