/* PNN recognition of network attacks, KDD Cup 1999 (10% data set) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#define NF 41          /* number of features */
#define MAXREC 500000  /* max number of records */
#define MAXSYM 100     /* max number of different strings in one field */
#define NTOP 10        /* number of classes taken for the test */

/* dictionary: string -> index of its first appearance */
typedef struct {
    char name[MAXSYM][32];
    int n;
} Dict;

double *x;        /* features, MAXREC x NF */
int *cls;         /* class of each record */
int nrec;
char *is_test;    /* 1 if the record is in the test set */
int top[NTOP];    /* the most numerous classes */
int test_idx[NTOP];

Dict proto, serv, flag, label;
double sigma = 0.05;   /* smoothing parameter */

int dict_code(Dict *d, const char *s)
{
    int i;
    for (i = 0; i < d->n; i++)
        if (strcmp(d->name[i], s) == 0)
            return i;
    if (d->n == MAXSYM) {
        printf("too many different values: %s\n", s);
        exit(1);
    }
    strcpy(d->name[d->n], s);
    return d->n++;
}

void read_data(const char *fname)
{
    FILE *f = fopen(fname, "r");
    char line[1024], *tok;
    int j;

    if (f == NULL) {
        printf("cannot open %s\n", fname);
        exit(1);
    }
    x = malloc(sizeof(double) * MAXREC * NF);
    cls = malloc(sizeof(int) * MAXREC);
    nrec = 0;
    while (fgets(line, sizeof(line), f) != NULL && nrec < MAXREC) {
        double *r = x + (size_t)nrec * NF;
        tok = strtok(line, ",");
        for (j = 0; j < NF && tok != NULL; j++) {
            if (j == 1)
                r[j] = dict_code(&proto, tok);
            else if (j == 2)
                r[j] = dict_code(&serv, tok);
            else if (j == 3)
                r[j] = dict_code(&flag, tok);
            else
                r[j] = atof(tok);
            tok = strtok(NULL, ",");
        }
        if (tok == NULL)
            continue;
        tok[strcspn(tok, ".\r\n")] = 0;   /* "normal.\n" -> "normal" */
        cls[nrec] = dict_code(&label, tok);
        nrec++;
    }
    fclose(f);
}

/* min-max normalization of each feature into [0,1] */
void normalize(void)
{
    double mn[NF], mx[NF];
    int i, j;

    for (j = 0; j < NF; j++)
        mn[j] = mx[j] = x[j];
    for (i = 1; i < nrec; i++)
        for (j = 0; j < NF; j++) {
            double v = x[(size_t)i * NF + j];
            if (v < mn[j]) mn[j] = v;
            if (v > mx[j]) mx[j] = v;
        }
    for (i = 0; i < nrec; i++)
        for (j = 0; j < NF; j++) {
            double *v = &x[(size_t)i * NF + j];
            *v = mx[j] > mn[j] ? (*v - mn[j]) / (mx[j] - mn[j]) : 0;
        }
}

/* random index 0..n-1, RAND_MAX may be only 32767 */
int rnd(int n)
{
    return (int)(((long long)rand() * (RAND_MAX + 1LL) + rand()) % n);
}

/* random record of class c that is not in the test set */
int rnd_record(int c)
{
    int i;
    do
        i = rnd(nrec);
    while (cls[i] != c || is_test[i]);
    return i;
}

/* test set: one random record from each of the NTOP most numerous classes */
void split(void)
{
    int cnt[MAXSYM] = {0}, used[MAXSYM] = {0};
    int i, k, c;

    for (i = 0; i < nrec; i++)
        cnt[cls[i]]++;
    for (k = 0; k < NTOP; k++) {
        top[k] = -1;
        for (c = 0; c < label.n; c++)
            if (!used[c] && (top[k] < 0 || cnt[c] > cnt[top[k]]))
                top[k] = c;
        used[top[k]] = 1;
    }
    is_test = calloc(nrec, 1);
    for (k = 0; k < NTOP; k++) {
        test_idx[k] = rnd_record(top[k]);
        is_test[test_idx[k]] = 1;
    }
    printf("\n%-3s %-18s %8s %8s\n", "N", "class", "records", "test rec");
    for (k = 0; k < NTOP; k++)
        printf("%-3d %-18s %8d %8d\n", k + 1, label.name[top[k]],
               cnt[top[k]], test_idx[k]);
    printf("training set: %d records, test set: %d records\n",
           nrec - NTOP, NTOP);
}

/*
 * PNN. Pattern layer: one neuron per training record, its weights w are
 * the normalized record, y_j = exp(-sum_i (x_i - w_ij)^2 / sigma^2).
 * Summation layer: y_c = sum of y_j of the records of class c.
 * Output: the class with the largest y_c.
 */
int pnn(const double *in, double *sum)
{
    int i, c, best = 0, nc = label.n;

    for (c = 0; c < nc; c++)
        sum[c] = 0;
    /* pattern layer neurons are independent, so they are split between threads */
    #pragma omp parallel for reduction(+:sum[:nc])
    for (i = 0; i < nrec; i++) {
        const double *w = x + (size_t)i * NF;
        double d = 0;
        int j;
        if (is_test[i])
            continue;
        for (j = 0; j < NF; j++)
            d += (in[j] - w[j]) * (in[j] - w[j]);
        sum[cls[i]] += exp(-d / (sigma * sigma));
    }
    for (c = 1; c < label.n; c++)
        if (sum[c] > sum[best])
            best = c;
    return best;
}

/*
 * Feed the given records to the PNN and print a table:
 * recognized class, error e = 1 - y_true / sum_c y_c and time per example.
 */
double research(const char *title, const int *idx)
{
    double sum[MAXSYM], t, e, total, avg_e = 0, avg_t = 0;
    int k, c, r, ok = 0;

    printf("\n%s\n", title);
    printf("%-3s %-8s %-18s %-18s %8s %10s\n",
           "N", "record", "class", "recognized", "error", "time, ms");
    for (k = 0; k < NTOP; k++) {
        t = omp_get_wtime();
        r = pnn(x + (size_t)idx[k] * NF, sum);
        t = (omp_get_wtime() - t) * 1000;
        total = 0;
        for (c = 0; c < label.n; c++)
            total += sum[c];
        e = total > 0 ? 1 - sum[cls[idx[k]]] / total : 1;
        if (r == cls[idx[k]])
            ok++;
        avg_e += e / NTOP;
        avg_t += t / NTOP;
        printf("%-3d %-8d %-18s %-18s %8.4f %10.2f\n", k + 1, idx[k],
               label.name[cls[idx[k]]], label.name[r], e, t);
    }
    printf("recognized %d of %d, average error %.4f, average time %.2f ms\n",
           ok, NTOP, avg_e, avg_t);
    return avg_t;
}

int main(int argc, char **argv)
{
    const char *fname = "data/kddcup.data_10_percent";
    int train_idx[NTOP];
    int k, nt = omp_get_num_procs();
    double t1, tn;
    char title[64];

    if (argc > 1)
        fname = argv[1];
    if (argc > 2)
        sigma = atof(argv[2]);
    read_data(fname);
    printf("records: %d\n", nrec);
    printf("protocols: %d, services: %d, flags: %d, classes: %d\n",
           proto.n, serv.n, flag.n, label.n);
    normalize();
    srand(1);
    split();
    for (k = 0; k < NTOP; k++)
        train_idx[k] = rnd_record(top[k]);
    printf("\nsigma = %g\n", sigma);
    omp_set_num_threads(1);
    research("training examples, 1 thread", train_idx);
    t1 = research("test examples, 1 thread", test_idx);

    omp_set_num_threads(nt);
    sprintf(title, "test examples, %d threads", nt);
    tn = research(title, test_idx);
    printf("\nspeedup with %d threads: %.2f\n", nt, t1 / tn);
    return 0;
}
