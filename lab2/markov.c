/* Normal behavior template of a web server by a homogeneous Markov chain */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXT 2000   /* max length of a series */
#define MAXN 100    /* max number of quanta */

double train[MAXT], test[MAXT];   /* parameter values */
int ntrain, ntest;
int lev_train[MAXT], lev_test[MAXT];   /* quanta of the values, 1..N */

int N = 20;      /* number of quanta, quantum N is the forbidden one */
int step = 1;    /* time step, in points of the series */
double xmax;     /* upper bound of the working area */

/* read one number per line, take every step-th value */
int read_series(const char *fname, double *x)
{
    FILE *f = fopen(fname, "r");
    double v;
    int n = 0, k = 0;

    if (f == NULL) {
        printf("cannot open %s\n", fname);
        exit(1);
    }
    while (fscanf(f, "%lf", &v) == 1) {
        if (k++ % step == 0 && n < MAXT)
            x[n++] = v;
    }
    fclose(f);
    return n;
}

/*
 * Working area [0, xmax] is split into N-1 equal quanta 1..N-1,
 * a value above xmax falls into the forbidden quantum N.
 */
int quantum(double v)
{
    int i;

    if (v > xmax)
        return N;
    i = (int)(v / xmax * (N - 1)) + 1;
    if (i > N - 1)
        i = N - 1;
    return i;
}

void quantize(void)
{
    int t;

    xmax = 0;
    for (t = 0; t < ntrain; t++)
        if (train[t] > xmax)
            xmax = train[t];
    for (t = 0; t < ntrain; t++)
        lev_train[t] = quantum(train[t]);
    for (t = 0; t < ntest; t++)
        lev_test[t] = quantum(test[t]);
}

int main(int argc, char **argv)
{
    const char *ftrain = "data/train.txt", *ftest = "data/test.txt";
    int t;

    if (argc > 1)
        N = atoi(argv[1]);
    if (argc > 2)
        step = atoi(argv[2]);
    ntrain = read_series(ftrain, train);
    ntest = read_series(ftest, test);
    quantize();
    printf("training points: %d, test points: %d, step %d\n", ntrain, ntest, step);
    printf("N = %d, xmax = %g, quantum width %g\n", N, xmax, xmax / (N - 1));
    for (t = 0; t < ntrain; t++)
        printf("%d ", lev_train[t]);
    printf("\n");
    return 0;
}
