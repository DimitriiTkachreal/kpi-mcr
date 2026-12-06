/* Normal behavior template of a web server by a homogeneous Markov chain */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXT 2000   /* max length of a series */
#define MAXN 100    /* max number of quanta */
#define MAXSEG 1000 /* max number of growth and decline segments */

double train[MAXT], test[MAXT];   /* parameter values */
int ntrain, ntest;
int lev_train[MAXT], lev_test[MAXT];   /* quanta of the values, 1..N */

int N = 20;      /* number of quanta, quantum N is the forbidden one */
int step = 1;    /* time step, in points of the series */
double xmax;     /* upper bound of the working area */

int bound[MAXSEG + 1], nseg;   /* segment s is the time interval bound[s]..bound[s+1] */
double P[MAXT][MAXN + 1];      /* P[t][i] - probability to be in quantum i at time t */
double M[MAXT];                /* template: expected quantum at time t */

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

/*
 * Split the training series into intervals of growth and decline:
 * a new segment starts when the quantum changes in the opposite direction.
 */
void segments(void)
{
    int t, d, dir = 0;

    nseg = 0;
    bound[nseg++] = 0;
    for (t = 0; t + 1 < ntrain; t++) {
        d = lev_train[t + 1] - lev_train[t];
        if (d == 0)
            continue;
        if (dir == 0)
            dir = d;
        else if ((dir > 0 && d < 0) || (dir < 0 && d > 0)) {
            dir = -dir;
            if (nseg < MAXSEG)
                bound[nseg++] = t;
        }
    }
    bound[nseg] = ntrain - 1;
}

/*
 * For every segment: transition intensities eta[i][j] are the frequencies
 * of the transitions i -> j per time step, the chain starts in the quantum
 * of the segment start and P(t) is found from the Kolmogorov-Chapman equations
 *   P_j(t) = P_j(t-1) - P_j(t-1) sum_{k!=j} eta[j][k] + sum_{k!=j} P_k(t-1) eta[k][j].
 * Template M(t) = sum_i i P_i(t).
 */
void build_template(void)
{
    static double eta[MAXN + 1][MAXN + 1];
    double n, p;
    int s, t, i, j, k, b, e;

    for (s = 0; s < nseg; s++) {
        b = bound[s];
        e = bound[s + 1];
        memset(eta, 0, sizeof(eta));
        for (t = b; t < e; t++)
            eta[lev_train[t]][lev_train[t + 1]] += 1;
        for (i = 1; i <= N; i++) {
            n = 0;
            for (j = 1; j <= N; j++)
                n += eta[i][j];
            if (n > 0)
                for (j = 1; j <= N; j++)
                    eta[i][j] /= n;
        }
        for (i = 1; i <= N; i++)
            P[b][i] = 0;
        P[b][lev_train[b]] = 1;
        for (t = b + 1; t <= e; t++)
            for (j = 1; j <= N; j++) {
                p = P[t - 1][j];
                for (k = 1; k <= N; k++)
                    if (k != j)
                        p += P[t - 1][k] * eta[k][j] - P[t - 1][j] * eta[j][k];
                P[t][j] = p;
            }
    }
    for (t = 0; t < ntrain; t++) {
        M[t] = 0;
        for (i = 1; i <= N; i++)
            M[t] += i * P[t][i];
    }
}

/* mean and max deviation of the series quanta from the template */
void deviation(const int *lev, int n, double *mean, double *max)
{
    double d;
    int t;

    if (n > ntrain)
        n = ntrain;
    *mean = *max = 0;
    for (t = 0; t < n; t++) {
        d = fabs(M[t] - lev[t]);
        *mean += d / n;
        if (d > *max)
            *max = d;
    }
}

int main(int argc, char **argv)
{
    const char *ftrain = "data/train.txt", *ftest = "data/test.txt";
    double mean, max;

    if (argc > 1)
        N = atoi(argv[1]);
    if (argc > 2)
        step = atoi(argv[2]);
    ntrain = read_series(ftrain, train);
    ntest = read_series(ftest, test);
    quantize();
    printf("training points: %d, test points: %d, step %d\n", ntrain, ntest, step);
    printf("N = %d, xmax = %g, quantum width %g\n", N, xmax, xmax / (N - 1));
    segments();
    build_template();
    printf("segments of growth and decline: %d\n", nseg);
    deviation(lev_train, ntrain, &mean, &max);
    printf("training series: mean deviation %.3f, max %.3f quanta\n", mean, max);
    return 0;
}
