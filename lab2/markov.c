/*
 * Normal behavior template of a web server by a Markov chain.
 * Parameter K(t) - number of requests in a time step dt, measured on several days.
 * Levels: the range 0..Kmax is split into N-1 equal levels, level N is K > Kmax.
 * At every moment t_k the distribution of the days over the levels gives
 * the transition probabilities p_ij(dt_k), and the probabilities P_i(t_k)
 * are found from the Kolmogorov-Chapman equations.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _WIN32
#include <direct.h>
#define make_dir(d) _mkdir(d)
#else
#include <sys/stat.h>
#define make_dir(d) mkdir(d, 0755)
#endif

#define NBIN 144    /* 10-minute intervals in a day */
#define MAXDAY 32
#define MAXN 100    /* max number of levels */

/* days of July 1995 */
int train_days[] = {5, 6, 7, 10, 11, 12, 14, 17, 18, 19};   /* template */
int test_days[] = {20, 21, 24, 25, 26, 27, 13};             /* verification */
#define R (int)(sizeof(train_days) / sizeof(int))
#define NTEST (int)(sizeof(test_days) / sizeof(int))

int raw[MAXDAY][NBIN];    /* requests per 10 minutes, from data/requests.txt */
double K[MAXDAY][NBIN];   /* requests per time step */
int L[MAXDAY][NBIN];      /* level of K */
int T;                    /* number of time steps in a day */

int N = 20;       /* number of levels */
int step = 1;     /* time step dt, in 10-minute intervals */
double Kmax, w;   /* upper bound of the normal values, width of a level */

double P[NBIN][MAXN + 1];   /* P[t][i] - probability of level i at time t */
double M[NBIN];             /* expected level */
int lo[NBIN], hi[NBIN];     /* lowest and highest level with P > 0 */

void read_data(const char *fname)
{
    FILE *f = fopen(fname, "r");
    int d, b;

    if (f == NULL) {
        printf("cannot open %s\n", fname);
        exit(1);
    }
    while (fscanf(f, "%d", &d) == 1) {
        for (b = 0; b < NBIN; b++)
            if (fscanf(f, "%d", &raw[d][b]) != 1) {
                printf("bad line for day %d\n", d);
                exit(1);
            }
    }
    fclose(f);
}

int level(double k)
{
    int i;

    if (k > Kmax)
        return N;
    i = (int)(k / w) + 1;
    return i > N - 1 ? N - 1 : i;
}

/* sum the 10-minute values into steps dt, find Kmax and the levels */
void prepare(void)
{
    int d, b, t, r;

    T = NBIN / step;
    for (d = 1; d < MAXDAY; d++)
        for (t = 0; t < T; t++) {
            K[d][t] = 0;
            for (b = t * step; b < (t + 1) * step; b++)
                K[d][t] += raw[d][b];
        }
    Kmax = 0;
    for (r = 0; r < R; r++)
        for (t = 0; t < T; t++)
            if (K[train_days[r]][t] > Kmax)
                Kmax = K[train_days[r]][t];
    w = Kmax / (N - 1);
    for (d = 1; d < MAXDAY; d++)
        for (t = 0; t < T; t++)
            L[d][t] = level(K[d][t]);
}

/*
 * n_i(t)  - number of training days on level i at time t,
 * n_ij(t) - number of days that moved from level i at t-1 to level j at t,
 * p_ij(dt_t) = n_ij(t) / n_i(t-1),
 * P_j(t) = P_j(t-1) - P_j(t-1) sum_{i!=j} p_ji + sum_{i!=j} P_i(t-1) p_ij,
 * P_i(t0) = n_i(t0) / R.
 */
void build_template(void)
{
    static double p[MAXN + 1][MAXN + 1];
    int n[MAXN + 1];
    int t, i, j, r, d;
    double s;

    for (i = 1; i <= N; i++)
        P[0][i] = 0;
    for (r = 0; r < R; r++)
        P[0][L[train_days[r]][0]] += 1.0 / R;

    for (t = 1; t < T; t++) {
        memset(p, 0, sizeof(p));
        memset(n, 0, sizeof(n));
        for (r = 0; r < R; r++) {
            d = train_days[r];
            n[L[d][t - 1]]++;
            p[L[d][t - 1]][L[d][t]] += 1;
        }
        for (i = 1; i <= N; i++)
            if (n[i] > 0)
                for (j = 1; j <= N; j++)
                    p[i][j] /= n[i];
        for (j = 1; j <= N; j++) {
            s = P[t - 1][j];
            for (i = 1; i <= N; i++)
                if (i != j)
                    s += P[t - 1][i] * p[i][j] - P[t - 1][j] * p[j][i];
            P[t][j] = s;
        }
    }

    for (t = 0; t < T; t++) {
        M[t] = 0;
        lo[t] = 0;
        hi[t] = 0;
        for (i = 1; i <= N; i++) {
            M[t] += i * P[t][i];
            if (P[t][i] > 1e-9) {
                if (lo[t] == 0)
                    lo[t] = i;
                hi[t] = i;
            }
        }
    }
}

/* value of K in the middle of level q (q may be fractional) */
double value_of(double q)
{
    return (q - 0.5) * w;
}

/* number of points of day d above the template (abnormal), mean |K - M| */
int check_day(int d, double *dev)
{
    int t, out = 0;

    *dev = 0;
    for (t = 0; t < T; t++) {
        if (L[d][t] > hi[t])
            out++;
        *dev += fabs(K[d][t] - value_of(M[t])) / T;
    }
    return out;
}

int main(int argc, char **argv)
{
    double dev;
    int r, k, out;

    if (argc > 1)
        N = atoi(argv[1]);
    if (argc > 2)
        step = atoi(argv[2]);
    read_data("data/requests.txt");
    prepare();
    build_template();
    printf("training days: %d, time steps: %d, dt = %d min\n", R, T, step * 10);
    printf("N = %d, Kmax = %g, level width %g\n", N, Kmax, w);
    for (r = 0; r < R; r++) {
        out = check_day(train_days[r], &dev);
        printf("train day %2d: above template %3d of %d, mean |K - M| %.1f\n", train_days[r], out, T, dev);
    }
    for (k = 0; k < NTEST; k++) {
        out = check_day(test_days[k], &dev);
        printf("test  day %2d: above template %3d of %d, mean |K - M| %.1f\n", test_days[k], out, T, dev);
    }
    return 0;
}
