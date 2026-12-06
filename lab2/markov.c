/* Normal behavior template of a web server by a homogeneous Markov chain */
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

/* ---------- SVG charts ---------- */

#define W 900   /* chart size, pixels */
#define H 360
#define ML 60   /* left and bottom margins */
#define MB 30

double ch_tmax, ch_ymax;   /* chart ranges: time 0..ch_tmax, value 0..ch_ymax */

double px(double t) { return ML + t / ch_tmax * (W - ML - 10); }
double py(double v) { return H - MB - v / ch_ymax * (H - MB - 10); }

/* open a chart: axes, dashed grid every ystep, time labels every tstep */
FILE *chart_open(const char *fname, double tmax, double ymax, double ystep, int tstep)
{
    FILE *f = fopen(fname, "w");
    double v;
    int t;

    if (f == NULL) {
        printf("cannot create %s\n", fname);
        exit(1);
    }
    ch_tmax = tmax;
    ch_ymax = ymax;
    fprintf(f, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%d\" height=\"%d\" "
               "font-family=\"Arial\" font-size=\"12\">\n", W, H);
    fprintf(f, "<rect width=\"%d\" height=\"%d\" fill=\"white\"/>\n", W, H);
    for (v = ystep; v <= ymax + 1e-9; v += ystep) {
        fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\" "
                   "stroke-width=\"0.5\" stroke-dasharray=\"4,4\"/>\n", px(0), py(v), px(tmax), py(v));
        fprintf(f, "<text x=\"%d\" y=\"%.1f\" text-anchor=\"end\">%g</text>\n", ML - 5, py(v) + 4, v);
    }
    for (t = 0; t <= tmax; t += tstep)
        fprintf(f, "<text x=\"%.1f\" y=\"%d\" text-anchor=\"middle\">%d</text>\n", px(t), H - 10, t);
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\"/>\n",
            px(0), py(0), px(tmax), py(0));
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\"/>\n",
            px(0), py(0), px(0), py(ymax));
    return f;
}

void chart_line(FILE *f, const double *y, int n, const char *color)
{
    int t;

    fprintf(f, "<polyline fill=\"none\" stroke=\"%s\" stroke-width=\"1.2\" points=\"", color);
    for (t = 0; t < n; t++)
        fprintf(f, "%.1f,%.1f ", px(t), py(y[t]));
    fprintf(f, "\"/>\n");
}

void chart_close(FILE *f)
{
    fprintf(f, "</svg>\n");
    fclose(f);
}

/* value of the parameter in the middle of quantum q (q may be fractional) */
/* round step of grid lines for the range 0..range */
double nice_step(double range)
{
    double s = pow(10, floor(log10(range / 5)));

    if (range / s > 20)
        s *= 5;
    else if (range / s > 10)
        s *= 2;
    return s;
}

double value_of(double q)
{
    return (q - 0.5) * xmax / (N - 1);
}

/* quantum of every point of the training series */
void plot_levels(const char *fname, int tstep)
{
    FILE *f = chart_open(fname, ntrain, N, 1, tstep);
    int t;

    for (t = 0; t < ntrain; t++)
        fprintf(f, "<rect x=\"%.1f\" y=\"%.1f\" width=\"2\" height=\"4\"/>\n",
                px(t) - 1, py(lev_train[t]) - 2);
    chart_close(f);
}

/* real series (green) and the template (red) in units of the parameter */
void plot_template(const char *fname, const double *x, int n, double ystep, int tstep)
{
    static double v[MAXT];
    double ymax = xmax;
    FILE *f;
    int t;

    for (t = 0; t < n; t++)
        if (x[t] > ymax)
            ymax = x[t];
    ymax = ceil(ymax / ystep) * ystep;
    f = chart_open(fname, ntrain, ymax, ystep, tstep);
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"blue\"/>\n",
            px(0), py(xmax), px(ntrain), py(xmax));
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" fill=\"blue\">xmax</text>\n", px(0) + 5, py(xmax) - 4);
    chart_line(f, x, n < ntrain ? n : ntrain, "green");
    for (t = 0; t < ntrain; t++)
        v[t] = value_of(M[t]);
    chart_line(f, v, ntrain, "red");
    chart_close(f);
}

/*
 * Model of a gradual cyberattack: distribution P_i(t1) over the quanta
 * at time t1, drawn as horizontal bars from the line t = t1.
 */
void plot_distribution(const char *fname, int t1, int tstep)
{
    double scale = ntrain / 4.0;   /* bar length for probability 1, in time units */
    FILE *f = chart_open(fname, ntrain, N, 1, tstep);
    int i;

    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"blue\" stroke-width=\"1.5\"/>\n",
            px(0), py(N - 0.5), px(ntrain), py(N - 0.5));
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" fill=\"blue\">Xmax</text>\n", px(0) + 5, py(N - 0.5) - 4);
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\"/>\n",
            px(t1), py(0), px(t1), py(N));
    fprintf(f, "<text x=\"%.1f\" y=\"%d\" text-anchor=\"middle\">t1=%d</text>\n", px(t1), H - 22, t1);
    for (i = 1; i <= N; i++)
        if (P[t1][i] > 0)
            fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\" stroke-width=\"3\"/>\n",
                    px(t1), py(i), px(t1 + P[t1][i] * scale), py(i));
    fprintf(f, "<polyline fill=\"none\" stroke=\"green\" points=\"");
    for (i = 1; i <= N; i++)
        fprintf(f, "%.1f,%.1f ", px(t1 + P[t1][i] * scale), py(i));
    fprintf(f, "\"/>\n");
    chart_close(f);
}

/*
 * Verification: build the template with n quanta, compare it with the training
 * and the test series. Deviations are in units of the parameter.
 */
void research(int n)
{
    double w, mtr, xtr, mts, xts;
    char fname[64];
    int t, above = 0;

    N = n;
    quantize();
    segments();
    build_template();
    w = xmax / (N - 1);
    deviation(lev_train, ntrain, &mtr, &xtr);
    deviation(lev_test, ntest, &mts, &xts);
    for (t = 0; t < ntest; t++)
        if (lev_test[t] == N)
            above++;
    printf("%-4d %8d %8.2f %8.2f %10.2f %8.2f %10d\n", N, nseg, mtr * w, xtr * w, mts * w, xts * w, above);
    sprintf(fname, "out/template_N%d.svg", N);
    plot_template(fname, train, ntrain, nice_step(xmax), (int)nice_step(ntrain));
    sprintf(fname, "out/test_N%d.svg", N);
    plot_template(fname, test, ntest, nice_step(xmax), (int)nice_step(ntrain));
}

int main(int argc, char **argv)
{
    const char *ftrain = "data/train.txt", *ftest = "data/test.txt";
    int nlist[] = {10, 20, 40, 80};
    int n0, t1, i, k;

    n0 = argc > 1 ? atoi(argv[1]) : 20;
    if (argc > 2)
        step = atoi(argv[2]);
    t1 = argc > 3 ? atoi(argv[3]) : -1;
    ntrain = read_series(ftrain, train);
    ntest = read_series(ftest, test);
    printf("training points: %d, test points: %d, step %d\n", ntrain, ntest, step);
    make_dir("out");

    printf("\nN    segments  train: mean      max  test: mean      max  above xmax\n");
    for (k = 0; k < 4; k++)
        if (nlist[k] != n0)
            research(nlist[k]);
    research(n0);   /* the main template is built last */
    printf("\nN = %d, xmax = %g, quantum width %g\n", N, xmax, xmax / (N - 1));
    plot_levels("out/levels.svg", (int)nice_step(ntrain));

    if (t1 < 0 || t1 >= ntrain)
        t1 = ntrain / 2;
    printf("distribution at t1 = %d, real quantum %d, template M = %.3f\n", t1, lev_train[t1], M[t1]);
    for (i = 1; i <= N; i++)
        if (P[t1][i] > 0)
            printf("P%d(t1) = %.4f\n", i, P[t1][i]);
    plot_distribution("out/distribution.svg", t1, (int)nice_step(ntrain));
    return 0;
}
