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

/* ---------- SVG charts ---------- */

#define W 900   /* chart size, pixels */
#define H 380
#define ML 60   /* left and bottom margins */
#define MB 30

double ch_ymax;   /* value axis 0..ch_ymax, time axis 0..T */

double px(double t) { return ML + t / T * (W - ML - 10); }
double py(double v) { return H - MB - v / ch_ymax * (H - MB - 10); }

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

/* open a chart: axes, dashed grid every ystep, time labels in hours */
FILE *chart_open(const char *fname, double ymax, double ystep)
{
    FILE *f = fopen(fname, "w");
    double v;
    int h;

    if (f == NULL) {
        printf("cannot create %s\n", fname);
        exit(1);
    }
    ch_ymax = ymax;
    fprintf(f, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%d\" height=\"%d\" "
               "font-family=\"Arial\" font-size=\"12\">\n", W, H);
    fprintf(f, "<rect width=\"%d\" height=\"%d\" fill=\"white\"/>\n", W, H);
    for (v = ystep; v <= ymax + 1e-9; v += ystep) {
        fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\" "
                   "stroke-width=\"0.5\" stroke-dasharray=\"4,4\"/>\n", px(0), py(v), px(T), py(v));
        fprintf(f, "<text x=\"%d\" y=\"%.1f\" text-anchor=\"end\">%g</text>\n", ML - 5, py(v) + 4, v);
    }
    for (h = 0; h <= 24; h += 2)
        fprintf(f, "<text x=\"%.1f\" y=\"%d\" text-anchor=\"middle\">%d</text>\n",
                px(h * 6.0 / step), H - 10, h);
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\"/>\n",
            px(0), py(0), px(T), py(0));
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\"/>\n",
            px(0), py(0), px(0), py(ymax));
    return f;
}

void chart_line(FILE *f, const double *y, const char *color, double width)
{
    int t;

    fprintf(f, "<polyline fill=\"none\" stroke=\"%s\" stroke-width=\"%g\" points=\"", color, width);
    for (t = 0; t < T; t++)
        fprintf(f, "%.1f,%.1f ", px(t), py(y[t]));
    fprintf(f, "\"/>\n");
}

void chart_close(FILE *f)
{
    fprintf(f, "</svg>\n");
    fclose(f);
}

/* template band: upper and lower bounds of the levels with P > 0 (green), M (red) */
void draw_template(FILE *f)
{
    double up[NBIN], down[NBIN], m[NBIN];
    int t;

    for (t = 0; t < T; t++) {
        up[t] = hi[t] * w;
        down[t] = (lo[t] - 1) * w;
        m[t] = value_of(M[t]);
    }
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"blue\"/>\n",
            px(0), py(Kmax), px(T), py(Kmax));
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" fill=\"blue\">Kmax</text>\n", px(0) + 5, py(Kmax) - 4);
    chart_line(f, up, "green", 1.5);
    chart_line(f, down, "green", 1.5);
    chart_line(f, m, "red", 1.5);
}

/* K(t) of the training days (grey), with the template if templ != 0 */
void plot_template(const char *fname, int templ)
{
    double ymax = ceil(Kmax / nice_step(Kmax)) * nice_step(Kmax);
    FILE *f = chart_open(fname, ymax, nice_step(Kmax));
    int r;

    for (r = 0; r < R; r++)
        chart_line(f, K[train_days[r]], templ ? "grey" : "black", 0.7);
    if (templ)
        draw_template(f);
    chart_close(f);
}

/* K(t) of day d (black), points above the template marked by red crosses */
void plot_day(const char *fname, int d)
{
    double ymax = Kmax, ystep;
    FILE *f;
    int t;

    for (t = 0; t < T; t++)
        if (K[d][t] > ymax)
            ymax = K[d][t];
    ystep = nice_step(ymax);
    f = chart_open(fname, ceil(ymax / ystep) * ystep, ystep);
    draw_template(f);
    chart_line(f, K[d], "black", 1);
    for (t = 0; t < T; t++)
        if (L[d][t] > hi[t])
            fprintf(f, "<path d=\"M%.1f %.1fl6 6m-6 0l6 -6\" stroke=\"red\" stroke-width=\"1.5\"/>\n",
                    px(t) - 3, py(K[d][t]) - 3);
    chart_close(f);
}

/* probabilities P_i(t) of all levels: the darker the mark, the larger P */
void plot_levels(const char *fname)
{
    FILE *f = chart_open(fname, N, 1);
    int t, i;

    for (t = 0; t < T; t++)
        for (i = 1; i <= N; i++)
            if (P[t][i] > 1e-9)
                fprintf(f, "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" "
                           "fill=\"black\" fill-opacity=\"%.2f\"/>\n",
                        px(t), py(i), px(1) - px(0), py(i - 1) - py(i), 0.15 + 0.85 * P[t][i]);
    chart_close(f);
}

/*
 * Distribution P_i(t1) over the levels at time t1,
 * horizontal bars from the line t = t1, level N is above Kmax.
 */
void plot_distribution(const char *fname, int t1)
{
    double scale = T / 4.0;   /* bar length for P = 1, in time steps */
    FILE *f = chart_open(fname, N, 1);
    int i;

    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"blue\" stroke-width=\"1.5\"/>\n",
            px(0), py(N - 1), px(T), py(N - 1));
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" fill=\"blue\">Kmax</text>\n", px(0) + 5, py(N - 1) - 4);
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\"/>\n",
            px(t1), py(0), px(t1), py(N));
    fprintf(f, "<text x=\"%.1f\" y=\"%d\" text-anchor=\"middle\">t1</text>\n", px(t1), H - 22);
    for (i = 1; i <= N; i++)
        if (P[t1][i] > 1e-9)
            fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\" stroke-width=\"3\"/>\n",
                    px(t1), py(i - 0.5), px(t1 + P[t1][i] * scale), py(i - 0.5));
    fprintf(f, "<polyline fill=\"none\" stroke=\"green\" points=\"");
    for (i = 1; i <= N; i++)
        fprintf(f, "%.1f,%.1f ", px(t1 + P[t1][i] * scale), py(i - 0.5));
    fprintf(f, "\"/>\n");
    chart_close(f);
}

/*
 * Verification for n levels and time step s: mean |K - M| on the training days
 * and on the normal test days, points above the template on the normal
 * test days and on the last test day (13 July).
 */
void research(int n, int s)
{
    double dev, dtr = 0, dts = 0;
    int r, k, above = 0, last;

    N = n;
    step = s;
    prepare();
    build_template();
    for (r = 0; r < R; r++) {
        check_day(train_days[r], &dev);
        dtr += dev / R;
    }
    for (k = 0; k < NTEST - 1; k++) {
        above += check_day(test_days[k], &dev);
        dts += dev / (NTEST - 1);
    }
    last = check_day(test_days[NTEST - 1], &dev);
    printf("%3d %4d %8.1f %9.1f %9.1f %7d of %4d %5d of %3d (%.0f%%)\n", N, step * 10, w, dtr, dts,
           above, (NTEST - 1) * T, last, T, 100.0 * last / T);
}

int main(int argc, char **argv)
{
    int nlist[] = {10, 20, 40, 80}, slist[] = {1, 3, 6};
    double dev, sum, err = 0;
    int n0 = 20, s0 = 1, r, k, i, t, out, t1;

    if (argc > 1)
        n0 = atoi(argv[1]);
    if (argc > 2)
        s0 = atoi(argv[2]);
    read_data("data/requests.txt");

    printf("N   dt,min  width  train|K-M|  test|K-M|  above (normal days)  above (13 July)\n");
    for (i = 0; i < 4; i++)
        for (k = 0; k < 3; k++)
            research(nlist[i], slist[k]);

    printf("\nmain template:\n");
    research(n0, s0);
    printf("\ntraining days: %d, time steps: %d, dt = %d min\n", R, T, step * 10);
    printf("N = %d, Kmax = %g, level width %g\n", N, Kmax, w);
    for (t = 0; t < T; t++) {
        sum = 0;
        for (i = 1; i <= N; i++)
            sum += P[t][i];
        if (fabs(sum - 1) > err)
            err = fabs(sum - 1);
    }
    printf("max |sum P_i(t) - 1| = %.2e\n", err);
    for (r = 0; r < R; r++) {
        out = check_day(train_days[r], &dev);
        printf("train day %2d: above template %3d of %d, mean |K - M| %.1f\n", train_days[r], out, T, dev);
    }
    for (k = 0; k < NTEST; k++) {
        out = check_day(test_days[k], &dev);
        printf("test  day %2d: above template %3d of %d, mean |K - M| %.1f\n", test_days[k], out, T, dev);
    }

    t1 = T / 2;
    printf("\nt1 = %d (%02d:%02d), M(t1) = %.2f\n", t1, t1 * step * 10 / 60, t1 * step * 10 % 60, M[t1]);
    for (i = 1; i <= N; i++)
        if (P[t1][i] > 1e-9)
            printf("P%d(t1) = %.2f\n", i, P[t1][i]);

    make_dir("out");
    plot_template("out/statistics.svg", 0);
    plot_template("out/template.svg", 1);
    plot_levels("out/levels.svg");
    plot_distribution("out/distribution.svg", t1);
    for (k = 0; k < NTEST; k++) {
        char fname[64];
        sprintf(fname, "out/day%d.svg", test_days[k]);
        plot_day(fname, test_days[k]);
    }
    return 0;
}
