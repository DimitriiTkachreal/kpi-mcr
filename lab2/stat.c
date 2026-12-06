/*
 * Statistics of a web server functional parameter:
 * K - number of requests to the server in every 10 minutes of a day.
 * Input: NASA Kennedy Space Center WWW server log, July 1995 (Common Log Format).
 * Output: data/requests.txt, one line per day: day, then 144 values of K.
 */
#include <stdio.h>
#include <string.h>

#define NDAY 31
#define NBIN 144   /* 10-minute intervals in a day */

int K[NDAY + 1][NBIN];
int total[NDAY + 1];

int main(int argc, char **argv)
{
    const char *fin = "data/NASA_access_log_Jul95", *fout = "data/requests.txt";
    char line[4096], *p;
    int d, h, m, b, n = 0, bad = 0;
    FILE *f;

    if (argc > 1)
        fin = argv[1];
    f = fopen(fin, "r");
    if (f == NULL) {
        printf("cannot open %s\n", fin);
        return 1;
    }
    /* host - - [01/Jul/1995:00:00:01 -0400] "GET /history/apollo/ HTTP/1.0" 200 6245 */
    while (fgets(line, sizeof(line), f) != NULL) {
        p = strchr(line, '[');
        if (p == NULL || sscanf(p, "[%d/Jul/1995:%d:%d", &d, &h, &m) != 3
            || d < 1 || d > NDAY || h < 0 || h > 23 || m < 0 || m > 59) {
            bad++;
            continue;
        }
        b = h * 6 + m / 10;
        K[d][b]++;
        total[d]++;
        n++;
    }
    fclose(f);
    printf("requests: %d, lines skipped: %d\n", n, bad);

    f = fopen(fout, "w");
    if (f == NULL) {
        printf("cannot create %s\n", fout);
        return 1;
    }
    printf("day  requests  max K\n");
    for (d = 1; d <= NDAY; d++) {
        int mx = 0;
        if (total[d] == 0)
            continue;
        fprintf(f, "%d", d);
        for (b = 0; b < NBIN; b++) {
            fprintf(f, " %d", K[d][b]);
            if (K[d][b] > mx)
                mx = K[d][b];
        }
        fprintf(f, "\n");
        printf("%3d %9d %6d\n", d, total[d], mx);
    }
    fclose(f);
    return 0;
}
