# Markov chain template of web server behavior

Lab 2 of the course "Methods of cyberattack recognition", KPI, group KV-41.

Normal behavior template of a web server built by a Markov chain
(Kolmogorov-Chapman equations), written in C.

## Data

Log of the NASA Kennedy Space Center WWW server, July 1995
(`data/NASA_access_log_Jul95.gz`, 1891714 requests, source: Internet Traffic Archive,
https://ita.ee.lbl.gov/html/contrib/NASA-HTTP.html).

Functional parameter of the server: K - number of requests in 10 minutes.

## Programs

**stat.c** - collects the statistics. Reads the log, counts the requests in every
10-minute interval of every day and writes `data/requests.txt`:
one line per day, the day number and 144 values of K.

**markov.c** - builds and verifies the template.

1. Template days: 10 working days 5, 6, 7, 10, 11, 12, 14, 17, 18, 19 July.
   Test days: 20, 21, 24, 25, 26, 27 July (normal) and 13 July
   (launch of the shuttle STS-70, abnormal load).
2. Values are summed into time steps dt (10 min by default).
   The range 0..Kmax (Kmax - maximum on the template days) is split
   into N-1 equal levels, level N means K > Kmax (N = 20 by default).
3. For every step t: n_i(t) - number of template days on level i,
   n_ij(t) - number of days that moved from level i to level j,
   p_ij(dt) = n_ij(t) / n_i(t-1).
4. Probabilities of the levels from the Kolmogorov-Chapman equations:
   `P_j(t) = P_j(t-1) - P_j(t-1) sum_{i!=j} p_ji + sum_{i!=j} P_i(t-1) p_ij`,
   `P_i(t0) = n_i(t0) / 10`, `sum_i P_i(t) = 1`.
5. Template: expected level `M(t) = sum_i i P_i(t)` and the band of the levels
   with `P_i(t) > 0`. A point of a day above the band is abnormal.
6. Verification: for every test day - number of points above the template and
   mean |K - M|; the same for N = 10, 20, 40, 80 and dt = 10, 30, 60 min.

Charts are written to `out/` as SVG:

| File | Chart |
|------|-------|
| `statistics.svg` | K(t) of the template days |
| `template.svg` | K(t) of the template days (grey), band (green), M(t) (red) |
| `levels.svg` | probabilities P_i(t), the darker the larger |
| `distribution.svg` | distribution P_i(t1) at 12:00 |
| `dayD.svg` | test day D (black) on the template, points above it - red crosses |

## Quick start in VS Code

Open the folder in VS Code.
Task **statistics** unpacks the log, builds `stat.c` and writes `data/requests.txt`
(the file is already in the repository).
Task **run** (or **Ctrl+Shift+B** to build only) builds and runs `markov.c`.
The tasks expect gcc in `C:\msys64\mingw64\bin`.

## Build and run

```
gcc -O2 -Wall stat.c -o stat
gcc -O2 -Wall markov.c -o markov -lm
./stat
./markov [N] [dt in 10-minute steps]
```

Output of `./markov` is in `results.txt`.
