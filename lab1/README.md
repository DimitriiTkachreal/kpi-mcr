# PNN on KDD-99

Lab 1 of the course "Methods of cyberattack recognition", KPI, group KV-41.

Recognition of network attacks from the KDD Cup 1999 database
by a probabilistic neural network (PNN), written in C.

## What the program does

1. Reads `data/kddcup.data_10_percent`: 494021 records, 41 features and a class label.
2. Encodes the string fields `protocol_type`, `service`, `flag` and the label
   by the index of the first appearance of the string (3 protocols, 66 services,
   11 flags, 23 classes).
3. Normalizes every feature into [0,1]: `x' = (x - min) / (max - min)`, 0 if `max = min`.
4. Takes one random record from each of the 10 most numerous classes into the test set
   (`srand(1)`), the other 494011 records are the training set.
5. Builds the PNN:
   - pattern layer: one neuron per training record, its weights are the record,
     `y_j = exp(-sum_i (x_i - w_ij)^2 / sigma^2)`;
   - summation layer: `y_c` is the sum of `y_j` of the records of class `c`;
   - output: the class with the largest `y_c`.
6. Feeds 10 training and 10 test examples to the network and prints for each one
   the recognized class, the error `e = 1 - y_true / sum_c y_c` and the time,
   then the average error and the average time.
7. Runs the test examples again with all processor threads (OpenMP)
   and prints the speedup.

## Files

| File | Contents |
|------|----------|
| `pnn.c` | the program |
| `data/kddcup.data_10_percent.gz` | KDD Cup 1999, 10% data set |
| `results.txt` | output of the program |

## Quick start in VS Code

Open the folder in VS Code and run the task **run** (Terminal - Run Task - run).
It unpacks the data if it is not unpacked yet, builds the program and runs it.
**Ctrl+Shift+B** only builds. The tasks expect gcc in `C:\msys64\mingw64\bin`.

## Build

gcc with OpenMP, e.g. MSYS2 MinGW-w64 (`pacman -S mingw-w64-x86_64-gcc`):

```
gcc -O2 -Wall -fopenmp pnn.c -o pnn -lm
```

## Run

Unpack the data first (Git Bash, MSYS2 or Linux; on Windows 7-Zip works too):

```
gzip -dk data/kddcup.data_10_percent.gz
```

Then

```
pnn [data file] [sigma]
```

By default the data file is `data/kddcup.data_10_percent` and `sigma = 0.05`.

## Results

`sigma = 0.05`:

| Examples | Recognized | Average error | Average time, ms |
|----------|-----------:|--------------:|-----------------:|
| training, 1 thread | 10 of 10 | 0.0319 | 18.50 |
| test, 1 thread | 9 of 10 | 0.1412 | 19.80 |
| test, 20 threads | 9 of 10 | 0.1412 | 6.30 |

Speedup with 20 threads: 3.14. The test record of `ipsweep` is recognized as `nmap`.
Full output is in [results.txt](results.txt).
