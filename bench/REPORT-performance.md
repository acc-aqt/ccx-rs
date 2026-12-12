# ccx-rs v1 benchmark report: Performance

Part of the [benchmark report](REPORT.md).

## Performance

bench/perf.py, ccx-rs against ccx 2.24 (SPOOLES), measured 2026-12-08T07:21 to 2026-12-08T08:26 UTC on an otherwise idle machine (no other workload; run under `caffeinate` so the machine cannot sleep; 1-minute load average 1.21-6.89 when each timing started; this is the harness's own load: the 1-minute average decays slowly after the preceding verification and 10-thread runs). Sweep = 2:1:1 steel box clamped at x=0 under gravity (bench/sweep.py); real decks = bench/decks. Every configuration is first run once and its results checked against the ccx 1-thread reference with the accuracy gate; only verified configurations are timed: hyperfine, that first run as warm-up, then 5 runs. Times are `median [min-max]` in seconds over the timed runs (every run in perf.csv). Threads: OMP_NUM_THREADS for both solvers (1, 10). Peak memory = maximum resident set size of the verification run.

Scope: the size sweep covers C3D10 and C3D20R, the element types ticket #19 asks to time. The other six types (C3D4, C3D6, C3D8, C3D8R, C3D15, C3D20) are covered by the [accuracy benchmarks](REPORT-accuracy.md) and the [test suite](REPORT-agreement.md) but not timed. 1M DOF was not run: the sparse factor alone would exceed this machine's memory (see the [soft performance goal](REPORT.md#soft-performance-goal)).

Real decks: the NAFEMS LE10 fine meshes (C3D20 and C3D20R) from the calculix-models project, with only *EL PRINT S, COORD reduced to S. Those meshes are mapped, not unstructured. The I-beam and tube benchmarks (also mapped meshes, loaded through *COUPLING with *DISTRIBUTING or through *DISTRIBUTING COUPLING) pass `ccx-rs --check` since the constraint cards are supported, and all their mesh levels are within the gate against ccx 2.24; they are not in bench/decks yet, so they were not timed. No other calculix-models deck passes `ccx-rs --check`: the lens-cap studies use *SPRING and *RIGID BODY in a deck with a *CONTACT PAIR (their mesh include files have no step), and the tennis-impact studies use *SPRING, *MASS and *DYNAMIC. So no unstructured real deck could be timed.

| case | DOF | ccx 2.24 (SPOOLES) 1t | ccx-rs 1t | speed-up 1t | ccx 2.24 (SPOOLES) 10t | ccx-rs 10t | speed-up 10t | RSS ccx 1t (MB) | RSS ccx-rs 1t (MB) |
|---|---|---|---|---|---|---|---|---|---|
| C3D10_1k | 675 | 0.014 [0.014-0.015] | 0.006 [0.006-0.006] | 2.29 | 0.015 [0.015-0.018] | 0.007 [0.007-0.007] | 2.10 | 9.7 | 7.5 |
| C3D10_10k | 7,623 | 0.234 [0.234-0.235] | 0.087 [0.086-0.088] | 2.68 | 0.164 [0.162-0.167] | 0.098 [0.097-0.099] | 1.68 | 64.8 | 64.5 |
| C3D10_100k | 91,875 | 13.1 [13.1-13.2] | 4.049 [4.041-4.053] | 3.25 | 4.688 [4.545-4.724] | 2.337 [2.328-2.347] | 2.01 | 1305.6 | 1233.8 |
| C3D10_300k | 299,811 | 121.8 [121.7-122.1] | 37.4 [37.4-37.6] | 3.25 | 36.7 [36.6-37.2] | 13.4 [13.2-13.4] | 2.75 | 6440.0 | 5368.8 |
| C3D20R_1k | 1,128 | 0.025 [0.025-0.026] | 0.012 [0.012-0.013] | 2.02 | 0.023 [0.023-0.026] | 0.014 [0.014-0.015] | 1.60 | 12.8 | 12.1 |
| C3D20R_10k | 10,608 | 0.453 [0.453-0.454] | 0.188 [0.188-0.188] | 2.41 | 0.277 [0.271-0.282] | 0.191 [0.189-0.192] | 1.45 | 124.0 | 121.0 |
| C3D20R_100k | 91,488 | 18.6 [18.6-18.8] | 6.230 [6.229-6.248] | 2.99 | 6.569 [6.508-6.644] | 3.179 [3.173-3.180] | 2.07 | 1736.1 | 1658.6 |
| C3D20R_300k | 316,368 | 210.6 [210.6-210.7] | 64.0 [63.9-64.0] | 3.29 | 62.2 [60.8-62.6] | 20.6 [20.5-20.8] | 3.02 | 8080.8 | 7044.7 |
| le10_fine_c3d20 | 43,491 | 4.523 [4.522-4.528] | 3.288 [3.286-3.291] | 1.38 | 2.082 [2.073-2.096] | 1.793 [1.780-1.798] | 1.16 | 739.4 | 864.2 |
| le10_fine_c3d20r | 43,491 | 4.411 [4.407-4.422] | 2.990 [2.976-3.016] | 1.48 | 2.042 [2.020-2.075] | 1.483 [1.481-1.491] | 1.38 | 720.9 | 826.9 |

Speed-up = ccx 2.24 (SPOOLES) time / ccx-rs time at the same thread count.

![wall-clock time scaling](plots/timing.png)

![speed-up of ccx-rs over ccx 2.24 (SPOOLES)](plots/speedup.png)

![peak memory scaling](plots/memory.png)

### ccx-rs phase breakdown

From `ccx-rs --timing` on the verification run (one run, so it can differ slightly from the hyperfine median). nnz(L) = stored factor entries.

| case | threads | nnz(L) | parse | assemble | order | factorize | solve | recovery | write | total |
|---|---|---|---|---|---|---|---|---|---|---|
| C3D10_1k | 1 | 83,232 | 0.001 | 0.001 | 0.000 | 0.001 | 0.000 | 0.000 | 0.001 | 0.005 |
| C3D10_1k | 10 | 83,232 | 0.000 | 0.001 | 0.000 | 0.001 | 0.000 | 0.000 | 0.001 | 0.005 |
| C3D10_10k | 1 | 2,781,801 | 0.004 | 0.016 | 0.006 | 0.039 | 0.001 | 0.008 | 0.011 | 0.086 |
| C3D10_10k | 10 | 2,781,801 | 0.004 | 0.015 | 0.006 | 0.048 | 0.002 | 0.007 | 0.010 | 0.095 |
| C3D10_100k | 1 | 89,129,502 | 0.055 | 0.210 | 0.153 | 3.324 | 0.043 | 0.116 | 0.124 | 4.057 |
| C3D10_100k | 10 | 89,129,502 | 0.054 | 0.207 | 0.153 | 1.608 | 0.051 | 0.118 | 0.124 | 2.348 |
| C3D10_300k | 1 | 469,649,475 | 0.180 | 0.801 | 0.709 | 34.8 | 0.230 | 0.429 | 0.411 | 37.8 |
| C3D10_300k | 10 | 469,649,475 | 0.179 | 0.795 | 0.703 | 10.4 | 0.204 | 0.424 | 0.396 | 13.3 |
| C3D20R_1k | 1 | 276,552 | 0.001 | 0.003 | 0.001 | 0.003 | 0.000 | 0.001 | 0.002 | 0.011 |
| C3D20R_1k | 10 | 276,552 | 0.001 | 0.003 | 0.001 | 0.004 | 0.000 | 0.002 | 0.002 | 0.012 |
| C3D20R_10k | 1 | 5,914,116 | 0.005 | 0.034 | 0.014 | 0.097 | 0.003 | 0.018 | 0.014 | 0.187 |
| C3D20R_10k | 10 | 5,914,116 | 0.005 | 0.033 | 0.013 | 0.093 | 0.004 | 0.018 | 0.014 | 0.184 |
| C3D20R_100k | 1 | 121,361,085 | 0.042 | 0.333 | 0.220 | 5.239 | 0.057 | 0.186 | 0.115 | 6.235 |
| C3D20R_100k | 10 | 121,361,085 | 0.041 | 0.329 | 0.220 | 2.180 | 0.065 | 0.188 | 0.115 | 3.182 |
| C3D20R_300k | 1 | 687,839,346 | 0.152 | 1.467 | 1.101 | 59.6 | 0.306 | 0.664 | 0.401 | 64.0 |
| C3D20R_300k | 10 | 687,839,346 | 0.147 | 1.460 | 1.100 | 16.2 | 0.279 | 0.669 | 0.394 | 20.6 |
| le10_fine_c3d20 | 1 | 61,093,776 | 0.021 | 0.285 | 0.102 | 2.523 | 0.032 | 0.253 | 0.056 | 3.293 |
| le10_fine_c3d20 | 10 | 61,093,776 | 0.021 | 0.282 | 0.102 | 1.017 | 0.032 | 0.253 | 0.056 | 1.785 |
| le10_fine_c3d20r | 1 | 61,093,776 | 0.021 | 0.142 | 0.103 | 2.525 | 0.032 | 0.087 | 0.052 | 2.983 |
| le10_fine_c3d20r | 10 | 61,093,776 | 0.021 | 0.141 | 0.102 | 1.021 | 0.033 | 0.088 | 0.053 | 1.481 |

![ccx-rs phase breakdown](plots/phases.png)

