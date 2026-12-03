# MATLAB vs Python: speed of the exact engine (2026-11-11)

**Latest: the last section** ("After the EnvelopeMin speed-up"). The first table below is Python
without the accelerators, before the kink fix; the sections after it are the steps in between.

**Read with care.** One machine (Frances, 64 cores), shared: another user was logged in and the
load average was 0.8-2.9 during the run. MATLAB and Python ran CONCURRENTLY, each on one thread.
Times are the BEST of 4 calls per fixture, except the fixtures whose first call took over 20 s,
which ran ONCE (3 slow biconjugates and 3 of the fast AlgCrv ones). The slow rows are therefore
single measurements, and a ratio near 1 there is a tie, not a ranking.

## What ran

| | MATLAB | Python |
|---|---|---|
| version | R2024a, `-singleCompThread` | CPython 3.10.12 |
| exact integers | doubles to 2^53, then `java.math.BigInteger` (bigZ, ratQ big paths) | built-in `int` (unbounded), `fractions.Fraction` |
| floating point | MATLAB built-ins (`roots`, `\`, `eig`) | numpy 2.2.6 (`roots`, `linalg.solve/eigh/lstsq`, `RandomState`), BLAS = scipy-openblas 0.3.29, 1 thread |
| CAS | Symbolic Math Toolbox: only in `algRowFails` fallbacks when Yun overflows 2^53 (not reached here) | none (sympy is test-only; a lint test keeps it out of `cca2/`) |
| other | -- | stdlib only (`math`, `json`, `os`); python-flint / numba NOT used in this table (see the addendum) |

Fixtures: the 200 distinct exact inputs the MATLAB suites pass to `conjQ` / `biconjQ`
(`bench/fixtures.json`, from the goldens). Scripts: `bench/bench_matlab.m`, `bench/bench_python.py`,
`bench/compare.py`. Both engines returned without error on all 200; their outputs are the ones the
golden tests compare (identical QuaCons; AlgCrv / EnvelopeMin equal at the sampled points).

## Result
| bucket | call | result | fixtures | MATLAB total (s) | Python total (s) | Python/MATLAB total | median ratio | ratio range |
|---|---|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 68.372 | 53.111 | 0.78 | 0.83 | 0.74 - 4.32 |
| fast | biconjQ | QuaCon | 41 | 0.134 | 0.250 | 1.87 | 1.70 | 0.12 - 3.25 |
| fast | conjQ | QuaCon | 140 | 10.203 | 16.128 | 1.58 | 1.58 | 0.01 - 3.73 |
| slow | biconjQ | AlgCrv | 2 | 490.503 | 604.379 | 1.23 | 1.09 | 0.88 - 1.29 |
| slow | biconjQ | EnvelopeMin | 1 | 561.973 | 264.728 | 0.47 | 0.47 | 0.47 - 0.47 |
| slow | conjQ | QuaCon | 11 | 0.029 | 0.063 | 2.16 | 1.87 | 1.58 - 2.59 |

Slowest fixtures (best time, seconds):
| id | source | call | result | MATLAB | Python | ratio | reps M/P |
|---|---|---|---|---|---|---|---|
| 191 | slow_erratumBiconjEx2Test | biconjQ | EnvelopeMin | 561.97 | 264.73 | 0.47 | 1/1 |
| 196 | slow_kinkSubdivisionTest | biconjQ | AlgCrv | 416.93 | 539.34 | 1.29 | 1/1 |
| 200 | slow_minSubdivisionTest | biconjQ | AlgCrv | 73.57 | 65.04 | 0.88 | 1/1 |
| 177 | biconj | biconjQ | AlgCrv | 35.80 | 26.51 | 0.74 | 1/1 |
| 174 | biconj | biconjQ | AlgCrv | 20.03 | 16.72 | 0.83 | 1/4 |
| 165 | biconj | biconjQ | AlgCrv | 12.44 | 9.40 | 0.76 | 4/4 |
| 170 | biconj | conjQ | QuaCon | 3.51 | 4.58 | 1.31 | 4/4 |
| 91 | conj | conjQ | QuaCon | 1.44 | 2.43 | 1.69 | 4/4 |
| 98 | conj | conjQ | QuaCon | 1.12 | 2.00 | 1.78 | 4/4 |
| 35 | conj | conjQ | QuaCon | 0.98 | 1.55 | 1.58 | 4/4 |
| 80 | conj | conjQ | QuaCon | 0.44 | 0.72 | 1.63 | 4/4 |
| 110 | conj | conjQ | QuaCon | 0.39 | 0.70 | 1.80 | 4/4 |

Spread worst/best over repetitions (fixtures above 1 ms): MATLAB median 1.26 max 15.21; Python median 1.02 max 1.75.

Totals over all 200 fixtures (best times): **MATLAB 1131 s, Python 939 s**.

## Reading

- **Rational answers (`conjQ`, and `biconjQ` returning a QuaCon) are 1.6-1.9x slower in Python**
  (medians), at a few ms each: this is interpreted Python on small integer lists against MATLAB's
  vectorised doubles. The absolute cost is small (16 s for all 140 conjugates).
- **Algebraic answers (AlgCrv) are a wash**: Python 0.74-0.88x on four of the six, 1.29x on the
  kink (one run each for the big ones). The time on both sides is the float screens (Bernstein
  sign tests, cell sampling) and the certificate's box recursion, not exact arithmetic.
- **Erratum Example 2 (EnvelopeMin) is 2x faster in Python** (265 s vs 562 s, one run each).
  Why was not profiled on the MATLAB side; a plausible cause is MATLAB's BigInteger round trips
  through Java, which Python's ints do not need -- unverified.
- **Python's times are steadier**: worst/best over repetitions median 1.02 (MATLAB 1.26, max 15
  -- MATLAB's first calls after a cache flush).

**Libraries (as of this table):** the one cProfile of a small algebraic subdivision (9.6 s) put
the time in `cell_sample_point` and `poly_sign_on` (numpy on 3x3 to 5x5 matrices, i.e. call
overhead), not in exact polynomial arithmetic. That changed the same day -- see the addendum.

## Addendum (later on 2026-11-11): the kink after the port fix, with optional accelerators

The table above predates two changes: the port gained `algRowFails`' rows against a face cubic in z
(topRowPolys / topFaceRow; the kink is now 317 faces as in MATLAB, not 334), and those rows made
Yun's square-free decomposition hot (pure-Python PRS gcds; erratum Example 2 ran > 30 min). A
cProfile of the kink (1090 s profiled) then read: Yun / PRS gcds ~220 s, the brute-force surd-corner
search 319 s (5503 calls, mostly repeated corners), Bernstein box tests 196 s (8.5M calls), cell
interiors 164 s. Three changes, all optional and with the pure-Python / numpy path as reference:

| config | what | kink biconjQ, best of 2 (s) | the 2 runs |
|---|---|---|---|
| A | before (commit d64cb06) | 627 | 627, 629 |
| B | + python-flint 0.9.0 `factor_squarefree` for Yun (`cca2/_poly.py`), surd corners remembered | 310 | 312, 310 |
| C | B + numba 0.62.1 Bernstein box test (`cca2/_poly_sign_nb.py`) | 179 | 179, 187 |

A, B, C ran CONCURRENTLY (one process each, same load, average 1.0-2.1) on the shared machine; all
returned the 317-face AlgCrv. C against A: 3.5x. The slow bucket (23/0) took 219 s for erratum
Example 2 under C (265 s in the table above, before the port fix; one run each). For reference only
-- not measured side by side: MATLAB took 417 s on the kink in the table's run (539 s was Python's,
at 334 faces; corrected here). Switch off with
CCA2_FLINT=0 / CCA2_NUMBA=0; the fast bucket is 2733/0 either way.

## Rerun with accelerators (2026-11-11, 18:37-18:59)

Same 200 fixtures and scripts, code at e1e70a0. Python with **python-flint 0.9.0** (Yun's square-free
step) and **numba 0.62.1** (the Bernstein box test), plus the remembered surd corners; MATLAB
unchanged (R2024a, `-singleCompThread`). FOUR processes ran CONCURRENTLY, two full passes per engine,
on the shared machine (load 0.3 at the start, 1.5-2.2 at the end). Per fixture: the best over both
passes, so the slow fixtures are now **best of 2** on both sides (they were single runs above). Both
engines returned without error on all 200. Raw: `bench/run2/`; table: `python3 compare.py
run2/matlab_p1.jsonl,run2/matlab_p2.jsonl run2/python_p1.jsonl,run2/python_p2.jsonl`.

| bucket | call | result | fixtures | MATLAB total (s) | Python total (s) | Python/MATLAB total | median ratio | ratio range |
|---|---|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 66.581 | 48.709 | 0.73 | 1.00 | 0.58 - 5.96 |
| fast | biconjQ | QuaCon | 41 | 0.135 | 0.248 | 1.83 | 1.75 | 0.13 - 3.27 |
| fast | conjQ | QuaCon | 140 | 9.896 | 15.952 | 1.61 | 1.59 | 0.02 - 3.38 |
| slow | biconjQ | AlgCrv | 2 | 483.898 | 225.449 | 0.47 | 0.52 | 0.44 - 0.60 |
| slow | biconjQ | EnvelopeMin | 1 | 569.669 | 204.172 | 0.36 | 0.36 | 0.36 - 0.36 |
| slow | conjQ | QuaCon | 11 | 0.028 | 0.063 | 2.24 | 1.92 | 1.67 - 2.69 |

Slowest fixtures (best time, seconds):
| id | source | call | result | MATLAB | Python | ratio | reps M/P |
|---|---|---|---|---|---|---|---|
| 191 | slow_erratumBiconjEx2Test | biconjQ | EnvelopeMin | 569.67 | 204.17 | 0.36 | 2/2 |
| 196 | slow_kinkSubdivisionTest | biconjQ | AlgCrv | 411.33 | 181.63 | 0.44 | 2/2 |
| 200 | slow_minSubdivisionTest | biconjQ | AlgCrv | 72.57 | 43.82 | 0.60 | 2/2 |
| 177 | biconj | biconjQ | AlgCrv | 36.54 | 21.12 | 0.58 | 2/2 |
| 174 | biconj | biconjQ | AlgCrv | 17.55 | 17.56 | 1.00 | 5/8 |
| 165 | biconj | biconjQ | AlgCrv | 12.40 | 9.44 | 0.76 | 8/8 |
| 170 | biconj | conjQ | QuaCon | 3.40 | 4.53 | 1.33 | 8/8 |
| 91 | conj | conjQ | QuaCon | 1.40 | 2.41 | 1.72 | 8/8 |
| 98 | conj | conjQ | QuaCon | 1.09 | 1.97 | 1.81 | 8/8 |
| 35 | conj | conjQ | QuaCon | 0.97 | 1.54 | 1.59 | 8/8 |
| 80 | conj | conjQ | QuaCon | 0.43 | 0.72 | 1.66 | 8/8 |
| 110 | conj | conjQ | QuaCon | 0.38 | 0.70 | 1.84 | 8/8 |

Totals over the 200 fixtures both engines finished (best times): MATLAB 1130 s, Python 495 s.

Spread worst/best over repetitions (fixtures above 1 ms): MATLAB median 1.57 max 21.54; Python median 1.04 max 27.36.

Per pass, the slow ones (s): Example 2 MATLAB 570 / 571, Python 204 / 212; kink MATLAB 416 / 411,
Python 182 / 187; min-subdivision MATLAB 73 / 73, Python 44 / 46. The Python "max 27" spread is
fixture 120's first call (0.12 s vs 0.0045 s), where the numba kernel is loaded from its cache.

**Reading.**
- **Algebraic answers now favour Python**: the three slow biconjugates are 2-2.8x faster (Example 2
  0.36, kink 0.44, min-subdivision 0.60), and the kink is now 317 faces on both sides. On the fast
  AlgCrv fixtures it is a tie or better (0.58-1.00), except two tiny ones (fixtures 183 and 186: 0.05 s
  MATLAB vs 0.29 s Python), which is fixed per-call overhead, not the algorithm.
- **Rational answers (`conjQ`, and `biconjQ` returning a QuaCon) are unchanged, still 1.6-1.9x
  slower in Python**, at a few ms each. The accelerators do not touch that path (interpreted Python on
  small integer lists).
- **Total over all 200: MATLAB 1130 s, Python 495 s** (it was 1131 vs 939 without the accelerators).

## After the conjQ speed-up (2026-11-11, 21:28-21:50)

Code at ee2d52e: on top of the accelerators, cellInterior's margin LP solves all its 3x3 vertex
systems in one batched LAPACK call (bit-identical vertices), conicMeet remembers each pair of conics
(79189 calls on the 151 conjugates, 4358 distinct pairs), and cellHasInterior's 400-point probe is
evaluated elementwise in numpy (same operations, same verdicts). `bench_python.py` now EMPTIES the two
memos MATLAB does not have (conicMeet's, the surd corners') before every timed call, so repetitions
are not flattered; algRowFails' memos mirror MATLAB's `persistent` ones and stay warm on both sides.
Same protocol as the previous section: two full passes per engine, four processes concurrent on the
shared machine (load 1.1-4.5 over the run), best over both passes. All 200 returned without error on
both sides. Raw: `bench/run3/`.

| bucket | call | result | fixtures | MATLAB total (s) | Python total (s) | Python/MATLAB total | median ratio | ratio range |
|---|---|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 65.973 | 44.386 | 0.67 | 0.95 | 0.50 - 5.31 |
| fast | biconjQ | QuaCon | 41 | 0.136 | 0.082 | 0.61 | 0.63 | 0.13 - 0.76 |
| fast | conjQ | QuaCon | 140 | 9.966 | 2.699 | 0.27 | 0.49 | 0.01 - 0.81 |
| slow | biconjQ | AlgCrv | 2 | 499.879 | 155.612 | 0.31 | 0.42 | 0.27 - 0.57 |
| slow | biconjQ | EnvelopeMin | 1 | 572.906 | 169.570 | 0.30 | 0.30 | 0.30 - 0.30 |
| slow | conjQ | QuaCon | 11 | 0.029 | 0.020 | 0.69 | 0.62 | 0.53 - 0.80 |

Slowest fixtures (best time, seconds):
| id | source | call | result | MATLAB | Python | ratio | reps M/P |
|---|---|---|---|---|---|---|---|
| 191 | slow_erratumBiconjEx2Test | biconjQ | EnvelopeMin | 572.91 | 169.57 | 0.30 | 2/2 |
| 196 | slow_kinkSubdivisionTest | biconjQ | AlgCrv | 426.67 | 113.57 | 0.27 | 2/2 |
| 200 | slow_minSubdivisionTest | biconjQ | AlgCrv | 73.21 | 42.04 | 0.57 | 2/2 |
| 177 | biconj | biconjQ | AlgCrv | 36.28 | 18.19 | 0.50 | 2/8 |
| 174 | biconj | biconjQ | AlgCrv | 17.44 | 16.53 | 0.95 | 5/8 |
| 165 | biconj | biconjQ | AlgCrv | 12.14 | 9.10 | 0.75 | 5/8 |
| 170 | biconj | conjQ | QuaCon | 3.44 | 0.57 | 0.17 | 8/8 |
| 91 | conj | conjQ | QuaCon | 1.41 | 0.35 | 0.25 | 8/8 |
| 98 | conj | conjQ | QuaCon | 1.09 | 0.36 | 0.33 | 8/8 |
| 35 | conj | conjQ | QuaCon | 0.96 | 0.30 | 0.31 | 8/8 |
| 80 | conj | conjQ | QuaCon | 0.43 | 0.12 | 0.28 | 8/8 |
| 84 | conj | conjQ | QuaCon | 0.43 | 0.11 | 0.26 | 8/8 |

Totals over the 200 fixtures both engines finished (best times): MATLAB 1149 s, Python 372 s.

Spread worst/best over repetitions (fixtures above 1 ms): MATLAB median 1.39 max 49.45; Python median 1.06 max 2.07.

First calls (s, pass 1 / pass 2): Example 2 MATLAB 573 / 576, Python 174 / 170; kink MATLAB 427 / 429,
Python 115 / 114; min-subdivision MATLAB 73 / 74, Python 42 / 42; fixture 177 MATLAB 36 / 37,
Python 18 / 19 -- so the "best" columns are not carried by warm memos.

**Reading.**
- **`conjQ` is now faster in Python on every fixture**: 140 conjugates 2.7 s vs MATLAB 10.0 s (total
  0.27, median 0.49, worst 0.81); it was 16.0 s (1.6x slower) in the previous section. The same
  routines carry `biconjQ` returning a QuaCon: 0.08 s vs 0.14 s.
- The kink also gained (182 -> 114 s), since its arrangement uses the same cell tests.
- **Total over all 200: MATLAB 1149 s, Python 372 s** (3.1x).

## After the AlgCrv speed-up (2026-11-11, 22:13-22:34)

Code at 6a73234: exact root signs build each Sturm chain once (memoised; integer evaluation at
dyadic points; FLINT gcd for the common-root test), cell sampling is numpy end to end, the
quadratic fibre computes its powers once per point, and algRowFails remembers each boundary
factor's integer form and screen points and each row matrix's float array. Every change was checked
bit-for-bit (or exactly) against the code before it; the golden tests (kink: 317 faces, face for face)
pass. `bench_python.py` empties ALL the Python-only memos before every timed call. Same protocol:
two passes per engine, four concurrent processes on the shared machine (load 2.2-4.7), best over
both passes; all 200 returned without error on both sides. Raw: `bench/run4/`.

| bucket | call | result | fixtures | MATLAB total (s) | Python total (s) | Python/MATLAB total | median ratio | ratio range |
|---|---|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 76.277 | 8.311 | 0.11 | 0.16 | 0.09 - 1.11 |
| fast | biconjQ | QuaCon | 41 | 0.133 | 0.083 | 0.62 | 0.63 | 0.12 - 0.80 |
| fast | conjQ | QuaCon | 140 | 9.940 | 2.700 | 0.27 | 0.51 | 0.01 - 0.83 |
| slow | biconjQ | AlgCrv | 2 | 486.264 | 56.974 | 0.12 | 0.13 | 0.11 - 0.16 |
| slow | biconjQ | EnvelopeMin | 1 | 562.384 | 44.569 | 0.08 | 0.08 | 0.08 - 0.08 |
| slow | conjQ | QuaCon | 11 | 0.028 | 0.020 | 0.70 | 0.62 | 0.52 - 0.81 |

Slowest fixtures (best time, seconds):
| id | source | call | result | MATLAB | Python | ratio | reps M/P |
|---|---|---|---|---|---|---|---|
| 191 | slow_erratumBiconjEx2Test | biconjQ | EnvelopeMin | 562.38 | 44.57 | 0.08 | 2/2 |
| 196 | slow_kinkSubdivisionTest | biconjQ | AlgCrv | 412.22 | 45.12 | 0.11 | 2/2 |
| 200 | slow_minSubdivisionTest | biconjQ | AlgCrv | 74.04 | 11.85 | 0.16 | 2/8 |
| 177 | biconj | biconjQ | AlgCrv | 35.64 | 3.15 | 0.09 | 2/8 |
| 174 | biconj | biconjQ | AlgCrv | 20.43 | 3.20 | 0.16 | 2/8 |
| 165 | biconj | biconjQ | AlgCrv | 20.10 | 1.84 | 0.09 | 2/8 |
| 170 | biconj | conjQ | QuaCon | 3.46 | 0.57 | 0.17 | 8/8 |
| 91 | conj | conjQ | QuaCon | 1.39 | 0.35 | 0.25 | 8/8 |
| 98 | conj | conjQ | QuaCon | 1.08 | 0.36 | 0.33 | 8/8 |
| 35 | conj | conjQ | QuaCon | 0.98 | 0.30 | 0.31 | 8/8 |
| 80 | conj | conjQ | QuaCon | 0.43 | 0.12 | 0.29 | 8/8 |
| 84 | conj | conjQ | QuaCon | 0.42 | 0.11 | 0.26 | 8/8 |

Totals over the 200 fixtures both engines finished (best times): MATLAB 1135 s, Python 113 s.

Spread worst/best over repetitions (fixtures above 1 ms): MATLAB median 1.36 max 19.08; Python median 1.06 max 2.06.

First calls (s, pass 1 / pass 2) -- Python now repeats fixtures 165, 174, 177 and 200 (first call under
20 s) while MATLAB does not, so these are the like-for-like numbers: Example 2 MATLAB 562 / 573,
Python 44.6 / 44.7; kink MATLAB 412 / 420, Python 45.1 / 45.5; min-subdivision MATLAB 75 / 74, Python
12.3 / 12.4; fixture 177 MATLAB 35.6 / 38.5, Python 3.3 / 3.3; 174 MATLAB 20.4 / 20.4, Python 3.3 / 3.3;
165 MATLAB 21.4 / 20.1, Python 2.3 / 2.3.

**Reading.**
- **Algebraic answers are now 6-13x faster in Python**: Example 2 45 s vs 562 s, kink 45 s vs 412 s,
  min-subdivision 12 s vs 74 s, the fast AlgCrv fixtures 2-3 s vs 20-36 s. The two tiny AlgCrv
  fixtures (183, 186: 0.06 s each) are a tie.
- Rational answers unchanged from the previous section (conjQ 2.7 s vs 9.9 s).
- **Total over all 200: MATLAB 1135 s, Python 113 s** (10x). Python's own path: 939 s (no
  accelerators) -> 495 s (accelerators) -> 372 s (conjQ) -> 113 s (AlgCrv).

## After the EnvelopeMin speed-up (2026-11-11, 23:03-23:26)

Code at 1ec840e: the exact fibre at big coefficients is one integer sum per layer (no Fractions),
the exact root-sign bisection runs on integers N / 2^e, the surd-corner search is vectorised, and
two smaller trims (shared products in the sample slack, cached kernel tables). Each change was
checked against the code before it (or the original) to the bit; golden tests pass. Same protocol:
two passes per engine, four concurrent processes on the shared machine (load 1.3-2.4), best over
both passes, all Python-only memos emptied before every timed call; all 200 returned without error
on both sides. Raw: `bench/run5/`.

| bucket | call | result | fixtures | MATLAB total (s) | Python total (s) | Python/MATLAB total | median ratio | ratio range |
|---|---|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 64.439 | 6.484 | 0.10 | 0.14 | 0.08 - 1.14 |
| fast | biconjQ | QuaCon | 41 | 0.134 | 0.083 | 0.62 | 0.62 | 0.12 - 0.79 |
| fast | conjQ | QuaCon | 140 | 9.898 | 2.753 | 0.28 | 0.57 | 0.01 - 0.81 |
| slow | biconjQ | AlgCrv | 2 | 485.508 | 52.368 | 0.11 | 0.12 | 0.10 - 0.14 |
| slow | biconjQ | EnvelopeMin | 1 | 566.117 | 26.798 | 0.05 | 0.05 | 0.05 - 0.05 |
| slow | conjQ | QuaCon | 11 | 0.028 | 0.020 | 0.70 | 0.63 | 0.52 - 0.80 |

Slowest fixtures (best time, seconds):
| id | source | call | result | MATLAB | Python | ratio | reps M/P |
|---|---|---|---|---|---|---|---|
| 191 | slow_erratumBiconjEx2Test | biconjQ | EnvelopeMin | 566.12 | 26.80 | 0.05 | 2/2 |
| 196 | slow_kinkSubdivisionTest | biconjQ | AlgCrv | 412.58 | 41.83 | 0.10 | 2/2 |
| 200 | slow_minSubdivisionTest | biconjQ | AlgCrv | 72.92 | 10.54 | 0.14 | 2/8 |
| 177 | biconj | biconjQ | AlgCrv | 34.99 | 2.75 | 0.08 | 2/8 |
| 174 | biconj | biconjQ | AlgCrv | 17.28 | 2.34 | 0.14 | 8/8 |
| 165 | biconj | biconjQ | AlgCrv | 12.07 | 1.28 | 0.11 | 8/8 |
| 170 | biconj | conjQ | QuaCon | 3.38 | 0.57 | 0.17 | 8/8 |
| 91 | conj | conjQ | QuaCon | 1.41 | 0.35 | 0.25 | 8/8 |
| 98 | conj | conjQ | QuaCon | 1.09 | 0.36 | 0.33 | 8/8 |
| 35 | conj | conjQ | QuaCon | 0.97 | 0.31 | 0.32 | 8/8 |
| 80 | conj | conjQ | QuaCon | 0.43 | 0.12 | 0.28 | 8/8 |
| 84 | conj | conjQ | QuaCon | 0.43 | 0.11 | 0.25 | 8/8 |

Totals over the 200 fixtures both engines finished (best times): MATLAB 1126 s, Python 89 s.

Spread worst/best over repetitions (fixtures above 1 ms): MATLAB median 1.24 max 15.66; Python median 1.07 max 2.16.

First calls (s, pass 1 / pass 2): Example 2 MATLAB 566 / 570, Python 26.8 / 26.9; kink MATLAB 416 / 413,
Python 43.6 / 41.8; min-subdivision MATLAB 73 / 73, Python 10.9 / 10.8; 177 MATLAB 36.4 / 35.0, Python
2.9 / 2.9.

**Reading.**
- **Erratum Example 2 (the EnvelopeMin): 27 s vs MATLAB 566 s, 21x** (45 s in the previous section).
- The changes are shared code, so the AlgCrv fixtures gained a little too (kink 45 -> 42 s).
- **Total over all 200: MATLAB 1126 s, Python 89 s** (12.7x). Python's own path: 939 s (no
  accelerators) -> 495 -> 372 (conjQ) -> 113 (AlgCrv) -> 89 s (EnvelopeMin).

## Cross-check against convexdb 1.24.0

The external-oracle pass for gap G3 (outline section 6): every 2-D PLQ entry the
engines accept, compared against the registry's stored `f_star` / `co_f` at the
registry's own test points. A QuaCon result (Python or Rust) is evaluated from its
EXACT stored data at 512-bit precision against the registry value (exact sympy,
rounded once to the same precision), demanded to relative 1e-60 on an exact test
point and to the point's own precision on a decimal one (the registry's
"near_degeneracy" points, where adjacent faces differ by ~1e-31). Any non-QuaCon
result (AlgCrv, EnvelopeMin) is on the 1e-6 double protocol (the engine's own
documented evaluation). An "open" entry has no stored `co_f` and is sanity-checked,
not graded. Registry: the sibling `convexdb` checkout (version 1.24.0),
`export/convexdb.json`; read by relative folder, no URL. Per-entry detail:
`bench/convexdb_cross.json`; script `bench/cross_convexdb.py`.

| | conj | biconj |
|---|---|---|
| Python | agree 21 · disagree 1 | agree 19 · refuse 2 · disagree 1 |
| Rust | agree 21 · disagree 1 | agree 19 · refuse 2 · disagree 1 |

2-D entries in the registry: 34. Accepted by the engines: 22. Not PLQ / not
representable (expected refusals, registry content): 12.

| entry | parse | py conj | py biconj | rs conj | rs biconj |
|---|---|---|---|---|---|
| benoist_4_1 | not PLQ / not representable: piece value is n... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| bilinear_elliptic_cell | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| bilinear_half_disc | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| bilinear_hyperbola_branch | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| bilinear_hyperbolic_cell | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| bilinear_one_convex_edge_plus_linear | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| bilinear_one_convex_edge_rational | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| bilinear_parabolic_cell | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| bilinear_parabolic_lens | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| bilinear_unit_disc | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| bilinear_zero_convex_edges | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| disc_indicator_2d | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| gaussian_bump_2d | not PLQ / not representable: piece value is n... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| general_indefinite_rotation | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| karmarkar_bilinear_sqrt2 | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| karmarkar_erratum_circle | ok (2d, 2 faces, 5 edges, 4 vertices) | agree | agree | agree | agree |
| karmarkar_erratum_hyperbola | ok (2d, 3 faces, 7 edges, 5 vertices) | agree | agree | agree | agree |
| karmarkar_erratum_unbounded | ok (2d, 2 faces, 3 edges, 4 vertices) | agree | agree | agree | agree |
| lee_abs_unit_circle | not PLQ / not representable: irrational or no... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| lee_indefinite_triangle | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| locatelli_3_1 | not PLQ / not representable: piece value is n... | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol | refuse — input not representable by QuaPol |
| multi_face_bilinear_square | ok (2d, 1 faces, 4 edges, 4 vertices) | agree | agree | agree | agree |
| negative_bilinear_rotation | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| nonconvex_domain_indicator_2d | ok (2d, 2 faces, 8 edges, 8 vertices) | agree | agree | agree | agree |
| norm1_2d | ok (2d, 4 faces, 4 edges, 5 vertices) | agree | agree | agree | agree |
| plq_fan_elliptic_edge | ok (2d, 3 faces, 7 edges, 5 vertices) | agree | refuse — PLQ:biconjQ:convexPieceCoupling | agree | refuse — rust: PLQ:biconjQ:convexPieceCoupling |
| plq_fan_s4_vertex | ok (2d, 5 faces, 11 edges, 7 vertices) | agree | refuse — PLQ:biconjQ:convexPieceCoupling | agree | refuse — rust: PLQ:biconjQ:convexPieceCoupling |
| quad_norm2_half_2d | ok (2d, 1 faces, 0 edges, 0 vertices) | agree | agree | agree | agree |
| quad_nsd_triangle | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| quad_psd_triangle | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |
| segment_indicator_2d | ok (chain, 1 faces, 1 edges, 2 vertices) | agree | agree | agree | agree |
| separable_bump_quadratic_2d | ok (2d, 3 faces, 4 edges, 6 vertices) | disagree — off_lattice: engine +inf vs registry 0.005142421356237309... | disagree — off_lattice: engine +inf vs registry 0.005142421356237309... | disagree — off_lattice: rust +inf vs registry 0.00514242135623730950... | disagree — off_lattice: rust +inf vs registry 0.00514242135623730950... |
| separable_multiwell_abs_2d | ok (2d, 12 faces, 16 edges, 17 vertices) | agree | agree | agree | agree |
| three_convex_edges_split | ok (2d, 1 faces, 3 edges, 3 vertices) | agree | agree | agree | agree |

_Recorded 2026-11-20 20:12; shared machine, no timing conclusions._

## Re-measurement after the review fixes #9–#198 (2026-11-27)

The committed numbers above (last section, "After the EnvelopeMin speed-up": Python 89 s)
predate the review fixes (#91–#198). This re-runs the **same 200 fixtures** (`fixtures.json`,
unchanged) on current main, on the shared machine (Frances, 64 cores), with a **stricter
protocol than the committed runs**: the **minimum of 5 repetitions** per fixture (the committed
runs were best-of-2 passes, and a *single* run on every fixture whose first call took over 20 s),
each **repetition discarded if the 1-min load average exceeded 8** at either end of it (start
gate: load < 4), and the Python-only memos emptied before every timed call exactly as before
(`remeasure.py`; the driver is committed for reproducibility). 1-min load average during the run
was 0.7–4.0 (a `llama-server` held ~1 core at times; recorded, not a conclusion; no rep was
discarded). Environment: **CPython 3.13.18, numpy 2.5.5, numba 0.68.1, python-flint 0.9.0** —
both optional accelerators enabled, as in the committed runs (the committed runs used CPython
3.10.12 / numpy 2.2.6 / numba 0.62.1). Raw: `run6/remeasure_python.jsonl`. 200/200 answered, 0 errors.

**Result: the exact engine is now ~4x slower, and the cause is the review fixes, not the machine
or the Python version.** Old vs new per bucket (best time per fixture, summed; same 200 fixtures):

| bucket | call | result | n | old (s) | new (s) | change |
|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 6.484 | 13.781 | +113% |
| fast | biconjQ | QuaCon | 41 | 0.083 | 0.067 | −19% |
| fast | conjQ | QuaCon | 140 | 2.753 | 15.015 | +445% |
| slow | biconjQ | AlgCrv | 2 | 52.368 | 155.714 | +197% |
| slow | biconjQ | EnvelopeMin | 1 | 26.798 | 176.522 | +559% |
| slow | conjQ | QuaCon | 11 | 0.020 | 0.017 | −14% |
| **all 200** | | | 200 | **88.5** | **361.1** | **+308%** |

Slowest fixtures (old → new, s): 191 EnvelopeMin 26.8 → 176.5 (7.0×); 196 kink 41.8 → 141.0
(3.4×); 200 min-subdivision 10.5 → 14.7 (1.4×); 177 2.75 → 8.70 (3.2×); 170 0.58 → 5.85 (10.2×);
91 0.35 → 3.39 (9.7×); 80 0.12 → 1.27 (10.4×); 84 0.11 → 0.82 (7.4×). (min of 5, spreads 1.0–1.2,
no discarded reps.)

**Why — verified, not inferred.** The code at the last speed-up commit (`1ec840e`, which produced
the 89 s above), run in **this same environment with the same fixtures**, gives 80 = 0.18 s,
177 = 2.44 s, 191 = 22.6 s. Current main gives 80 = 1.18 s, 177 = 8.67 s, 191 = 176.5 s. So the
slowdown is the code, not CPython 3.13 / numpy 2.5.5 / numba 0.68.1 (A/B on fixtures 80/177/191,
worktree of `1ec840e`). A cProfile of fixture 80 (a one-piece conjQ) puts the time in
`cellHasInterior` → `_cadInterior` → `_cadPoint` → `_samples` → `_evalExact` (~40,000 exact
evaluations on a trivial conjQ). That is review finding **#2** ("cellHasInterior's CAD fallback is
now exact and complete") together with **#198** ("…exact cell value in BigInteger past 2^53"): the
fast probe-based CAD fallback was replaced by a complete exact one, and `cellHasInterior` sits in
the `assembleQuaConCells` path of **every** conjQ/biconjQ, so the slowdown is uniform across the
corpus (the rational QuaCon fixtures up 3–10×, the algebraic ones up 3–7×).

**Impact on the manuscript (measurement-only task — not edited here).** Table `tab:speed` quotes
Python at 88.5 s / 12.7× over MATLAB. With the new numbers (Python 361 s vs the re-measured MATLAB
1395 s, below), Python is now **~3.9× faster than MATLAB, not 12.7×**. The "Python and Rust are
magnitudes faster than MATLAB" performance claim no longer holds at the committed level. Every
cell that moved by more than 20% is listed in `TODO.md` #103(c).

**MATLAB reference, re-measured the same day (2026-11-27).** `bench_matlab.m` (the committed
protocol: first call + 3 reps unless the first took over 20 s; the slow fixtures are single-run
both here and in the committed 1126 s, so this is like-for-like for the total). Same 200 fixtures,
0 errors. Raw: `run6/matlab_remeasure.jsonl`.

| bucket | call | result | n | old (s) | new (s) | change |
|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 64.439 | 52.135 | −19% |
| fast | biconjQ | QuaCon | 41 | 0.134 | 0.133 | −1% |
| fast | conjQ | QuaCon | 140 | 9.898 | 38.455 | +289% |
| slow | biconjQ | AlgCrv | 2 | 485.508 | 661.439 | +36% |
| slow | biconjQ | EnvelopeMin | 1 | 566.117 | 643.135 | +14% |
| slow | conjQ | QuaCon | 11 | 0.028 | 0.028 | +1% |
| **all 200** | | | 200 | **1126** | **1395** | **+24%** |

MATLAB's rational `conjQ` path (the `cellHasInterior` change) is up the most (+289%; 170: 3.4 →
32.3 s, 80: 0.43 → 2.25 s), but its algebraic path barely moved (191: 566 → 643 s, 1.14×; 196:
413 → 593 s, 1.44×) — the exact-CAD fix hit the Python/Rust ports harder than the MATLAB
reference.

**New headline (paper Table `tab:speed`), old → new:**

| engine | old (s) | new (s) | old "vs MATLAB" | new "vs MATLAB" |
|---|---|---|---|---|
| MATLAB R2024a | 1126 | 1395 | 1× | 1× |
| Python (numba + FLINT) | 88.5 | 361.1 | 12.7× | **3.9×** |
| Rust, 1 thread | 15.7 | 115.0 | 72× | **12×** |
| Rust, 32 threads | 2.22 | 11.48 | ~500× | **~121×** |

So all four rows of the committed table move by more than 20%, and the "Python/Rust are
magnitudes faster than MATLAB" ranking is materially weakened (Rust 32-thread stays the fastest
by far). Rust per-cell detail is in `rust/bench/RESULTS.md` (same date).


## Re-measurement after the Newton polish #235 (2026-12-02/03)

#236 (2026-11-27, section above) was measured before #235 (Newton polish of the selected quartic
root, all three engines) was merged. This re-runs the same 200 fixtures on current main with the
same drivers (`remeasure.py`; `bench_matlab_remeasure.m`, the MATLAB analogue added now so MATLAB
also gets a **minimum of 5 repetitions on every fixture** -- the 2026-11-27 MATLAB figure was the
committed `bench_matlab.m` protocol, first call + 3 reps, but ONE run on the five fixtures above
20 s). Protocol as before: min of 5 valid repetitions, a repetition discarded if the 1-min load
average exceeded 8 at either end (start gate: load < 4 or 00:00-08:00), Python-only memos emptied
before each timed call. **Machine shared** (Frances; other sessions' `llama-server` and
agent processes were running throughout), so read the ratios, not the absolute seconds. Per-rep
load (1-min) at the two ends of the accepted reps: Python 1.7-5.6, MATLAB 1.0-7.8 (2 reps
discarded), Rust 1-thread 3.3-5.9, Rust 32-thread 1.9-7.7 (a 32-thread call lifts its own 1-min
average, so `remeasure_rust.py` now waits for load < 4 before each repetition). Fixtures 191-200
of the Rust 32-thread sweep and fixture 200 of the Python sweep were re-run after repetitions
were discarded for load spikes (the first attempts are not used). 200/200 answered, 0 errors,
all four engines. Raw: `run7/python_final.jsonl`, `run7/matlab_remeasure5.jsonl` (plus
`run7/matlab_remeasure.jsonl`, the committed-protocol MATLAB run of the same day: 1538 s, its
slow fixtures single runs); the tables are produced by `run7/summarize.py`.

**Result: Python, Rust 1-thread and Rust 32-thread are unchanged by #235 within the noise
(+2%, +12%, +56% -- the Rust 32-thread total is dominated by 191/196/200, and its sub-ms
fixtures are dominated by thread start-up; see `rust/bench/RESULTS.md`).** The earlier ~4x
slowdown (review fixes #2/#198) remains; #235 did not add to it. MATLAB's total is *lower*
(1395 -> 1139 s, -18%), but only because the 11-27 figure used single runs on the five heavy
fixtures and this one the min of 5 (same-protocol comparison: 1538 s with the old protocol,
+10%). Old = 2026-11-27, new = now, best time per fixture summed:

**Python**

| bucket | call | result | n | old (s) | new (s) | change |
|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 13.781 | 13.956 | +1% |
| fast | biconjQ | QuaCon | 41 | 0.067 | 0.066 | +0% |
| fast | conjQ | QuaCon | 140 | 15.015 | 15.400 | +2% |
| slow | biconjQ | AlgCrv | 2 | 155.714 | 157.550 | +1% |
| slow | biconjQ | EnvelopeMin | 1 | 176.522 | 181.355 | +2% |
| slow | conjQ | QuaCon | 11 | 0.017 | 0.019 | +11% |
| **all** | | | 200 | **361.116** | **368.346** | **+2%** |

**MATLAB** (new = min of 5; old = the 2026-11-27 first+3 reps / single-run figure)

| bucket | call | result | n | old (s) | new (s) | change |
|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 52.135 | 38.466 | -26% |
| fast | biconjQ | QuaCon | 41 | 0.133 | 0.136 | +1% |
| fast | conjQ | QuaCon | 140 | 38.455 | 33.576 | -12% |
| slow | biconjQ | AlgCrv | 2 | 661.439 | 499.401 | -24% |
| slow | biconjQ | EnvelopeMin | 1 | 643.135 | 567.319 | -11% |
| slow | conjQ | QuaCon | 11 | 0.028 | 0.029 | +1% |
| **all** | | | 200 | **1395.326** | **1138.927** | **-18%** |

Slowest fixtures, old -> new (s), Python: 191 176.5 -> 181.4; 196 141.0 -> 142.7; 200 14.7 -> 14.9;
177 8.70 -> 8.80; 170 5.85 -> 6.08. MATLAB: 191 643 -> 567; 196 593 -> 449; 200 68.7 -> 50.8;
177 38.1 -> 24.7; 170 32.3 -> 27.3. Within-fixture spread (worst/best, fixtures above 1 ms):
Python median 1.08, MATLAB median 1.49.

**Headline (paper Table `tab:speed`), 2026-11-27 -> now:**

| engine | 11-27 (s) | now (s) | 11-27 "vs MATLAB" | now "vs MATLAB" |
|---|---|---|---|---|
| MATLAB R2024a | 1395 | 1139 | 1x | 1x |
| Python (numba + FLINT) | 361.1 | 368.3 | 3.9x | **3.1x** |
| Rust, 1 thread | 115.0 | 128.9 | 12x | **8.8x** |
| Rust, 32 threads | 11.48 | 17.91 | ~121x | **~64x** |

(Before the review fixes, 2026-11-13: 1126 / 88.5 / 15.7 / 2.22 s, 12.7x / 72x / ~500x.) The
speedups over MATLAB fall mostly because MATLAB is measured by the min of 5 now; the engines
themselves moved by +2% to +56%.
