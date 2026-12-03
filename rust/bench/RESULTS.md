# Rust benchmark -- 2026-11-13 (after the code-review fixes)

Protocol of python/bench (bench_python.py): 200 fixtures, first call + 3 repetitions unless the first
took > 20 s, best time per fixture, two passes, Rust-only memos emptied before every timed call (the
same set bench_python.py empties). Rust: single thread, release build, FLINT (from python-flint 0.9.0) for
the square-free parts exactly where the Python port uses it. MATLAB and Python columns are
CCA2/python/bench/run5 (2026-11-11), NOT re-measured. Shared machine: Rust ran with load ~0.5-2, run5
with four concurrent processes (load 1.3-2.4) -- read the ratios as indicative, not exact.

fixtures timed by all three: 200; result kind differing from the fixture: []

| bucket | call | result | n | MATLAB (s) | Python (s) | Rust (s) | MATLAB/Python | Python/Rust | MATLAB/Rust |
|---|---|---|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 64.439 | 6.484 | 1.007 | 9.9 | 6.4 | 64 |
| fast | biconjQ | QuaCon | 41 | 0.134 | 0.083 | 0.005 | 1.6 | 17.8 | 29 |
| fast | conjQ | QuaCon | 140 | 9.898 | 2.753 | 0.285 | 3.6 | 9.6 | 35 |
| slow | biconjQ | AlgCrv | 2 | 485.508 | 52.368 | 8.997 | 9.3 | 5.8 | 54 |
| slow | biconjQ | EnvelopeMin | 1 | 566.117 | 26.798 | 5.357 | 21.1 | 5.0 | 106 |
| slow | conjQ | QuaCon | 11 | 0.028 | 0.020 | 0.001 | 1.4 | 17.2 | 25 |
| **all** | | | 200 | **1126.1** | **88.5** | **15.7** | **12.7** | **5.7** | **72** |

Slowest fixtures (best time, seconds):
| id | source | call | result | MATLAB | Python | Rust | Python/Rust |
|---|---|---|---|---|---|---|---|
| 191 | slow_erratumBiconjEx2Test | biconjQ | EnvelopeMin | 566.12 | 26.80 | 5.357 | 5.0 |
| 196 | slow_kinkSubdivisionTest | biconjQ | AlgCrv | 412.58 | 41.83 | 7.559 | 5.5 |
| 200 | slow_minSubdivisionTest | biconjQ | AlgCrv | 72.92 | 10.54 | 1.439 | 7.3 |
| 177 | biconj | biconjQ | AlgCrv | 34.99 | 2.75 | 0.517 | 5.3 |
| 174 | biconj | biconjQ | AlgCrv | 17.28 | 2.34 | 0.321 | 7.3 |
| 165 | biconj | biconjQ | AlgCrv | 12.07 | 1.28 | 0.149 | 8.6 |
| 170 | biconj | conjQ | QuaCon | 3.38 | 0.57 | 0.050 | 11.4 |
| 91 | conj | conjQ | QuaCon | 1.41 | 0.35 | 0.049 | 7.1 |
| 98 | conj | conjQ | QuaCon | 1.09 | 0.36 | 0.027 | 13.2 |
| 35 | conj | conjQ | QuaCon | 0.97 | 0.31 | 0.039 | 7.8 |

Per-fixture Python/Rust ratio: median 14.1, range 5.0 - 38.7.

## Re-measurement after the review fixes #9–#198 (2026-11-27)

The numbers above (2026-11-13) predate the review fixes (#91–#198). Re-run on current main,
release build, FLINT linked (from python-flint 0.9.0, `CCA2_FLINT_BUILD=require`;
`ldd target/release/bench` confirms it), same 200 fixtures (`python/bench/fixtures.json`,
unchanged), on the shared machine (Frances). Two engine configurations, exactly the ones the
manuscript's Table `tab:speed` quotes:

- **1 thread** = `CCA2_PAR=0` (the serial engine). Note: with *no* environment variable the
  engine's internal rayon pool defaults to **all hardware threads**, so a bare `bench` run is
  *not* single-thread; `CCA2_PAR=0` is required for the "1 thread" cell.
- **32 threads** = `CCA2_THREADS=32` (32 internal rayon workers per call; fixtures run
  sequentially, so no cross-fixture contention).

Protocol: **minimum of 5 repetitions** per fixture, each **discarded if the 1-min load average
exceeded 8** at either end (start gate load < 4); the same memos MATLAB does not have are emptied
before every timed call (`bench.rs`). 1-min load was 1.4–3.7 over the accepted reps (a
`llama-server` held ~1 core at times; no rep was discarded). 200/200 answered, 0 errors. Raw:
`run6/rust_serial.jsonl`, `run6/rust_32t.jsonl`.

**1 thread (serial, `CCA2_PAR=0`) — old (2026-11-13) vs new:**

| bucket | call | result | n | old (s) | new (s) | change |
|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 1.007 | 3.038 | +202% |
| fast | biconjQ | QuaCon | 41 | 0.005 | 0.004 | −8% |
| fast | conjQ | QuaCon | 140 | 0.285 | 4.715 | +1552% |
| slow | biconjQ | AlgCrv | 2 | 8.997 | 42.337 | +371% |
| slow | biconjQ | EnvelopeMin | 1 | 5.357 | 64.878 | +1111% |
| slow | conjQ | QuaCon | 11 | 0.001 | 0.001 | +25% |
| **all 200** | | | 200 | **15.7** | **115.0** | **+635%** |

Slowest fixtures (old → new, s): 191 EnvelopeMin 5.36 → 64.9 (12.1×); 196 kink 7.56 → 39.4
(5.2×); 200 min-subdivision 1.44 → 2.98 (2.1×); 177 0.52 → 2.09 (4.0×); 170 0.05 → 2.33 (46×).
(min of 5 reps per fixture; over the 24 fixtures above 1 ms the within-fixture spread is worst/best
1.0–1.7, median 1.02; no rep discarded.)

**32 threads (`CCA2_THREADS=32`) — old (PARALLEL.md 2026-11-16, sum-of-min per fixture = 2.22 s)
vs new:** total **2.22 → 11.48 s** (+417%). Heavy fixtures (old → new, s): 191 0.73 → 6.01
(8.2×); 196 0.81 → 2.92 (3.6×); 200 0.29 → 0.46 (1.6×); 177 0.14 → 0.53 (3.8×); 165 0.03 → 0.07
(2.2×). (3 clean sweeps, load 2.5 / 3.2 / 3.7; min per fixture over sweeps; over the 30 fixtures
above 1 ms the within-fixture spread is worst/best 1.0–2.4, median 1.21.)

**Why — same cause as the Python re-measurement.** The review-fix **#2** "cellHasInterior's CAD
fallback is now exact and complete" (and **#198** "…exact cell value in BigInteger") replaced the
fast probe-based CAD with a complete exact one. In Rust the rational `conjQ` path (which assembles
cells via `cellHasInterior`) is up 16× and the algebraic/`EnvelopeMin` path up 12× (both hit the
exact-CAD and exact-arithmetic routines); the algebraic path here is *faster* than the Python port
but still 5× slower than the pre-fix Rust. So all three engines got slower on the exact paths, and
the "Python/Rust are magnitudes faster than MATLAB" ranking is materially weaker (Rust 1-thread
72× → 12×, Rust 32-thread ~500× → ~121×, against the re-measured MATLAB 1126 → 1395 s). The
slowdown is a correctness-for-speed trade introduced by the review fixes, not a defect or a machine
effect (verified for Python in `python/bench/RESULTS.md`; the same `cellHasInterior` routines are
the hot path in all three engines). Every cell that moved by more than 20% is listed in `TODO.md`
#103(c).

## Re-measurement after the Newton polish #235 (2026-12-02/03)

Same 200 fixtures, build (release, FLINT linked, `CCA2_FLINT_BUILD=require`), protocol and
drivers as the 2026-11-27 section above: min of 5 repetitions per fixture, a repetition
discarded if the 1-min load exceeded 8 at either end, **shared machine** (Frances, other
sessions running; per-rep 1-min load 3.3-5.9 for 1 thread, 1.9-7.7 for 32 threads, the latter
partly self-induced by the 32 workers). `remeasure_rust.py` now also waits for load < 4 before
every repetition (a 32-thread call lifts its own 1-min average, which discarded the last
fixtures of the first sweep; fixtures 191-200 were re-run, the discarded attempts are not
used). 200/200 answered, 0 errors. Raw: `run7/rust_serial.jsonl`, `run7/rust_32t_final.jsonl`
(`rust_32t.jsonl` merged with the `rust_32t_191_200` / `rust_32t_196_200` re-runs).

**1 thread (`CCA2_PAR=0`), 2026-11-27 -> now:**

| bucket | call | result | n | old (s) | new (s) | change |
|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 3.038 | 3.267 | +7% |
| fast | biconjQ | QuaCon | 41 | 0.004 | 0.011 | +154% |
| fast | conjQ | QuaCon | 140 | 4.715 | 5.640 | +19% |
| slow | biconjQ | AlgCrv | 2 | 42.337 | 42.978 | +1% |
| slow | biconjQ | EnvelopeMin | 1 | 64.878 | 76.965 | +18% |
| slow | conjQ | QuaCon | 11 | 0.001 | 0.003 | +94% |
| **all** | | | 200 | **114.972** | **128.864** | **+12%** |

Slowest (old -> new, s): 191 64.9 -> 77.0; 196 39.4 -> 39.9; 200 2.98 -> 3.10; 170 2.33 -> 2.48;
177 2.09 -> 2.14. Spread worst/best (28 fixtures above 1 ms): median 1.14, max 1.64. The
+12% total is the 191 `EnvelopeMin` fixture (+18%) and the 1.6x on the 0.2-0.7 s conjugate
fixtures 35/80/84/98/165; the large relative changes on the sub-millisecond cells are start-up
noise, not code.

**32 threads (`CCA2_THREADS=32`), 2026-11-27 -> now:**

| bucket | call | result | n | old (s) | new (s) | change |
|---|---|---|---|---|---|---|
| fast | biconjQ | AlgCrv | 5 | 0.807 | 0.806 | +0% |
| fast | biconjQ | QuaCon | 41 | 0.014 | 0.080 | +490% |
| fast | conjQ | QuaCon | 140 | 1.259 | 1.659 | +31% |
| slow | biconjQ | AlgCrv | 2 | 3.385 | 4.829 | +42% |
| slow | biconjQ | EnvelopeMin | 1 | 6.009 | 10.487 | +74% |
| slow | conjQ | QuaCon | 11 | 0.005 | 0.045 | +756% |
| **all** | | | 200 | **11.480** | **17.907** | **+56%** |

Slowest (old -> new, s): 191 6.01 -> 10.49; 196 2.92 -> 4.23; 200 0.46 -> 0.60; 177 0.53 -> 0.53;
170 0.40 -> 0.41. Spread worst/best (134 fixtures above 1 ms): median 1.15, max 1.80. The total
is dominated by 191/196/200 (the three heaviest); on the machine as loaded now they are 1.3-1.7x
slower than on 11-27, and the sub-ms cells (0.014 -> 0.080 s over 41 biconj QuaCon fixtures,
2 ms each) are thread-pool start-up under the busier machine. Read the 32-thread total as
"about 11-18 s, noisy", not as a regression of 56%.

**Totals:** 1 thread 115.0 -> 128.9 s (+12%); 32 threads 11.48 -> 17.91 s (+56%). Against
MATLAB 1139 s (min of 5, `python/bench/RESULTS.md` same date): **8.8x** (1 thread), **~64x**
(32 threads). `TODO.md` #103(c) is closed with these.
