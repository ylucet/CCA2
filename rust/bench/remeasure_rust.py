#!/usr/bin/env python3
"""Re-measure the 200-fixture bench (TODO #103(c)) with the discipline of
python/bench/remeasure.py, driving the committed Rust `bench` binary
(rust/src/bin/bench.rs) ONE REPEAT AT A TIME:

  * the recorded time per fixture is the MINIMUM of `reps` (default 5)
    VALID repetitions, every fixture -- including the slow ones (the
    committed bench.rs runs a fixture whose first call took over slowCap
    seconds only once);
  * each REPEAT is discarded if the 1-min load average (first number of
    /proc/loadavg, what `uptime` reports) exceeded `discLoad` (default 8)
    at either end of it (checked before and after the timed call);
  * the load at both ends of every kept repeat is recorded.

Each repeat is one subprocess of the committed binary with `reps`=0 and a
large slowCap, so exactly ONE timed call runs per repeat (the binary's own
warm-up calls are outside the timed region; `cold_rust_only_memos` runs
before every timed call inside the binary, as in the committed protocol).
Nothing is changed about what is measured (same build, same call, same
fixtures); only WHEN we accept a repeat and how many we keep.

The thread configuration is set in the environment BEFORE calling this
script: CCA2_PAR=0 for the 1-thread (serial) engine, or CCA2_THREADS=32
for the 32-thread engine (bench.rs's own defaults are NOT single-thread).

    python3 remeasure_rust.py <fixtures.json> <out.jsonl> [reps] [discLoad]
"""
import json
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))          # rust/bench
ROOT = os.path.abspath(os.path.join(HERE, '..'))           # rust/
BENCH = os.path.join(ROOT, 'target', 'release', 'bench')


def load1():
    """The 1-min load average, the first number of /proc/loadavg (what `uptime` reports)."""
    with open('/proc/loadavg') as fh:
        return float(fh.read().split()[0])


def main(fixFile, outFile, reps=5, discLoad=8.0, maxAttempts=12):
    F = json.load(open(fixFile))
    tmp = outFile + '.tmp1'
    with open(outFile, 'w') as fh:
        for x in F:
            times, loads, err = [], [], ''
            attempts = 0
            while len(times) < reps and attempts < maxAttempts and not err:
                attempts += 1
                # start gate: wait (up to 10 min) for the 1-min load to fall below 4 -- a
                # 32-thread call lifts its own 1-min average, so the next rep must cool down
                for _ in range(60):
                    if load1() < 4.0:
                        break
                    time.sleep(10)
                ls = load1()
                env = dict(os.environ, CCA2_BENCH_IDS=str(x['id']))
                r = subprocess.run([BENCH, fixFile, tmp, '0', '1e9'],
                                   env=env, capture_output=True, text=True)
                le = load1()
                if r.returncode != 0:
                    err = (r.stderr or r.stdout).strip()[-200:]
                    break
                rec = json.load(open(tmp))
                if rec.get('err'):
                    err = rec['err']
                    break
                if max(ls, le) > discLoad:      # load rose above the cap: discard this repeat
                    continue
                times.append(rec['best'])
                loads.append([ls, le])
            os.remove(tmp) if os.path.exists(tmp) else None
            rec = {'id': x['id'], 'fn': x['fn'], 'bucket': x['bucket'], 'kind': x['kind'],
                   'src': x.get('src', ''), 'err': err, 'n_valid': len(times), 'attempts': attempts,
                   'best': min(times) if times else -1.0, 'worst': max(times) if times else -1.0,
                   'spread': (max(times) / min(times)) if times else None,
                   'reps': times, 'reps_load': loads}
            fh.write(json.dumps(rec) + '\n')
            fh.flush()
            print('%4d %-8s %-11s best %9.4f spread %-7s n=%d/%d %s' % (
                x['id'], x['fn'], x['kind'], rec['best'],
                ('%.2f' % rec['spread']) if rec['spread'] else '-', rec['n_valid'], rec['attempts'], err),
                flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    main(a[0], a[1], reps=int(a[2]) if len(a) > 2 else 5,
         discLoad=float(a[3]) if len(a) > 3 else 8.0)
