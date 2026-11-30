"""Re-measure the 200-fixture bench (TODO #103(c)) with a load discipline.

Same protocol as bench_python.py (the one the paper's tables come from): same
fixtures, same call, the Python-only memos MATLAB does not have are emptied before every
timed call (so a repetition is not flattered by a warm cache), one process. Differences,
exactly what the task asks for:

  * only started when the 1-min load average is below 4 (or inside 00:00-08:00);
  * each REPEATION is discarded if the 1-min load average exceeds 8 at either end of it
    (checked before and after the timed call);
  * the recorded time per fixture is the MINIMUM of 5 valid repetitions, with the spread
    (max/min) and the load at both ends of every kept rep recorded alongside.

One JSON line per fixture. Nothing is changed about what is measured (same build, same
call, same fixtures); only WHEN we accept a repetition and how many we keep.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
import bench_python  # noqa: E402  build, coldPythonOnlyMemos
from cca2 import CCA2Error  # noqa: E402
from cca2 import biconj_q, conj_q  # noqa: E402
from cca2.qua_pol import QuaPol  # noqa: E402


def load1():
    """The 1-min load average, the first number of /proc/loadavg (what `uptime` reports)."""
    with open('/proc/loadavg') as fh:
        return float(fh.read().split()[0])


def main(fixFile, outFile, reps=5, discLoad=8.0, maxAttempts=12):
    F = json.load(open(fixFile))
    # warm the interpreter (JIT, import cost) on one cheap call that is not a fixture
    conj_q.conjQ(QuaPol([1, 0, 1, 0, 0, 0]))
    biconj_q.biconjQ(QuaPol([1, 0, 1, 0, 0, 0]))
    with open(outFile, 'w') as fh:
        for x in F:
            f = bench_python.build(x)
            if x['fn'] == 'conjQ':
                call = lambda: conj_q.conjQ(f)
            else:
                call = lambda: biconj_q.biconjQ(f)
            times, loads = [], []
            attempts = 0
            err = ''
            while len(times) < reps and attempts < maxAttempts:
                attempts += 1
                ls = load1()
                bench_python.coldPythonOnlyMemos()
                t0 = time.perf_counter()
                try:
                    call()
                    dt = time.perf_counter() - t0
                except CCA2Error as e:
                    err = e.identifier
                    break
                le = load1()
                if max(ls, le) > discLoad:      # load rose above the cap: discard this repetition
                    continue
                times.append(dt)
                loads.append([ls, le])
            best = min(times) if times else -1.0
            rec = {'id': x['id'], 'fn': x['fn'], 'bucket': x['bucket'], 'kind': x['kind'],
                   'src': x.get('src', ''), 'err': err, 'n_valid': len(times), 'attempts': attempts,
                   'best': best, 'worst': max(times) if times else -1.0,
                   'spread': (max(times) / min(times)) if times else None,
                   'reps': times, 'reps_load': loads}
            fh.write(json.dumps(rec) + '\n')
            fh.flush()
            print('%4d %-8s %-11s best %9.4f spread %-7s n=%d/%d %s' % (
                x['id'], x['fn'], x['kind'], best,
                ('%.2f' % rec['spread']) if rec['spread'] else '-', rec['n_valid'], rec['attempts'], err),
                flush=True)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], *(int(a) for a in sys.argv[3:4]))
