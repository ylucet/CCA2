"""Summarize the 2026-12-02 re-measurement (run7) against 2026-11-27 (run6), per engine.

Prints markdown-ready tables: bucket totals (old vs new), slowest fixtures
(old -> new), totals, and the within-fixture spread statistics, so the
RESULTS.md addenda can be written from these numbers verbatim.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))          # python/bench/run7
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))     # CCA2

F = {x['id']: x for x in json.load(open(os.path.join(ROOT, 'python/bench/fixtures.json')))}


def load(path):
    recs = {}
    for line in open(path):
        line = line.strip()
        if line:
            r = json.loads(line)
            recs[r['id']] = r
    return recs


def buckets(old, new):
    """Bucket (bucket, fn, kind) -> (n, old_sum, new_sum) of the per-fixture best times."""
    cells = {}
    for i, fx in F.items():
        key = (fx['bucket'], fx['fn'], fx['kind'])
        n, o, nw = cells.get(key, (0, 0.0, 0.0))
        if i in old and i in new and old[i].get('best', -1) > 0 and new[i].get('best', -1) > 0:
            cells[key] = (n + 1, o + old[i]['best'], nw + new[i]['best'])
    return cells


def pcells(cells, label):
    print(f'## {label}')
    print('| bucket | call | result | n | old (s) | new (s) | change |')
    print('|---|---|---|---|---|---|---|')
    tot_n = tot_o = tot_nw = 0
    for key in sorted(cells, key=lambda k: (k[0], k[1], k[2])):
        n, o, nw = cells[key]
        if n == 0:
            continue
        tot_n += n; tot_o += o; tot_nw += nw
        ch = 100.0 * (nw - o) / o if o else float('inf')
        print('| %s | %s | %s | %d | %.3f | %.3f | %+d%% |' % (key[0], key[1], key[2], n, o, nw, ch))
    ch = 100.0 * (tot_nw - tot_o) / tot_o if tot_o else float('inf')
    print('| **all** | | | %d | **%.3f** | **%.3f** | **%+.0f%%** |' % (tot_n, tot_o, tot_nw, ch))
    return tot_n, tot_o, tot_nw


def slow(old, new, label, top=12):
    print(f'## {label} -- slowest fixtures (old -> new, s)')
    rows = []
    for i in F:
        if i in old and i in new and old[i].get('best', -1) > 0 and new[i].get('best', -1) > 0:
            rows.append((new[i]['best'], i, old[i]['best'], new[i]['best'], new[i]['best'] / old[i]['best']))
    rows.sort(reverse=True)
    print('id | fn | kind | old | new | x')
    for t, i, o, nw, r in rows[:top]:
        print(f'{i} | {F[i]["fn"]} | {F[i]["kind"]} | {o:.3f} | {nw:.3f} | {r:.1f}')


def spread(new, label):
    """Within-fixture spread (worst/best) over fixtures above 1 ms, from reps if present."""
    sps = []
    for i, r in new.items():
        if r.get('best', -1) > 1e-3:
            if r.get('spread') is not None:
                sps.append(r['spread'])
            elif r.get('n', 0) > 1:
                sps.append(r['worst'] / r['best'])
    if not sps:
        print(f'## {label} -- spread: no data')
        return
    sps.sort()
    print(f'## {label} -- spread worst/best (fixtures above 1 ms): '
          f'min {sps[0]:.2f}, median {sps[len(sps)//2]:.2f}, max {sps[-1]:.2f} (n={len(sps)})')


def main():
    py6 = load(os.path.join(ROOT, 'python/bench/run6/remeasure_python.jsonl'))
    py7 = load(os.path.join(ROOT, 'python/bench/run7/python_final.jsonl'))
    ml6 = load(os.path.join(ROOT, 'python/bench/run6/matlab_remeasure.jsonl'))
    ml7 = load(os.path.join(ROOT, 'python/bench/run7/' + os.environ.get('ML7', 'matlab_remeasure5.jsonl')))
    rs6 = load(os.path.join(ROOT, 'rust/bench/run6/rust_serial.jsonl'))
    rs7 = load(os.path.join(ROOT, 'rust/bench/run7/rust_serial.jsonl'))
    r36 = load(os.path.join(ROOT, 'rust/bench/run6/rust_32t.jsonl'))
    r37 = load(os.path.join(ROOT, 'rust/bench/run7/rust_32t_final.jsonl'))

    for name, o, n in [('PYTHON', py6, py7), ('MATLAB', ml6, ml7),
                       ('RUST 1t', rs6, rs7), ('RUST 32t', r36, r37)]:
        cells = buckets(o, n)
        pcells(cells, name)
        slow(o, n, name)
        spread(n, name)
        errs = [i for i in n if n[i].get('err')]
        print(f'## {name} -- errors: {errs if errs else "none"}; fixtures answered: {sum(1 for i in n if not n[i].get("err"))}/200')
        # loads recorded (python run7)
        if 'reps_load' in n.get(1, {}):
            ls = [x for r in n.values() for pair in r.get('reps_load', []) for x in pair]
            print(f'## {name} -- per-rep load min {min(ls):.2f} max {max(ls):.2f} (n={len(ls)})')
        # discarded reps (python run7)
        disc = sum(r.get('attempts', 0) - r.get('n_valid', 0) for r in n.values())
        if disc:
            print(f'## {name} -- discarded reps: {disc}')
        print()


if __name__ == '__main__':
    main()
