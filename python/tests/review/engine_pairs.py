"""Engine-vs-engine disagreements, pairwise, over whatever records each engine has.

    python3 engine_pairs.py OUTDIR [--names D-]      (OUTDIR from run_engines.py / reviewDiffDriver.m)

compare_engines.py's cross_engine drops a fixture when ANY engine lacks its record; this counts each
pair of engines separately, so an unfinished MATLAB fixture does not hide the Python-Rust pair.
A point disagrees if |a - b| > 1e-9 max(1, |a|), or exactly one of them is infinite, or the two
refuse differently. Prints per pair and op: fixtures compared, fixtures with a disagreement,
disagreeing points (of all points compared)."""
import itertools
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_engines import load, fv  # noqa: E402


def pair_stats(recs, a, b, ids):
    out = {}
    for op in ('conj', 'biconj'):
        nfix = nbadfix = npts = nbad = nref = 0
        bad_ids = []
        for i in ids:
            ra, rb = recs[a].get((i, op)), recs[b].get((i, op))
            if ra is None or rb is None:
                continue
            nfix += 1
            ea, eb = ra.get('err'), rb.get('err')
            if ea or eb:
                if ea != eb:
                    nref += 1
                    nbadfix += 1
                    bad_ids.append(i)
                continue
            va = [fv(v) for v in ra['vals']]
            vb = [fv(v) for v in rb['vals']]
            nb = 0
            for x, y in zip(va, vb):
                if math.isnan(x) and math.isnan(y):
                    continue
                if math.isinf(x) or math.isinf(y):
                    nb += x != y
                elif not abs(x - y) <= 1e-9 * max(1.0, abs(x)):
                    nb += 1
            npts += len(va)
            nbad += nb
            if nb:
                nbadfix += 1
                bad_ids.append(i)
        out[op] = (nfix, nbadfix, nbad, npts, nref, bad_ids)
    return out


def main():
    outdir = sys.argv[1]
    fix = sys.argv[2] if len(sys.argv) > 2 else None
    recs = {e: load(outdir, e) for e in ('py', 'rs', 'ml')}
    recs = {e: r for e, r in recs.items() if r}
    ids = sorted({k[0] for r in recs.values() for k in r})
    if fix:
        keep = {x['id'] for x in json.load(open(fix))}
        ids = [i for i in ids if i in keep]
    for a, b in itertools.combinations(sorted(recs), 2):
        for op, (nfix, nbadfix, nbad, npts, nref, bad_ids) in pair_stats(recs, a, b, ids).items():
            print('%s-%s %-6s fixtures compared %3d, with a disagreement %2d (refusal differs in %d), '
                  'disagreeing points %d of %d  %s' % (a, b, op, nfix, nbadfix, nref, nbad, npts, bad_ids))


if __name__ == '__main__':
    main()
