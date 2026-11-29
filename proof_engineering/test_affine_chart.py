"""Exhaustive tiny differential tests against explicit solution sets."""
import itertools as it
import json
import pathlib
from dataclasses import replace
import sys
from collections import Counter

from affine_chart import Chart, verify_chart

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "experiments"))
from affine_unsat_receipt import image_kernel


def apply(rows, x):
    # Independent tuple-style parity arithmetic.
    bits = [i for i in range(x.bit_length()) if (x >> i) % 2]
    return sum((sum((a >> i) % 2 for i in bits) % 2) << t
               for t, a in enumerate(rows))


def project(x, indexes):
    return sum(((x >> j) % 2) << i for i, j in enumerate(indexes))


def image(chart):
    ans = [chart.shift]
    for k in chart.kernel:
        ans += [x ^ k for x in ans]
    return ans


def all_charts(n, rows, actual):
    if not actual:
        return
    q = len(actual).bit_length() - 1
    r = n - q
    for p in it.combinations(range(n), r):
        f = [i for i in range(n) if i not in p]
        d = {project(x,f):x for x in actual}
        if len(d) != 1 << q:
            continue
        for j in it.combinations(range(len(rows)),r):
            m = tuple(project(rows[t], p) for t in j)
            inv = {apply(m, x):x for x in range(1 << r)}
            if len(inv) != 1 << r:
                continue
            h = tuple(sum(((inv[1 << t] >> u) % 2) << t for t in range(r))
                      for u in range(r))
            yield Chart(p, j, d[0], tuple(d[1 << i] ^ d[0] for i in range(q)), h)


def xor_mutations(chart, n):
    for i in range(n):
        yield replace(chart, shift=chart.shift ^ (1 << i))
    for j, k in enumerate(chart.kernel):
        for i in range(n):
            yield replace(chart, kernel=chart.kernel[:j] + (k ^ (1 << i),)
                          + chart.kernel[j+1:])
    for j, h in enumerate(chart.inverse_rows):
        for i in range(len(chart.pivot)):
            yield replace(chart, inverse_rows=chart.inverse_rows[:j] + (h ^ (1 << i),)
                          + chart.inverse_rows[j+1:])


def require(p, tag):
    if not p:
        raise AssertionError(tag)


def run():
    counts = Counter()
    for n, m in it.product(range(4), repeat=2):
        for rows in it.product(range(1 << n), repeat=m):
            buckets = [[] for _ in range(1 << m)]
            for x in range(1 << n):
                buckets[apply(rows, x)].append(x)
            for rhs, actual in enumerate(buckets):
                counts['systems'] += 1
                counts['consistent' if actual else 'inconsistent'] += 1
                cols = [sum(((a >> i) % 2) << t for t, a in enumerate(rows))
                        for i in range(n)]
                s, ks = image_kernel(cols, rhs)
                require((s is None) == (not actual), ('compiler consistency', rows, rhs))
                charts = list(all_charts(n, rows, actual))
                require(bool(charts) == bool(actual), ('existence', rows, rhs))
                if charts:
                    require(any(c.shift == s and c.kernel == tuple(ks) for c in charts),
                            ('compiler chart compatibility', rows, rhs))
                for chart in charts:
                    require(verify_chart(n, rows, rhs, chart), ('accept', rows, rhs, chart))
                    require(sorted(image(chart)) == actual, ('bijection', rows, rhs, chart))
                    counts['accepted_charts'] += 1
                    for bad in xor_mutations(chart, n):
                        require(not verify_chart(n, rows, rhs, bad), ('bit mutation', bad))
                        counts['rejected_single_bit_mutations'] += 1
                if not actual:
                    # Plausible zero-shift chart from the same homogeneous input.
                    fake = next(all_charts(n,rows,buckets[0]))
                    require(not verify_chart(n,rows,rhs,fake), ('inconsistent acceptance', fake))
                    counts['rejected_inconsistent_rhs_controls'] += 1
    c = Chart((0,1),(0,1),0,(4,),(1,2))
    require(verify_chart(3,(1,2),0,c), 'structure fixture')
    for bad in [replace(c,pivot=(0,0)), replace(c,selected_rows=(0,0)),
                replace(c,pivot=(True,0)),replace(c,selected_rows=(0,2)),
                replace(c,kernel=(True,)), replace(c,inverse_rows=(1,)),
                replace(c,inverse_rows=(1,4)), replace(c,pivot=(1,0)),
                replace(c,shift=-1), replace(c,kernel=(12,)), None]:
        require(not verify_chart(3,(1,2),0,bad), ('malformed', bad))
        counts['rejected_structure_controls'] += 1
    require(verify_chart(3,(1,2),0,replace(c,pivot=(1,0),inverse_rows=(2,1))),
            'valid noncanonical order')
    print(json.dumps(counts, sort_keys=True))


if __name__ == '__main__':
    run()
