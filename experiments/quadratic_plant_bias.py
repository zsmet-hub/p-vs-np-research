"""Exact exhaustive plant-vs-tilt control, one random quadratic in F2^4."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
from time import perf_counter

def run():
    t = perf_counter()
    n = 4
    N = 1 << n
    xs = range(N)
    mons = [0] + [1 << i for i in range(n)] + [
        (1 << i) | (1 << j) for i, j in combinations(range(n), 2)]
    evals = [sum(1 << x for x in xs if x & s == s) for s in mons]
    flats = set()
    for points in combinations(xs, 8):
        base = points[0]
        shifted = {x ^ base for x in points}
        if all(a ^ b in shifted for a in shifted for b in shifted):
            flats.add(sum(1 << x for x in points))
    assert len(flats) == 30
    hist = Counter()
    all_masks = [0]
    for e in evals:
        all_masks += [z ^ e for z in all_masks]
    assert len(set(all_masks)) == len(all_masks)
    for p in all_masks:
        z = ((1 << N) - 1) ^ p
        hist[z.bit_count(), sum(z & f == f for f in flats)] += 1
    base = len(all_masks)
    m = 1
    for k in range(1, 9):
        M = comb(N, k)
        A = len(flats) if k == 8 else 0
        normalizer = F((M - A) + A * (1 << m), 1 << (m * k))
        tv = F(0)
        total_plant = total_tilt = F(0)
        for (x, f), freq in hist.items():
            flat = f if k == 8 else 0
            raw = comb(x, k)
            dp = F(((raw - flat) << (m * k)) + (
                flat << (m * (k - 1))), M)
            dt = F(raw, 1) / normalizer
            total_plant += freq * dp / base
            total_tilt += freq * dt / base
            tv += freq * abs(dp - dt) / (2 * base)
        p = F(A, M)
        q = p * (1 << m) / (1 + p * ((1 << m) - 1))
        assert total_plant == total_tilt == 1
        assert 0 <= tv <= q - p
        if k == 8:
            assert 0 < tv < q - p   # Witness type loss is strict here.
            print(f"k=8: marginal TV={tv}; joint TV={q-p}")
    sat = base - hist[0, 0]
    tv = sum(F(freq, 2*base)*abs(F(x, 8)-F(base, sat))
             for (x,_), freq in hist.items() if x)
    assert tv > 0
    print(f"k=1 vs SAT-conditioned: TV={tv}; "
          f"{base} polynomials, {len(hist)} histogram cells, "
          f"{perf_counter()-t:.4f} s")

if __name__ == '__main__':
    run()
