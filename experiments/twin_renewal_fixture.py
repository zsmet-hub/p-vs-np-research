from collections import Counter
from itertools import combinations, product

edges = [(1 << i) | (1 << j) for i, j in combinations(range(4), 2)]

def output(s, cols):
    result = 0
    for e, v in zip(edges, cols):
        if s & e == e:
            result ^= v
    return result

for flags in range(4):
    hist = Counter()
    for c, d, a0, a1, *extra in product(range(1, 7), repeat=4+flags.bit_count()):
        a, fresh = (a0, a1), iter(extra)
        b = tuple(next(fresh) if flags >> i & 1 else a[i] for i in range(2))
        cols = (c, *a, *b, d)
        roots = {s for s in range(16) if s.bit_count() >= 2 and output(s, cols) == 0}
        lifted = set()
        singles = doubles = small = 0
        for S in range(4):
            q = d if S == 3 else 0
            u = (a[0] if S & 1 else 0) ^ (a[1] if S & 2 else 0)
            v = (b[0] if S & 1 else 0) ^ (b[1] if S & 2 else 0)
            hits = {i for i, f in enumerate((q, q^u, q^v, q^u^v^c))
                    if f == 0 and ((S << 2) | i).bit_count() >= 2}
            lifted.update((S << 2) | i for i in hits)
            if S.bit_count() < 2:
                small += len(hits)
            elif not (flags & S) and 1 in hits:
                assert 2 in hits
                doubles += 1
                singles += len(hits) - 2
            else:
                singles += len(hits)
        assert roots == lifted and len(roots) == singles + 2*doubles + small
        assert small == sum((flags >> i & 1) and c == a[i] ^ b[i]
                            for i in range(2))
        hist[len(roots)] += 1
    print(flags, dict(sorted(hist.items())))
