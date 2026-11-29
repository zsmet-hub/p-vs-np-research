"""Independently compare the streaming solver with raw exhaustive Boolean evaluation."""
from itertools import combinations
from random import Random
from streaming_affine_fibers import count, CapExceeded

r = Random(104901)
n_test = 0
for n in range(4, 11):
    lin = [0, *(1 << i for i in range(n))]
    quad = [(1 << i) | (1 << j) for i,j in combinations(range(n), 2)]
    for _ in range(26):
        rows = [{a for a in lin if r.randrange(6)==0} for _ in range(r.randrange(5))]
        for _ in range(r.randrange(7)):
            row = {a for a in lin+quad if r.randrange(7)==0}
            if rows and r.randrange(3)==0:
                row ^= r.choice(rows)
            rows.append(row)
        total = sum(all(sum((a & v)==a for a in row)%2==0 for row in rows)
                    for v in range(1 << n))
        observed, profile = count(rows,n)
        assert observed == total
        assert count(rows,n, max(profile))[0] == total
        if max(profile):
            cap = max(profile)-1
            first = next(i for i,v in enumerate(profile) if v>cap)
            try:
                count(rows,n,cap)
            except CapExceeded as e:
                assert e.cut == first
            else:
                raise AssertionError("Undetected overflowing profile")
        n_test += 1
print(f"{n_test} seeded medium-input cases, exact counts and exact cap boundaries")
