"""Compare the exceptional-row DP to direct enumeration of random small systems."""
from itertools import combinations
from random import Random
from exceptional_row_residual import count, brute

random = Random(604133)
cases = 0
for a in range(1, 9):
    for _ in range(18):
        b = random.randrange(4)
        sels = list(range(a, a+b))
        ss = list(combinations(sels, 2))
        pairs = list(combinations(range(a+b), 2))
        core = []
        for h in range(a+1):
            for _ in range(random.randrange(3)):
                edges = ss if h == a else ss + [(i, h) for i in range(h)] + [(h,j) for j in sels]
                row = [p for p in edges if random.randrange(2)]
                if row:
                    core.append(row)
        rogues = [[p for p in pairs if random.randrange(2)] for _ in range(random.randrange(5))]
        for mask in range(1<<b):
            s = tuple(v for j,v in enumerate(sels) if mask >> j & 1)
            assert count(a, core, rogues, s)[0] == brute(a, core+rogues, s)
            cases += 1
print(f"144 seeded input systems, {cases} separate support comparisons")
