"""Validate a parsimonious Boolean MQ to squarefree homogeneous MQ reduction."""
from itertools import combinations, product
from random import Random
from time import perf_counter

def lift(n, system):
    # A polynomial is a tuple of bitmasks for squarefree monomial supports.
    N = 2*n+2
    a = 1 << (N-2)
    b = a << 1
    guards = []
    for i in range(n+1):
        p = 1 << (2*i)
        q = p << 1
        guards.extend((w|p,w|q) for j in range(N)
                      if (w := 1 << j) not in (p,q))
        if i < n:
            guards.append((p|q,p|a))
    def hm(s):
        indices = [i for i in range(n) if s >> i & 1]
        if len(indices) == 0:
            return a|b
        if len(indices) == 1:
            return a | (1 << (2*indices[0]))
        assert len(indices) == 2
        return (1 << (2*indices[0])) | (1 << (2*indices[1]))
    return N, guards + [tuple(hm(s) for s in f) for f in system]

def sat(x, system):
    return all(sum(x & s == s for s in f) % 2 == 0 for f in system)

def audit(n, system):
    N, H = lift(n, system)
    assert all(s.bit_count()==2 and s < 1 << N for f in H for s in f)
    forced = {0} | {1 << i for i in range(N)}
    ab = 3 << (N-2)
    extra = {ab | sum(3 << (2*i) for i in range(n) if x >> i & 1)
             for x in range(1 << n) if sat(x, system)}
    assert {y for y in range(1 << N) if sat(y,H)} == forced | extra
    assert not forced & extra

def run():
    t = perf_counter()
    src = [0,1,2,3]
    all_q = [tuple(src[i] for i in range(4) if code >> i & 1)
             for code in range(16)]
    cases = 0
    for fs in product(all_q, repeat=2):
        audit(2, fs)
        cases += 1
    rng = Random(671)
    for n in range(6):
        mon = [0] + [1<<i for i in range(n)] + [
            (1<<i) | (1<<j) for i,j in combinations(range(n),2)]
        for _ in range(16):
            audit(n,[tuple(s for s in mon if rng.getrandbits(1))
                     for _ in range(rng.randrange(8))])
            cases += 1
    print(f"{cases} exhaustive-per-system checks in {perf_counter()-t:.3f} s")

if __name__ == '__main__':
    run()
