"""Check norm-slice histograms via a second, Kloosterman-sum computation."""
from collections import Counter
from quadratic_norm_fibers import find_irreducible, mul, power


def trace(x, length, p):
    val = 0
    for _ in range(length):
        val ^= x
        x = mul(x, x, p)
    assert val in (0, 1)
    return val


def check(m):
    q = 1 << m
    p = find_irreducible(2*m)
    subfield = [a for a in range(q*q) if power(a, q, p) == a]
    assert len(subfield) == q
    norm = [power(a, q+1, p) for a in range(q*q)]
    absolute_trace = [trace(a, 2*m, p) for a in range(q*q)]
    small_trace = {a: trace(a, m, p) for a in subfield}
    inverse = {a: power(a, q-2, p) for a in subfield[1:]}
    kl = {z: sum((-1)**small_trace[a ^ mul(z, inverse[a], p)]
                 for a in subfield[1:]) for z in subfield}
    assert kl[0] == -1 and sum(kl.values()) == 0
    assert sum(k*k for k in kl.values()) == q*(q-1)
    assert all(k*k <= 4*q for k in kl.values())
    # Every dual normal at small sizes. At larger sizes, test a fixed varied subset.
    normals = range(1, q*q) if m <= 4 else sorted(
        {1, q*q-1, q, q-1, 7, 1 << (2*m-1), (q*q)//3, (q*q)//5})
    for s in normals:
        yes, no = Counter(), Counter()
        for x in range(q*q):
            half = absolute_trace[mul(s, x, p)]
            (yes if half else no)[norm[x]] += 1
        assert yes[0] == 0 and no[0] == 1
        for y in subfield[1:]:
            k = kl[mul(norm[s], y, p)]
            assert (q+1+k) % 2 == 0
            assert yes[y] == (q+1+k)//2
            assert no[y] == (q+1-k)//2
    return len(normals), len(normals)*(q-1)


if __name__ == "__main__":
    results = [check(m) for m in range(1,7)]
    print(results)
    print(sum(a for a,b in results), "dual normals;",
          sum(b for a,b in results), "nonzero target comparisons")

