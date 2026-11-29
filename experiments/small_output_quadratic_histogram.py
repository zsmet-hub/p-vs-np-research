"""Exact fiber multiplicity histogram for a quadratic F_2 map, at small output width."""
from collections import Counter
from itertools import product
from random import Random


def mul(a, b):
    out = set()
    for x in a:
        for y in b:
            out ^= {x | y}  # Boolean quotient: X^2 = X
    return out


def take(f, x):
    return {t ^ x for t in f if t & x}, {t for t in f if not t & x}


def pull_pair(f, u, v):
    a, rest = take(f, u)
    b, c = take(rest, v)
    assert take(a, v)[0] == {0}
    return c ^ mul(a - {v}, b)


def partial_sum(f, center):
    """Sum over indicated bits: amplitude, zero tests, sign polynomial."""
    f = set(f)
    amplitude = 1
    while (edge := min((t for t in f if t.bit_count() == 2 and t & center == t),
                       default=0)):
        u = edge & -edge
        f = pull_pair(f, u, edge ^ u)
        center ^= edge
        amplitude <<= 1
    checks = []
    while center:
        u = center & -center
        coeff, f = take(f, u)
        checks.append(coeff)
        center ^= u
        amplitude <<= 1
    return amplitude, checks, f


def constrained_sum(f, checks, n):
    """Sum (-1)^f over all n-bit inputs satisfying affine checks."""
    f, checks = set(f), [set(c) for c in checks]
    while checks:
        c = checks.pop()
        if c == {0}:
            return 0
        u = max(c - {0}, default=0)
        if not u:
            continue
        expr = c - {u}
        a, rest = take(f, u)
        f = rest ^ mul(a, expr)
        for i, other in enumerate(checks):
            if u in other:
                checks[i] = other ^ c
        n -= 1
    variables_used = 0
    for t in f:
        variables_used |= t
    amplitude, remaining, sign = partial_sum(f, variables_used)
    if any(remaining):
        return 0
    sign_factor = -1 if 0 in sign else 1
    return (sign_factor * amplitude) << (n - variables_used.bit_count())


def histogram(forms, h, n):
    """Bit positions 0..n-1 are exterior; n..n+h-1 are center variables."""
    m = len(forms)
    k = (1 << m) - 1
    center = ((1 << h) - 1) << n
    parts = []
    linear_combos = [set()]
    for j in range(1, k+1):
        b = j & -j
        g = linear_combos[j ^ b] ^ forms[b.bit_length()-1]
        linear_combos.append(g)
        parts.append(partial_sum(g, center))
    profiles = tuple(product((0, 1, 2), repeat=k))
    moments = {}
    for powers in profiles:
        checks, sign = [], set()
        for p, (_, constraints, q) in zip(powers, parts):
            if p:
                checks.extend(constraints)
                if p == 2:
                    sign ^= q
        moments[powers] = constrained_sum(sign, checks, n)
    coefficients = (((0, 2), (1, -2)), ((1, 1), (2, 1)), ((1, 1), (2, -1)))
    out = Counter()
    for pattern in profiles:
        total = 0
        for terms in product(*(coefficients[s] for s in pattern)):
            powers, factor = [], 1
            for power, value in terms:
                powers.append(power)
                factor *= value
            total += factor * moments[tuple(powers)]
        exterior_count, remainder = divmod(total, 1 << k)
        assert remainder == 0 and exterior_count >= 0
        if exterior_count == 0:
            continue
        walsh = [1 << h] + [a * (0, 1, -1)[s] for s, (a, _, _) in zip(pattern, parts)]
        for y in range(1 << m):
            count, remainder = divmod(sum((-1 if (y & j).bit_count() % 2 else 1) * w
                                           for j, w in enumerate(walsh)), 1 << m)
            assert remainder == 0 and count >= 0
            if count:
                out[count] += exterior_count
    assert sum(k * v for k, v in out.items()) == 1 << (h+n)
    return out


def brute(forms, h, n):
    out = Counter()
    for x in range(1 << n):
        image = Counter()
        for t in range(1 << h):
            bits = (t << n) | x
            image[sum((sum(mon & bits == mon for mon in f) % 2) << j
                      for j, f in enumerate(forms))] += 1
        out.update(image.values())
    return out


def main():
    rng = Random(1040)
    cases, assignments = 0, 0
    for m, repetitions in ((0, 15), (1, 180), (2, 220), (3, 10)):
        for _ in range(repetitions):
            h, n = rng.randrange(6), rng.randrange(5)
            bits = [1 << i for i in range(n+h)]
            mons = [0] + bits + [a | b for i, a in enumerate(bits) for b in bits[i+1:]]
            forms = [{t for t in mons if rng.randrange(4) == 0} for _ in range(m)]
            assert histogram(forms, h, n) == brute(forms, h, n), (m, forms, h, n)
            cases += 1
            assignments += 1 << (n+h)

    # Two independent nondegenerate slices: first uses 80 pairs, second 70;
    # exterior-dependent terms may change the signs, not the histogram.
    h, n, a, b = 300, 120, 80, 70
    f = {(3 << (n+2*i)) for i in range(a)} | {(1 << n) | 1, (1 << (n+1)) | 2}
    g = {(3 << (n+2*i)) for i in range(a,a+b)} | {(1 << (n+2*a)) | 4}
    expected = Counter({
        (((1 << a)+e)*((1 << b)+d)) << (a+b-2): 1 << n
        for e,d in product((-1,1),repeat=2)})
    assert histogram([f,g], h, n) == expected
    print(f"{cases} seeded systems, {assignments} assignment pairs; 420-bit exact fixture passed")


if __name__ == "__main__":
    main()

