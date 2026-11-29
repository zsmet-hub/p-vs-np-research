from itertools import combinations
from random import Random


def dot(x, y):
    return (x & y).bit_count() & 1


def solve(n, equations):
    piv = {}
    for v, rhs in equations:
        while v:
            j = v.bit_length() - 1
            if j not in piv:
                piv[j] = (v, rhs)
                break
            u, b = piv[j]
            v, rhs = v ^ u, rhs ^ b
        else:
            if rhs:
                return None
    order = sorted(piv)

    def lift(x, homogeneous):
        for j in order:
            v, b = piv[j]
            if dot(v, x) ^ (0 if homogeneous else b):
                x |= 1 << j
        return x

    return len(piv), lift(0, False), [
        lift(1 << j, True) for j in range(n) if j not in piv
    ]


def signed_sum(basis, shift, q, polar):
    """Sum (-1)^q on shift + span(basis)."""
    base = q(shift)
    exponent = base
    power = len(basis)
    while basis:
        e, *rest = basis
        pe = polar(e)
        j = next((j for j, v in enumerate(rest) if dot(pe, v)), None)
        ge = q(shift ^ e) ^ base
        if j is None:
            if ge:
                return 0
            basis = rest
        else:
            f = rest.pop(j)
            pf = polar(f)
            exponent ^= ge & (q(shift ^ f) ^ base)
            power -= 1
            basis = [
                v ^ (e if dot(pf, v) else 0) ^ (f if dot(pe, v) else 0)
                for v in rest
            ]
    return (-1 if exponent else 1) * (1 << power)


def cut(a, b, terms):
    """Terms are distinct monomial bitmasks, with 0 for the constant."""
    past, adj, cross = [], [0] * a, [0] * b
    suffix_linear = 0
    suffix_quadratic = False
    for m in terms:
        hi = m >> a
        lo = m ^ (hi << a)
        if not hi:
            past.append(m)
            if m.bit_count() == 2:
                u = m & -m
                v = m ^ u
                adj[u.bit_length() - 1] ^= v
                adj[v.bit_length() - 1] ^= u
        elif lo:
            cross[hi.bit_length() - 1] ^= lo
        elif hi.bit_count() == 1:
            suffix_linear ^= hi
        else:
            suffix_quadratic = True

    def q(x):
        return sum((x & m) == m for m in past) & 1

    def polar(x):
        y = 0
        while x:
            u = x & -x
            y ^= adj[u.bit_length() - 1]
            x ^= u
        return y

    rank, _, kernel = solve(a, ((v, 0) for v in cross))
    equations = [(polar(k), q(k) ^ q(0)) for k in kernel]
    isotropic = not any(dot(v, k) for v, _ in equations for k in kernel)
    constant = solve(a, equations) if isotropic else None
    c0 = c1 = 0
    if constant is not None:
        _, shift, basis = constant
        total = 1 << len(basis)
        signed = signed_sum(basis, shift, q, polar)
        divisor = 1 << (len(kernel) + 1)
        c0, c1 = (total + signed) // divisor, (total - signed) // divisor

    false = False
    if not suffix_quadratic:
        fiber = solve(a, ((v, (suffix_linear >> j) & 1)
                          for j, v in enumerate(cross)))
        if fiber is not None:
            _, p, _ = fiber
            fixed = isotropic and all(dot(v, p) == d for v, d in equations)
            false = not fixed or bool(q(p))

    total = (2 << rank) - c0 - c1
    return rank, c0, c1, total, int(false), total - false


def brute(a, b, terms):
    table = [sum((x & m) == m for m in terms) & 1
             for x in range(1 << (a + b))]
    functions, fibers = set(), {}
    for p in range(1 << a):
        functions.add(tuple(1 ^ table[p | (z << a)] for z in range(1 << b)))
        label = tuple(table[p | (1 << j)] ^ table[p] ^ table[1 << j] ^ table[0]
                      for j in range(a, a + b))
        fibers.setdefault(label, set()).add(table[p])
    false = int((0,) * (1 << b) in functions)
    return (len(fibers).bit_length() - 1,
            sum(bits == {0} for bits in fibers.values()),
            sum(bits == {1} for bits in fibers.values()),
            len(functions), false, len(functions) - false)


def monomials(n):
    units = [1 << j for j in range(n)]
    return [0] + units + [u | v for u, v in combinations(units, 2)]


if __name__ == "__main__":
    rng = Random(65971)
    cases = []
    for n in range(9):
        space = monomials(n)
        masks = (range(1 << len(space)) if n <= 4 else
                 [rng.getrandbits(len(space)) for _ in range(24)])
        count = 0
        for mask in masks:
            terms = [m for j, m in enumerate(space) if (mask >> j) & 1]
            for a in range(n + 1):
                assert cut(a, n - a, terms) == brute(a, n - a, terms)
                count += 1
        cases.append(count)
    example = cut(3, 2, [5, 2, 9, 18, 8])
    assert example == (2, 1, 1, 6, 1, 5)
    print(sum(cases[:5]), sum(cases[5:]), example)
