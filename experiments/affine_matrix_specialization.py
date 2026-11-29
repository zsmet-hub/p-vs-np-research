"""Independently enumerate small affine-matrix fixtures for a rank screen."""
from random import Random


def affine_count(equations, d):
    """Equations (mask, rhs) over d bits. Return exact count by elimination."""
    pivots = {}
    for mask, rhs in equations:
        while mask and mask.bit_length() in pivots:
            row, bit = pivots[mask.bit_length()]
            mask, rhs = mask ^ row, rhs ^ bit
        if mask:
            pivots[mask.bit_length()] = mask, rhs
        elif rhs:
            return 0
    return 1 << (d - len(pivots))


def bad_systems(matrices, m, k):
    """matrices[j][r] is a k-bit variable block row; j=0 is constant."""
    for u in range(1, 1 << m):
        combo = []
        for rows in matrices:
            value = 0
            for r in range(m):
                if u >> r & 1:
                    value ^= rows[r]
            combo.append(value)
        yield tuple((sum(((a >> i) & 1) << j
                         for j, a in enumerate(combo[1:])), (combo[0] >> i) & 1)
                    for i in range(k))


def specialize(matrices, m, k):
    """Return x with full row rank, or None if the sufficient screen fails."""
    d = len(matrices) - 1
    bad = tuple(bad_systems(matrices, m, k))
    if sum(affine_count(eq, d) for eq in bad) >= 1 << d:
        return None
    prefix = []
    x = 0
    for j in range(d):
        left = [(1 << j, 0)]
        if sum(affine_count((*eq, *prefix, *left), d) for eq in bad) < 1 << (d-j-1):
            prefix += left
        else:
            prefix.append((1 << j, 1))
            x |= 1 << j
    return x


def rows_at(matrices, x):
    rows = list(matrices[0])
    for j, block in enumerate(matrices[1:]):
        if x >> j & 1:
            rows = [r ^ b for r, b in zip(rows, block)]
    return rows


def image(matrices, x, k):
    return {sum(((r & y).bit_count() & 1) << i
                for i, r in enumerate(rows_at(matrices, x))) for y in range(1 << k)}


def mul(a, b, f, m):
    p = 0
    while b:
        if b & 1:
            p ^= a
        b >>= 1
        a <<= 1
        if a >> m:
            a ^= f
    return p


def shifted_square_fixture(m, f, restricted=False):
    # Identify field vectors with bit masks.  Use the ordinary bit dot pairing
    # on this coordinate system for y, and for lambda against each output.
    # Rows correspond to evaluating lambda*x + lambda^2 on basis lambda.
    xs = [1] + [1 << j for j in range(1, m)] if restricted else [0] + [1 << j for j in range(m)]
    return [tuple(mul(1 << i, x, f, m) ^ (mul(1 << i, 1 << i, f, m) if j == 0 else 0)
                  for i in range(m)) for j, x in enumerate(xs)]


def main():
    random = Random(38127)
    checks = passes = 0
    for m in range(1, 5):
        for d in range(5):
            for k in range(1, 6):
                for _ in range(9):
                    mat = [tuple(random.randrange(1 << k) for _ in range(m)) for _ in range(d+1)]
                    full_image = (1 << m)
                    x = specialize(mat, m, k)
                    systems = tuple(bad_systems(mat, m, k))
                    incidence = []
                    for a in range(1 << d):
                        hit = sum(all((row & a).bit_count() % 2 == rhs for row, rhs in eq) for eq in systems)
                        assert (hit == 0) == (len(image(mat, a, k)) == full_image)
                        incidence.append(hit)
                        checks += 1
                    assert sum(incidence) == sum(affine_count(eq, d) for eq in systems)
                    assert (x is not None) == (sum(incidence) < (1 << d))
                    if x is not None:
                        assert len(image(mat, x, k)) == full_image
                        passes += 1
    assert specialize([(0, 0), (1, 2)], 2, 2) is None
    assert len(image([(0, 0), (1, 2)], 1, 2)) == 4

    fields = (0b11, 0b111, 0b1011, 0b10011, 0b100101, 0b1000011)
    for m, f in enumerate(fields, 1):
        mat = shifted_square_fixture(m, f)
        assert specialize(mat, m, m) == 0
        for x in range(1 << m):
            assert len(image(mat, x, m)) == 1 << (m - (x != 0))
        for eq in bad_systems(mat, m, m):
            assert affine_count(eq, m) == 1
            assert affine_count(tuple((r, 0) for r, _ in eq), m) == 1
        mat = shifted_square_fixture(m, f, restricted=True)
        assert specialize(mat, m, m) is None
        for x in range(1 << (m-1)):
            outputs = image(mat, x, m)
            assert len(outputs) == (1 << (m-1)) and 1 not in outputs
        for eq in bad_systems(mat, m, m):
            assert affine_count(tuple((r, 0) for r, _ in eq), m-1) == 1
    print(f"900 seeded matrices, {checks} enumerated x assignments, {passes} passing screens; "
          f"{len(fields)} exact field sharpness pairs; one known false negative")


if __name__ == "__main__":
    main()
