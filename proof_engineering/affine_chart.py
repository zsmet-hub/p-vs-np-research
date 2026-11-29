"""GF(2) affine chart certificates, without verifier-side elimination.

Ambient dimensions are charged explicitly. Each vector is a nonnegative int
with the lowest bit representing coordinate 0. Pivot and row index orders
are significant; kernel columns are ordered by the increasing free index.
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class Chart:
    pivot: tuple
    selected_rows: tuple
    shift: int
    kernel: tuple
    inverse_rows: tuple


def _word(x, width):
    return type(x) is int and x >= 0 and x.bit_length() <= width


def _indices(xs, length, limit):
    return (type(xs) is tuple and len(xs) == length
            and all(type(i) is int and 0 <= i < limit for i in xs)
            and len(set(xs)) == length)


def _dot(a, b):
    return (a & b).bit_count() & 1


def verify_chart(n, rows, rhs, chart):
    """True certifies a bijection from all free-bit strings to Ax = rhs."""
    if (type(n) is not int or n < 0 or type(rows) is not tuple
            or not _word(rhs, len(rows)) or any(not _word(a, n) for a in rows)
            or type(chart) is not Chart or type(chart.pivot) is not tuple):
        return False
    p, j, s, k, h = (chart.pivot, chart.selected_rows, chart.shift,
                      chart.kernel, chart.inverse_rows)
    r = len(p)
    if not _indices(p, r, n) or not _indices(j, r, len(rows)):
        return False
    q = n - r
    if (not _word(s, n) or type(k) is not tuple or len(k) != q
            or any(not _word(v, n) for v in k)
            or type(h) is not tuple or len(h) != r
            or any(not _word(v, r) for v in h)):
        return False
    pivot_set = set(p)
    free = [i for i in range(n) if i not in pivot_set]
    free_mask = sum(1 << i for i in free)
    if s & free_mask or any((v & free_mask) != (1 << i)
                            for v, i in zip(k, free)):
        return False
    for t, a in enumerate(rows):
        if _dot(a, s) != ((rhs >> t) & 1) or any(_dot(a, v) for v in k):
            return False
    # Column masks in the selected row order. Check H M = I.
    mcols = [sum(((rows[t] >> i) & 1) << u for u, t in enumerate(j))
             for i in p]
    return all(_dot(h_row, col) == (u == v)
               for u, h_row in enumerate(h) for v, col in enumerate(mcols))
