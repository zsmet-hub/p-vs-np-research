"""Elimination-free verifier for a claimed binary subspace intersection.

All ambient and coefficient vectors are bit masks (least significant bit
is coordinate zero). Rows of a left inverse act by their GF(2) dot product.
The verifier accepts redundant input generators but the output is a basis.
"""
from dataclasses import dataclass

from affine_chart import _word, _dot


@dataclass(frozen=True)
class Meet:
    common: tuple
    left_only: tuple
    right_only: tuple
    left_from_chart: tuple
    chart_from_left: tuple
    right_from_chart: tuple
    chart_from_right: tuple
    left_inverse_rows: tuple


def _words(xs, width):
    return type(xs) is tuple and all(_word(v, width) for v in xs)


def lincomb(a, basis):
    value = 0
    while a:
        b = a & -a
        value ^= basis[b.bit_length() - 1]
        a ^= b
    return value


def _included(target, source, coeffs):
    return (_words(coeffs, len(source)) and len(coeffs) == len(target)
            and all(v == lincomb(a, source) for v, a in zip(target, coeffs)))


def verify_meet(n, left, right, cert):
    """If True, cert.common is an ordered basis for span(left)∩span(right)."""
    if (type(n) is not int or n < 0 or type(cert) is not Meet
            or not _words(left, n) or not _words(right, n)):
        return False
    i, x, y = cert.common, cert.left_only, cert.right_only
    if not all(_words(v, n) for v in (i, x, y)):
        return False
    if len(i)+len(x)+len(y) > n:
        return False
    d = i + x + y
    h = cert.left_inverse_rows
    if not _words(h, n) or len(h) != len(d):
        return False
    if not all(_dot(row, col) == (a == b)
               for a, row in enumerate(h) for b, col in enumerate(d)):
        return False
    return (_included(left, i+x, cert.left_from_chart)
            and _included(i+x, left, cert.chart_from_left)
            and _included(right, i+y, cert.right_from_chart)
            and _included(i+y, right, cert.chart_from_right))
