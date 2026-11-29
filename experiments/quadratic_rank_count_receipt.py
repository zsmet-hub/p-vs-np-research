from collections import Counter
from itertools import combinations
from random import Random

MAX_N, MAX_M, MAX_TERMS = 100, 128, 8192
MAX_RECORDS, MAX_BYTES = 100_000, 8 << 20


class Invalid(ValueError):
    pass


class Limit(ValueError):
    pass


def require(ok, message):
    if not ok:
        raise Invalid(message)


def echelon(columns):
    pivots = {}
    for v in columns:
        while v and v.bit_length() - 1 in pivots:
            v ^= pivots[v.bit_length() - 1]
        if v:
            pivots[v.bit_length() - 1] = v
    return sorted(pivots.items(), reverse=True)


def encode(basis, raw):
    return sum(((raw >> p) & 1) << i for i, (p, _) in enumerate(basis))


def decode(basis, key):
    raw = 0
    for i, (p, row) in enumerate(basis):
        if ((raw >> p) ^ (key >> i)) & 1:
            raw ^= row
    return raw


def prepare(order, rows):
    # Each equation is a list of distinct squarefree monomial masks.
    # Mask 0 is the constant 1. Variable labels are 0 through n-1.
    n = len(order)
    if n > MAX_N or len(rows) > MAX_M or sum(map(len, rows)) > MAX_TERMS:
        raise Limit("input dimensions")
    require(all(type(i) is int for i in order)
            and sorted(order) == list(range(n)), "order")
    rename = {1 << v: 1 << i for i, v in enumerate(order)}
    polys = []
    for row in rows:
        poly = set()
        for term in row:
            require(type(term) is int and 0 <= term < 1 << n
                    and term.bit_count() <= 2, "term")
            lo = term & -term
            renamed = rename.get(lo, 0) | rename.get(term ^ lo, 0)
            require(renamed not in poly, "duplicate monomial")
            poly.add(renamed)
        polys.append(poly)
    ends = [max(row, default=0).bit_length() for row in polys]
    frames = []
    for t in range(n + 1):
        past = (1 << t) - 1
        columns, active = {}, []
        for r, row in enumerate(polys):
            if ends[r] <= t:
                continue
            tail = set()
            offset = r * (n + 1)
            for term in row:
                left = term & past
                if left:
                    slot = (term ^ left).bit_length()
                    columns[left] = columns.get(left, 0) ^ (1 << (offset + slot))
                else:
                    tail.add(term)
            active.append((offset, tail, ends[r] == t + 1))
        basis = echelon(columns[c] for c in sorted(columns))
        frames.append((basis, active))
    return polys, ends, frames


def successors(n, t, frames, layer):
    basis, active = frames[t]
    next_basis = frames[t + 1][0]
    bit, slots = 1 << t, (1 << (n + 1)) - 1
    output = Counter()
    for key, weight in layer.items():
        raw = decode(basis, key)
        child, legal = [0, 0], [True, True]
        for offset, tail, closes in active:
            changes = (raw >> offset) & slots
            residual = tail.copy()
            while changes:
                term_bit = changes & -changes
                term = term_bit >> 1
                residual.symmetric_difference_update((term,))
                changes ^= term_bit
            zero = {term for term in residual if not term & bit}
            one = zero ^ {term ^ bit for term in residual if term & bit}
            if closes:
                legal[0] &= not zero
                legal[1] &= not one
            else:
                base = {term for term in tail if not term & bit}
                for b, row in enumerate((zero, one)):
                    for term in row ^ base:
                        child[b] ^= 1 << (offset + term.bit_length())
        for b in (0, 1):
            if legal[b]:
                output[encode(next_basis, child[b])] += weight
    return dict(output)


def widths(t, basis):
    return (len(basis) + 7) // 8, (t + 8) // 8


def check(order, rows, blob):
    require(type(blob) is bytes, "expected bytes")
    if len(blob) > MAX_BYTES:
        raise Limit("byte budget")
    polys, ends, frames = prepare(order, rows)
    expected = {} if any(end == 0 and p for p, end in zip(polys, ends)) else {0: 1}
    cursor, records = 0, 0

    def read(size):
        nonlocal cursor
        require(cursor + size <= len(blob), "truncated")
        value = int.from_bytes(blob[cursor:cursor + size], "little")
        cursor += size
        return value

    for t, (basis, _) in enumerate(frames):
        length = read(4)
        records += length
        if records > MAX_RECORDS:
            raise Limit("record budget")
        wk, wc = widths(t, basis)
        require(cursor + length * (wk + wc) <= len(blob), "truncated")
        layer, previous = {}, -1
        for _ in range(length):
            code, weight = read(wk), read(wc)
            require(previous < code and code.bit_length() <= len(basis),
                    "key order or range")
            require(0 < weight <= 1 << t, "weight range")
            layer[code], previous = weight, code
        require(layer == expected, f"table mismatch at cut {t}")
        if t < len(order):
            expected = successors(len(order), t, frames, layer)
    require(cursor == len(blob), "trailing bytes")
    return sum(expected.values())


# Small test producer. It uses direct evaluation instead of transitions.
def value(poly, x):
    return sum((x & term) == term for term in poly) & 1


def enumerate_tables(model):
    polys, ends, frames = model
    n = len(frames) - 1
    tables = []
    for t, (basis, _) in enumerate(frames):
        counts = Counter()
        for p in range(1 << t):
            if any(end <= t and value(row, p) for row, end in zip(polys, ends)):
                continue
            raw = 0
            for r, (row, end) in enumerate(zip(polys, ends)):
                if end <= t:
                    continue
                off = r * (n + 1)
                parity = value(row, p) ^ value(row, 0)
                raw |= parity << off
                for j in range(t, n):
                    u = 1 << j
                    cross = value(row, p | u) ^ value(row, u) ^ parity
                    raw |= cross << (off + j + 1)
            counts[encode(basis, raw)] += 1
        tables.append(sorted(counts.items()))
    return tables


def emit(model, tables):
    out = bytearray()
    for t, ((basis, _), layer) in enumerate(zip(model[2], tables)):
        wk, wc = widths(t, basis)
        out += len(layer).to_bytes(4, "little")
        for key, count in layer:
            out += key.to_bytes(wk, "little") + count.to_bytes(wc, "little")
    return bytes(out)


if __name__ == "__main__":
    def compare(order, rows):
        model = prepare(order, rows)
        blob = emit(model, enumerate_tables(model))
        brute = sum(all(not value(row, x) for row in rows)
                    for x in range(1 << len(order)))
        assert check(order, rows, blob) == brute

    polys = [[i for i in range(4) if mask >> i & 1] for mask in range(16)]
    for a in polys:
        for b in polys:
            for order in ([0, 1], [1, 0]):
                compare(order, [a, b])

    rng = Random(81059)
    for n in range(8):
        units = [1 << i for i in range(n)]
        terms = [0] + units + [u | v for u, v in combinations(units, 2)]
        for _ in range(40):
            order = rng.sample(range(n), n)
            rows = [[v for v in terms if rng.getrandbits(1)]
                    for _ in range(rng.randrange(6))]
            compare(order, rows)

    def fails(order, rows, blob, message, error=Invalid):
        try:
            check(order, rows, blob)
        except error as exc:
            assert str(exc) == message
        else:
            raise AssertionError("accepted damaged certificate")

    order, rows = [0, 1, 2], [[6]]
    model = prepare(order, rows)
    good = enumerate_tables(model)
    for layer, why in (
        ([(0, 2)], "table mismatch at cut 2"),
        ([(0, 1), (1, 3)], "table mismatch at cut 2"),
        ([(0, 2), (0, 2)], "key order or range"),
        ([(0, 2), (2, 2)], "key order or range"),
        ([(0, 2), (1, 0)], "weight range"),
    ):
        fails(order, rows, emit(model, good[:2] + [layer] + good[3:]), why)
    blob = emit(model, good)
    assert check(order, rows, blob) == 6
    fails(order, rows, blob[:-1], "truncated")
    fails(order, rows, blob + b"x", "trailing bytes")
    fails(order, rows, (MAX_RECORDS + 1).to_bytes(4, "little"),
          "record budget", Limit)

    order, rows = [0, 1], [[1], [3]]
    model = prepare(order, rows)
    good = enumerate_tables(model)
    fails(order, rows, emit(model, [good[0], [(1, 1)], good[2]]),
          "table mismatch at cut 1")
    dropped = prepare(order, [[3]])
    fails(order, rows, emit(dropped, enumerate_tables(dropped)),
          "table mismatch at cut 1")

    k = 48
    order = list(range(2 * k))
    rows = [[1 << i] for i in range(k)] + [
        [(1 << i) | (1 << (i + k))] for i in range(k)]
    model = prepare(order, rows)
    tables = [[(0, 1 << max(0, t - k))] for t in range(2 * k + 1)]
    blob = emit(model, tables)
    rank = len(model[2][k][0])
    assert rank == k and check(order, rows, blob) == 1 << k
    print("832 brute checks, 9 invalid mutations, 1 limit refusal")
    print("max rank, records, bytes, branches, roots:",
          rank, len(tables), len(blob), 4 * k, 1 << k)
