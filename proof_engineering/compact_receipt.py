"""Canonical bit receipts for the existing affine CNF count model.

Formula is trusted input, includes n explicit variable slots, and stays external
to the receipt. The supplied tree and ALL tables are untrusted. Preprocessing
uses the existing Python Plan: this is not an independent or verified compiler.
No loop ranges over the 2**d absent boundary keys when checking a receipt.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from affine_count_receipt import CountPlan
from sorted_count_check import verify_tables


def leaf_count(n, clauses):
    return max(1, len(clauses) + n - len({i for c in clauses for i, _ in c}))


def comb_tree(leaves):
    tree = [0]
    for i in range(1, leaves):
        tree.extend((i, None))
    return tree


class BitsOut:
    def __init__(self):
        self.bits = []

    def put(self, value, width):
        if type(value) is not int or not 0 <= value < 2**width:
            raise ValueError("integer does not fit field")
        self.bits.extend((value >> i) & 1 for i in range(width - 1, -1, -1))

    def finish(self):
        bits = self.bits + [0] * (-len(self.bits) % 8)
        return bytes(sum(bits[i+j] << (7-j) for j in range(8))
                     for i in range(0, len(bits), 8))


class BitsIn:
    def __init__(self, payload):
        if type(payload) is not bytes:
            raise ValueError("bytes required")
        self.payload = payload
        self.offset = 0

    def remaining(self):
        return len(self.payload) * 8 - self.offset

    def get(self, width):
        if width < 0 or width > self.remaining():
            raise ValueError("truncated field")
        value = 0
        for _ in range(width):
            i = self.offset
            value = 2 * value + ((self.payload[i//8] >> (7-i%8)) & 1)
            self.offset += 1
        return value

    def end(self):
        # Reject trailing bytes, nonzero padding and alternate encodings.
        if self.remaining() >= 8 or self.get(self.remaining()):
            raise ValueError("noncanonical end")


def encode(n, rows, rhs, clauses, tree, tables, expected):
    plan = CountPlan(n, rows, rhs, clauses, tree)
    tables = [sorted(t) for t in tables]
    if not verify_tables(plan, tables, expected):
        raise ValueError("invalid count receipt")
    out = BitsOut()
    out.put(int(not plan.trivial), 1)
    out.put(expected, n + 1)
    if not plan.trivial:
        leaves = leaf_count(n, clauses)
        index_bits = (leaves - 1).bit_length()
        for item in tree:
            out.put(int(item is not None), 1)
            if item is not None:
                out.put(item, index_bits)
        for (d, _, _), node, table in zip(plan.rules, plan.nodes, tables):
            k = len(node[0])
            out.put(len(table), d + 1)
            for key, count in sorted(table):
                out.put(key, d)
                out.put(count, k - d + 1)
    return out.finish(), len(out.bits)


def decode_and_verify(n, rows, rhs, clauses, payload):
    """Return (accepted, exact count or None); never produce missing tables."""
    try:
        leaves = leaf_count(n, clauses)
        # A canonical trial tree recognizes the direct inconsistency shortcut.
        trial = CountPlan(n, rows, rhs, clauses, comb_tree(leaves))
        reader = BitsIn(payload)
        mode = reader.get(1)
        expected = reader.get(n + 1)
        if expected > 2**n:
            raise ValueError("claimed count")
        if not mode:
            if not trial.trivial or expected:
                raise ValueError("unjustified zero shortcut")
            reader.end()
            return True, 0
        if trial.trivial:
            raise ValueError("wrong mode")
        tree = []
        index_bits = (leaves - 1).bit_length()
        # Input size bounds this topology loop, even for tiny forged receipts.
        for _ in range(2 * leaves - 1):
            tree.append(reader.get(index_bits) if reader.get(1) else None)
        plan = CountPlan(n, rows, rhs, clauses, tree)
        tables = []
        for (d, _, _), node in zip(plan.rules, plan.nodes):
            k = len(node[0])
            size = reader.get(d + 1)
            if size > 2**d or size * (k + 1) > reader.remaining():
                raise ValueError("row inventory exceeds domain or payload")
            table = []
            last = -1
            for _ in range(size):
                key = reader.get(d)
                count = reader.get(k - d + 1)
                if key <= last or not 0 < count <= 2**(k-d):
                    raise ValueError("noncanonical row or count")
                last = key
                table.append((key, count))
            tables.append(table)
        reader.end()
        return (True, expected) if verify_tables(plan, tables, expected) else (False, None)
    except (ValueError, TypeError, IndexError, KeyError):
        return False, None


def size_bound(n, clauses, plan, tables):
    """Exact logical payload length (excluding at most seven padding bits)."""
    if plan.trivial:
        return n + 2
    leaves = leaf_count(n, clauses)
    return (n + 2 + 2*leaves - 1 + leaves*(leaves-1).bit_length()
            + sum(d + 1 + len(table)*(len(node[0])+1)
                  for (d, _, _), node, table in zip(plan.rules, plan.nodes, tables)))
