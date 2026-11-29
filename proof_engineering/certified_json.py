"""Bounded JSON entry point for the elimination-plan-independent count checker."""
import argparse
from dataclasses import fields
import json

from affine_chart import Chart
from certified_tree import Node, verify
from meet_witness import Meet


def fail(*_):
    raise ValueError("invalid receipt encoding")


def pairs_unique(items):
    out = {}
    for k, v in items:
        if k in out:
            fail()
        out[k] = v
    return out


def obj(v, keys):
    if type(v) is not dict or set(v) != set(keys.split()):
        fail()
    return v


def words(v):
    if type(v) is not list:
        fail()
    return tuple(word(x) for x in v)


def word(v):
    if type(v) is not int or v < 0:
        fail()
    return v


def seq(v, decode):
    if type(v) is not list:
        fail()
    return tuple(decode(x) for x in v)


def pair(v):
    x = words(v)
    if len(x) != 2:
        fail()
    return x


def meet(v):
    names = [f.name for f in fields(Meet)]
    v = obj(v, " ".join(names))
    return Meet(*(words(v[k]) for k in names))


def chart(v):
    if v is None or type(v) is int:
        return v
    v = obj(v, "pivot selected_rows shift kernel inverse_rows")
    return Chart(words(v["pivot"]), words(v["selected_rows"]), word(v["shift"]),
                 words(v["kernel"]), words(v["inverse_rows"]))


def node(v):
    v = obj(v, "boundary extra")
    e = v["extra"]
    if e is None:
        extra = None
    elif type(e) is list and len(e) == 2 and type(e[0]) is bool:
        extra = e[0], word(e[1])
    else:
        e = obj(e, "join agree split")
        extra = meet(e["join"]), seq(e["agree"], pair), seq(e["split"], pair)
    return Node(meet(v["boundary"]), extra)


def parse(payload, max_bytes=1_000_000):
    if type(payload) is not bytes or len(payload) > max_bytes:
        fail()
    return json.loads(payload.decode("utf-8"), object_pairs_hook=pairs_unique,
                      parse_float=fail, parse_constant=fail)


def verify_bytes(formula, receipt, max_n=2048):
    """Return (validated, exact count or None), not a new proof kernel."""
    try:
        f = obj(parse(formula), "n rows rhs clauses")
        n = word(f["n"])
        if n > max_n:
            fail()
        rows, rhs = words(f["rows"]), word(f["rhs"])
        clauses = seq(f["clauses"], lambda v: seq(v, pair))
        r = obj(parse(receipt), "version expected tree chart nodes tables")
        if word(r["version"]) != 1:
            fail()
        expected = word(r["expected"])
        tree = seq(r["tree"], lambda t: None if t is None else word(t))
        c = chart(r["chart"])
        nodes = seq(r["nodes"], node)
        tables = [list(t) for t in seq(r["tables"], lambda v: seq(v, pair))]
        if (c is None or type(c) is int) and tree:
            fail()
        ok = verify(n, rows, rhs, clauses, tree, c, nodes, tables, expected)
        return (True, expected) if ok else (False, None)
    except (ValueError, TypeError, UnicodeError, RecursionError, IndexError, KeyError):
        return False, None


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("formula")
    p.add_argument("receipt")
    a = p.parse_args()
    try:
        with open(a.formula, "rb") as f, open(a.receipt, "rb") as r:
            ok, count = verify_bytes(f.read(1_000_001), r.read(1_000_001))
    except OSError:
        ok, count = False, None
    print(json.dumps(dict(accepted=ok, count=count)))
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
