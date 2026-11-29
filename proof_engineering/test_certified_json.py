"""Boundary checks for all three receipt kinds, plus a command-line round trip."""
import json
from collections import Counter
from dataclasses import asdict
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from certified_json import verify_bytes
from test_certified_tree import brute, produce, comb_tree, leaf_count


def convert(v):
    if v is None or type(v) is int:
        return v
    d = asdict(v)
    if "boundary" in d and type(d["extra"]) is tuple and len(d["extra"]) == 3:
        d["extra"] = dict(zip(("join","agree","split"),d["extra"]))
    return d


def encode(v):
    return json.dumps(v, separators=(",", ":")).encode()


def main():
    rng = Random(884305)
    seen = Counter()
    fixture = None
    for _ in range(180):
        n, m = rng.randrange(7), rng.randrange(4)
        rows = tuple(rng.randrange(1 << n) for _ in range(m))
        rhs = rng.randrange(1 << m)
        cs = tuple(tuple((rng.randrange(n),rng.randrange(2))
                         for _ in range(rng.randrange(4) if n else 0))
                   for _ in range(rng.randrange(5)))
        t = tuple(comb_tree(leaf_count(n,cs)))
        chart, nodes, tables = produce(n,rows,rhs,cs,t)
        want = brute(n,rows,rhs,cs)
        f = encode(dict(n=n, rows=rows, rhs=rhs, clauses=cs))
        r = dict(version=1, expected=want, tree=t if nodes else (),
                 chart=convert(chart), nodes=[convert(z) for z in nodes], tables=tables)
        b = encode(r)
        assert verify_bytes(f,b) == (True,want)
        seen["cases"] += 1
        seen["tree" if nodes else "empty" if chart is None else "contradiction"] += 1
        for other in (b[:-1], b.replace(b'"version":1',b'"version":true'),
                      b.replace(b'"version":1',b'"version":1,"version":1'),
                      b.replace(b'"version":1',b'"version":1.0'),
                      encode(r | dict(extra=None)), encode(r | dict(expected=want^1))):
            assert verify_bytes(f,other) == (False,None)
            seen["negative"] += 1
        if nodes and not fixture:
            fixture = f,b,want
    f,b,want = fixture
    assert verify_bytes(f,b" "*1_000_001) == (False,None)
    assert verify_bytes(f,b"["*3000+b"0"+b"]"*3000) == (False,None)
    assert verify_bytes(b'{"n":2049,"rows":[],"rhs":0,"clauses":[]}',b) == (False,None)
    with TemporaryDirectory() as d:
        a,c = Path(d)/"formula.json",Path(d)/"receipt.json"
        a.write_bytes(f)
        c.write_bytes(b)
        p = run(["python",str(Path(__file__).with_name("certified_json.py")),str(a),str(c)],
                capture_output=True,check=True)
        assert json.loads(p.stdout) == dict(accepted=True,count=want)
    print(dict(seen))


if __name__ == "__main__":
    main()
