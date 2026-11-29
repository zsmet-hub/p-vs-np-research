"""Verify a binary receipt against the supplied JSON formula; no dependencies."""
import argparse
import json
from pathlib import Path

from compact_receipt import decode_and_verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("formula", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    formula = json.loads(args.formula.read_text())
    accepted, count = decode_and_verify(formula["n"], formula["rows"], formula["rhs"],
                                        formula["clauses"], args.receipt.read_bytes())
    print(json.dumps(dict(accepted=accepted, count=count)))
    raise SystemExit(0 if accepted else 1)


if __name__ == "__main__":
    main()
