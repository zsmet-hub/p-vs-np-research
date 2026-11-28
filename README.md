# P vs. NP Research

An open research notebook studying the P vs. NP problem without assuming either answer. **No proof of P = NP or P ≠ NP is claimed.** The first snapshot records restricted results, counterexamples to proposed shortcuts, and reproducible tests. Novelty has not been established and the Lean sketch is uncompiled.

- [Research roadmap](research/roadmap.md)
- [Primary-source reading list and proof barriers](research/foundation.md)
- [Hypotheses and counterexamples](research/hypotheses.md)
- [Restricted 2-CNF and parity argument](research/rank-2sat.md)
- [First research journal](journal/2026-11-28.md)

## Reproduce

Run from the repository root on Python 3.10 or later. No external packages are needed.

```sh
python3 experiments/rank_2sat.py
python3 experiments/prefix_residuals.py
```

Baseline outputs are in `results/`. Timings can vary. The experiments test scoped statements; they are not evidence of a general SAT algorithm. The materials in this repository are available under the MIT license.
