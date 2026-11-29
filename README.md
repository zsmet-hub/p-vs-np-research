# P vs. NP Research

An open research notebook exploring both P = NP and P ≠ NP. **No solution is claimed.** The repository includes restricted mathematical results, unsuccessful approaches, and reproducible experiments. A restricted algorithm, a lower bound for one proof system, or a finite experiment is not a resolution of P vs. NP.

- [Research roadmap](research/roadmap.md) and [primary-source reading list](research/foundation.md)
- [Hypotheses and counterexamples](research/hypotheses.md)
- [November 28 journal](journal/2026-11-28.md) and [November 29 research index](research/rolling-index-2026-11-29.md)
- [Square quadratic extra-root reduction](research/cycle-2026-11-29-0120.md)
- [Bounded symmetric-width quadratic counting](research/cycle-2026-11-29-0240.md)

## Reproduce

From the repository root with Python 3 or Node.js:

```sh
python3 experiments/rank_2sat.py
python3 experiments/vector_cut_synthesis.py
node experiments/square_homogeneous_lift.js
```

Individual research notes identify additional scripts and their finite checks. Scripts are research fixtures, not production SAT solvers. The Lean files are sketches; they were not compiled as part of the reported experiments.

Routine research is released here after review. Potential solutions and related implementations are held back pending independent validation and publication approval. Repository contents are under the [MIT license](LICENSE).
