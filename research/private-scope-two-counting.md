# Zero-target counting is hard at private-column scope two

**Status:** Independently audited counting reduction. It complements [polynomial-time decision and witness recovery at scope two](private-column-scope-two.md). It does not imply decision hardness, a general algorithm lower bound, or a resolution of P versus NP.

Count raw assignments (x,y), including assignments of unused declared private bits, to M(x)y=0 over F₂. Each column has one private bit and at most two nonzero polynomial entries; each row can also be restricted to at most three entries. This count is #P-hard under polynomial-time counting reductions and lies in #P. The all-zero y is always a feasibility witness.

Reduce from counting independent sets, equivalent by complement to [Valiant's monotone 2-CNF count](https://doi.org/10.1137/0208032). For a graph with n vertices and E edges take L=n+1 columns per edge ij. A column's contribution is y[(1+x)e_i+x e_j] for a fresh private x and its own y. Across the four local assignments the contribution is zero twice, e_i once, e_j once. Let N be the zero-target count. Fourier orthogonality for the indicator of zero gives the integer identity

    2^n N = Σ_λ ∏_(ij∈E) [2+(-1)^λ_i+(-1)^λ_j]^L.

One verifies the identity by summing all 2^n characters for each actual assignment: the sum is 2^n when the output is zero and cancels in pairs otherwise. The four edge factors before taking the L-th power are 4, 2, 2, 0. The nonvanishing terms correspond to independent sets; write c_s for their numbers at crossing-edge count s. Therefore

    (2^n N)/2^(L|E|) = Σ_s c_s (2^L)^(|E|−s).

The division is exact and c_s≤2^n<2^L, so summing the recovered radix digits returns the independent-set count. Isolated original graph vertices remain in n, even if omitted as empty constraints, since the identity on the original row inventory includes their Fourier coordinates. Construction, count bit length, and decoding are polynomial. Guessing a raw pair and checking the target establishes membership in #P.

To enforce row scope three simultaneously, split each original row into one fresh row per edge-column incidence. Link consecutive copies of the row by new columns having fixed ones on the two copies and zero elsewhere. The y bits on these links can realize exactly every even discrepancy among the copies, and uniquely: the links form a path, whose incidence vectors are independent and span the even-parity subspace. Each fresh row sees one original edge column and at most two links. Thus projecting solutions onto original column variables is a bijection if links have no declared private bit; if every column is declared to have one private bit, make each link's bit unused and divide the reported count by the known factor 2^(number of links). Alternatively a non-dummy bit can be incorporated with a known local scaling only after rechecking the linkage; it is not needed here. The same one-query radix decoding then applies.

Run `python experiments/private_scope_two_counting.py`. It checks 182 seeded graph counts against both independent Fourier and raw output convolution, and compares 50 small row-split examples including the unused-bit multiplicity.
