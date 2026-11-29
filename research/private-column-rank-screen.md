# A width-sensitive rank screen, with exact-count hardness at column scope two

**Status:** Proofs for a supplied/private-column representation. Independently audited factorization and counting reduction, finite executable checks only. No claim of priority, general quadratic solving, or unrestricted complexity separation.

In the [affine-matrix rank screen](affine-matrix-specialization.md), the rank-loss incidence count at a fixed prefix is the number of pairs (nonzero output-row multiplier λ, x consistent with that prefix) such that λᵀM(x)=0. A sufficiently small count yields a full-rank specialization of the affine matrix M and hence a solution for every target. Previously the exact count enumerated all multipliers. Suppose now that each column j depends on its own explicit block x_j, with no variable shared between columns. Write S_j for the scope of row indices with potentially nonzero entries in column j, including constant entries. Form the graph on row indices connecting every pair in a common S_j.

## Exact width-sensitive evaluation

For each prefix and column, hold λ restricted to S_j fixed. The local equation that the column is killed is a single affine equation in its remaining x_j bits. Its number of solutions f_j is zero, the size of the remaining private block, or half that size, by elementary elimination. Disjointness gives the exact count Z of all pairs including λ=0 as

    Z = Σ_λ ∏_j f_j(λ restricted to S_j).

In this sentence, block size means the number of assignments, not its bit dimension. If D bits remain free, λ=0 contributes exactly 2^D. Thus nonzero incidence is Z−2^D. Using any supplied valid induced-width-w elimination order, eliminate one binary multiplier at a time, multiplying tables containing it and summing over its two values. Each resulting table uses at most w variables, each evaluation sees at most w+1, and initial scopes are cliques. This is standard [bucket elimination](https://doi.org/10.1016/S0004-3702(99)00059-4). All weights and counts fit in O(m+d+1) bits (intermediate factors count assignments to some subset of the original m+d bits); explicit arithmetic and prefix re-evaluation cost 2^(w+1) times a polynomial in input length. No decomposition discovery assumed. At each prefix the sufficient test is Z<2^(D+1). The conditional-count choice from the preceding note therefore yields a deterministic full-rank specialization without enumerating 2^m multipliers if the supplied width is small. It may decline even if a witness exists.

## Exact-count obstruction at column scope two

Reduce from counting all independent sets of an n-vertex graph G. For each edge ij use L=n+1 copies of the same two-row affine column. Each copy has a fresh private bit u, row i entry 1+u, row j entry u. For λ_iλ_j=00 the local count is two, for 10 or 01 it is one, and for 11 it is zero. The surviving λ are precisely the independent sets. If c_s counts those sets with s edges crossing from the set to its complement, then

    Z = Σ_(s=0)^|E| c_s B^(|E|−s),   B=2^L.

Every c_s is at most 2^n<B. Recover #IndependentSet by summing the base-B digits of Z; one exact incidence query suffices since the omitted zero-multiplier contribution is 2^(L|E|). Construction, answer length, and decoding are polynomial. Membership of nonzero incidence in #P follows by guessing the pair and checking every column. This gives #P-hardness under polynomial-time counting reductions via [Valiant's monotone 2-CNF count](https://doi.org/10.1137/0208032), and in particular a one-query metric reduction from #IndependentSet. Two-row scope does not imply bounded interaction width.

The hardness also survives requiring that the sufficient test pass: remove isolated graph vertices first and multiply the decoded count by two for each one removed (a graph with no remaining edge is handled directly). Then every nonempty independent set has at least one crossing edge, so its probability over private bits of killing all columns is at most 1/B. The total nonzero bad density is at most (2^n−1)/B<1/2 with n the remaining vertex count. Yet extracting the exact count remains hard. In fact these reduction instances have an easy explicit full-rank witness: pick each private bit as needed so the columns include every coordinate vector. Thus this is hardness of computing the exact estimator, not of finding a specialization, solving the original systems, or even deciding the threshold.

Run `python experiments/private_column_screen.py`. The fixture compares exact conditional partitions with enumeration, verifies radix decoding over seeded graph instances, and tests a width-one, 40-row matrix with 279 private bits, checking the produced specialization by separate Gaussian rank computation.
