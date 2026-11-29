# Counting quadratic fiber sizes at fixed output width

Let $q(t,x)$ be an explicitly given quadratic map from $h$ center bits and $n$ exterior bits to $m$ output bits, all over GF(2). For each exterior assignment $x$, count the nonempty fibers of $t\mapsto q(t,x)$ by their sizes. The goal is the **sum of these histograms over all** $x$, not a table with one row per $x$. Arbitrary coefficients, terms purely in the exterior bits, and offsets are allowed.

**Restricted result.** For fixed $m$, the histogram is computable in polynomial bit time, even when the number of centers and the joint rank of their exterior maps grow. This is an exact algorithm, not a claim about a sequence with growing $m$ or about general SAT. Classical background on quadratic Walsh amplitudes: [Carlet's treatment, Section 5.2](https://www.math.univ-paris13.fr/~carlet/book-fcts-Bool-vect-crypt-codes.pdf). The derivation below supplies the restricted result; no novelty claim is made.

## Reducing one Fourier coefficient

For each nonzero character $\lambda$, define
$$W_\lambda(x)=\sum_t(-1)^{\lambda\cdot q(t,x)}.$$
A quadratic center-center monomial of coefficient one allows a decomposition $uv+u A+v B+C$, where $A,B$ are affine in the surviving variables and $C$ is quadratic. Summation over the two chosen bits is exactly $2(-1)^{C+AB}$: the $u$ sum vanishes unless $v=A$. This identity works also when $A$ and $B$ share variables, reducing squares as Boolean identities. Repeat until no center-center monomials remain. Each remaining center bit multiplies the sum by two if its affine coefficient in $x$ vanishes, and by zero otherwise. We obtain
$$W_\lambda(x)=M_\lambda a_\lambda(x)\chi_\lambda(x),$$
where the positive amplitude $M_\lambda$ is a power of two fixed by the number of eliminated pairs and unpaired bits; $a_\lambda$ is the indicator of a conjunction of affine equalities; and $\chi_\lambda=(-1)^{s_\lambda(x)}$ for a quadratic polynomial $s_\lambda$. The list may have redundant or contradictory equalities. Neither is a problem.

## Recovering the joint profile without independence

Write $K=2^m-1$. Compute the $3^K$ moments obtained by choosing one factor from $1,a_\lambda,a_\lambda\chi_\lambda$ for each $\lambda$, multiplying and summing over all $x$. Each moment is a single degree-two exponential sum over an affine solution space. Eliminate affine equalities by substitution (or return zero when inconsistent). Each eliminated exterior bit is determined uniquely by the remaining bits. Then use the same bit-pair identity and account for free bits. No sum over all exterior assignments occurs in this step.

For each profile of signs $0,+,-$, expand the product of indicators $1-a_\lambda,(a_\lambda+a_\lambda\chi_\lambda)/2,(a_\lambda-a_\lambda\chi_\lambda)/2$ respectively. Its sum gives the exact number of exterior assignments having that full sign profile. Thus joint sign correlations are retained; treating them as independent would not be valid. For a fixed profile, determine the fiber count of each output by Fourier inversion:
$$|\{t:q(t,x)=y\}|=2^{-m}\sum_\lambda(-1)^{\lambda\cdot y}W_\lambda(x),\qquad W_0(x)=2^h.$$
For a nonempty fiber add the profile's exterior count to the corresponding bin.

With explicitly listed variables, a degree-two polynomial needs only $O((h+n)^2)$ Boolean coefficients even when pair elimination densifies it. There are $3^K$ polynomial-time moments and at most $6^K$ moment terms in the profile pass; recovery costs another $O(3^K4^m)$ integer operations. Intermediate integers need $O(n+h+K+m)$ bits, and output count integers are at most $2^{h+n}$ for nonempty bins. There is no exponential preprocessing in $h$ or $n$ at fixed $m$; the enormous dependence on output width remains. If the variable counts are given in binary with huge implicit unused populations, explicit counts can themselves exceed polynomial size in the compressed input. No theorem-prover check was performed.

## Reproduction and nonoverlap

Run the standalone [small-output histogram fixture](../experiments/small_output_quadratic_histogram.py). It compares the exact algorithm with exhaustive center/exterior enumeration on seeded systems and a 420-bit synthetic instance with a closed-form answer. The width restriction is different from center-type symmetry or the common exterior difference-map rank. For example, the scalar $q(t,x)=t\cdot x$ with $h=n$ has stacked difference-map rank $n$, yet its histogram follows from the one-character method: $x=0$ gives one fiber of size $2^h$, and each other $x$ gives two fibers of size $2^{h-1}$.

