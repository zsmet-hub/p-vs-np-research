# Exact collision histograms and fixed-order state growth

These are separate restricted results for synthetic Boolean systems. Neither bears on unrestricted polynomial time.

## Weighted affine shift histogram

Given weighted affine forms $f_i(x)=L_i x+b_i$ over GF(2), define $Q(A)$ as the number of $N$-bit inputs for which all forms in nonempty $A$ agree. Stacking the differences to one member of (A) gives a linear system. If inconsistent the count is zero; otherwise it is $2^{N-r}$ for coefficient rank $r$. The exact number $E(A)$ of inputs for which $A$ is one entire equality class satisfies $Q(A)=\sum_{B\supseteq A}E(B)$: for any matching input there is exactly one maximal class containing $A$. Subset inversion gives (E); add it to the histogram bin equal to the sum of the weights of $A$. Histogram counts sum over all exterior inputs (divide by $2^N$ to average); they do not count empty bins.

For a quadratic center/exterior shift, suppose there are $g$ verified center types. The center-to-exterior linear map depends only on type, and each center-pair coefficient depends only on the pair of types. With $k_i$ selected centers of type $i$, the linear term depends on $k_i\bmod 2$, within-type pair term on $\binom{k_i}{2}\bmod 2$, and across-type terms on $k_i k_j\bmod 2$. Thus residues modulo four suffice. Aggregate binomial weights for each residue by a four-state counting recurrence, multiply type weights, and run the weighted inversion on at most $4^g$ representatives. This is polynomial for fixed $g$ in the explicit encoded input size, including the $O(h+N)$-bit counts for $h$ listed centers. No such claim is made if $g$ grows or if $h$ is encoded in binary and counts are required explicitly. Arbitrary explicit center forms require exponentially many subset tests in this implementation, not a lower bound on all algorithms.

Reproduce: `python experiments/affine_collision_histogram.py`. The six-center fixture has 64 subsets compressed to 12 forms. It compares the complete compressed histogram against all 1,024 uncompressed state/exterior pairs.

## Two separations for a fixed reading order

Take $r$ prefix bits $p_i$, then suffix bits $z_i,w_i$, with a fixed homogenizing bit $y=1$. Each family retains equations $y(z_i+w_i)=0$, so all prefixes share the suffix chart $w=z$. The first family adds $\sum_i p_i z_i=0$. Every prefix extends with $z=0$; distinct prefixes differ as suffix functions by choosing the unit vector in a differing coordinate. Thus a fixed-order cache representing each different continuation explicitly needs $2^r$ states at this cut, even if it strengthens the suffix chart.

In the second family instead add $uv+\sum_i p_i z_i=0$ and guards $z_i(u+y)=z_i(v+y)=u(b+y)=vb=0$. They imply $uv=0$ (multiply $u(1+b)=0$ by $v$ and $vb=0$ by $u$ and XOR), and each nonzero $z_i$ would force $u=v=1$. Thus only $z=w=0$ survives; exactly four guard assignments survive, independently of $p$. Yet each residual row in the common chart has its own quadratic pivot (one of $z_i u,z_i v,ub,vb,uv$), so the row span contains no nonzero affine polynomial. Equality of spans for two different $p,p'$ would entail the nonzero affine difference $(p+p')\cdot z$. Canonicalizing the row span does not merge them. This is a strict distinction between algebraic span equality and equality of Boolean continuations, not an obstruction to changing variable order or deriving nonlinear consequences.

Reproduce: `python experiments/suffix_state_obstructions.py`. For $r=2,3,4$, both families had (4,8,16) distinct restricted tuples and row spans as predicted. The corresponding distinct continuation counts were (4,8,16) in the first and (1,1,1) in the second. No proof assistant was used.

