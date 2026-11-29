# Difference-map rank and a variable-order stress test

Two independent restricted results supplement the [collision and fixed-order note](affine-histograms-and-fixed-order-obstructions.md). Neither is a claim about the complexity of unrestricted feasibility.

## Difference-map rank

For weighted affine forms $f_i(x)=A_ix+b_i$, translate the outputs at each $x$ by $f_0(x)$ without changing any fiber. Let $D$ stack $B_i=A_i+A_0$, and let $c_i=b_i+b_0$. Changing the reference does not change the row span: each new pairwise difference is a sum of two old ones, and conversely. The normalized tuple factors through $D$. It cannot factor through a linear quotient of rank less than $r=\operatorname{rank} D$, since comparing to $x=0$ forces the quotient's kernel to lie in $\ker D$. This is a lower bound on linear representations of the normalized tuple, not on computation of the histogram alone.

Select $r$ independent columns $J$ of $D$. For every compressed exterior vector $y\in\mathbb F_2^r$, evaluate all $B_i[:,J]y+c_i$, combine weights by equality, count the resulting weight classes, and finally scale all counts by $2^{N-r}$ where $N$ is the original exterior dimension. Output coordinates may themselves be compressed by an injective projection on the span of all columns of $B_i[:,J]$ **and all offsets** $c_i$. Omitting the offsets from this span is unsafe; the fixture includes a destructive control. If offsets separate into distinct cosets of the span of the image subspaces, those groups never collide and may be handled with separate reference forms and ranks. For $R$ explicitly supplied forms, this uses $2^r$ grouping passes after binary linear algebra, with polynomial bit-time per pass in the explicit encoding. It also composes with the modulo-four type compression of the previous note.

Small rank of each individual form does not bound the joint rank: the rank-one forms $x\mapsto (t\cdot x)v$ for all $t$ and any fixed nonzero $v$ give joint rank $N$. The [fixed-output-width method](small-output-quadratic-histograms.md) shows that high joint rank need not itself prevent an efficient histogram algorithm if the forms come from a quadratic map in the center state.

Reproduce with [the inline fixture](../experiments/affine_difference_rank_histogram.py): the six-center example compresses 64 subsets to 12 weighted representatives and the exterior dimension from five to two. It checks subset inversion, direct enumeration, rank-zero offsets, rank-one constituent maps of larger joint rank, and 100 seeded small cases.

## Explicit interleaving of the two obstruction families

Use the two preceding fixed-order systems with prefix variables $p_i$, twins $z_i,w_i$ and selector $y$ (fixed here). In the guarded case read $b,u,v$ first. In both cases read each block as $z_i,w_i,p_i$. For $r\ge3$, the exact peak counts of the same affine-fiber and residual-tuple representation are:

| Family | Fixed $y$ | Peak | Root count |
|---|---:|---:|---:|
| Matching | 1 | 4 | $M_r$ |
| Matching | 0 | 4 | $2^rM_r$ |
| Guarded | 1 | 3 | $4\cdot2^r$ |
| Guarded | 0 | 7 | $2^{r+1}(M_r+2^r)$ |

Here $M_r=2^r+(2^r-1)2^{r-1}$ is the number of $p,z$ pairs of inner product zero. In the matching family the only information carried between blocks is completed parity; within a block there is also the active $z_i$ (and the forced or free twin). Both parities have accrued by the second block, and both values of its $z_i$ extend when another block follows. At $y=1$ all valid guard prefixes force $z_i=w_i=0$ and exactly three distinct guard residual patterns survive the guard boundary. At $y=0$, guard choice $u=v=0$ leaves the matching instance with two choices for $b$, and choices $(0,1),(1,0)$ each force $z=0$, leaving $p,w$ free and just one choice of $b$. Choice $(1,1)$ is infeasible, but this counter can carry one state for it until it sets the last $z_i$ to zero and observes the contradiction. These three nonzero guard patterns are distinct on the open suffix during the second nonfinal block, giving the peak seven. The smaller-$r$ peaks are in the fixture.

Reproduce with [the standalone counter](../experiments/interleaved_affine_suffix_orders.py). It compares both orders against brute force on 16 small fixed-support systems. At $r=64$, using the blocked order refused cap 512 in all four cases; all four interleaved runs completed at their exact caps and refused at one below. This is not an algorithm for general order selection. No proof assistant was run.

