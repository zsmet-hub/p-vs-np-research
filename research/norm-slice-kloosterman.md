# Exact fibers of the quadratic norm on an affine half-space

The [rank-threshold construction](quadratic-rank-fibers.md) misses exactly one output on a half-space. Its other fibers are not merely positive: their exact sizes are binary Kloosterman sums. This is an arithmetic description of a specific example, not an unrestricted feasibility algorithm or a novelty claim.

Let $q=2^m$, $E=\mathbb F_{q^2}$, $F=\mathbb F_q$, and $N(x)=x^{q+1}$. Each nonzero binary linear functional on $E$ has the form $\ell_s(x)=\operatorname{Tr}_{E/\mathbb F_2}(sx)$ for $s\ne0$, by nondegeneracy of the field trace pairing. Write $n_\epsilon(y)=|\{x:N(x)=y,\ \ell_s(x)=\epsilon\}|$. Set $\psi(a)=(-1)^{\operatorname{Tr}_{F/\mathbb F_2}(a)}$ and $K(z)=\sum_{t\ne0}\psi(t+z/t)$. Then
$$n_1(0)=0,\quad n_0(0)=1,\qquad n_\epsilon(y)=\frac{q+1+(-1)^{1-\epsilon}K(N(s)y)}2\quad (y\ne0).$$

## Direct field proof

Set $w=sx$ and $z=N(s)y$. If $\ell_s(x)=1$, the relative trace $a=w+w^q\in F$ has absolute trace one, so $a\ne0$. With $N(w)=z$, $w$ satisfies $T^2+aT+z=0$. Dividing by $a^2$ gives the Artin–Schreier equation $u^2+u=z/a^2$. On $F$ the image of $u\mapsto u^2+u$ is exactly the trace-zero hyperplane (its kernel has size two and its image is trace zero). Therefore the original quadratic is irreducible over $F$ iff $\operatorname{Tr}(z/a^2)=1$. In this case its two roots in $E$ are conjugate and both have the prescribed trace and norm. In the split case its roots lie in $F$ and have relative trace zero in $E$, so neither qualifies.

Changing $t=a^2$ preserves absolute trace. Thus the desired count is twice the number of $t\ne0$ with $\operatorname{Tr}(t)=\operatorname{Tr}(z/t)=1$. Expand the two trace-one indicators and use $\sum_{t\ne0}\psi(t)=\sum_{t\ne0}\psi(z/t)=-1$ for $z\ne0$. This gives $(q+1+K(z))/2$. The norm fiber at nonzero $y$ has size $q+1$, giving the complementary formula for $\ell_s=0$. The zero case is the singleton $x=0$.

## Quantitative consequences

The [even-characteristic proof of the Weil bound](https://kconrad.math.uconn.edu/articles/kloosterman.pdf) gives $|K(z)|\le 2\sqrt q$ for $z\ne0$. Hence every nonzero output fiber lies within $\sqrt q$ of $(q+1)/2$ in either half-space. This is much stronger than the rank-only lower bound of two for the half missing zero at large $q$. Changing the nonzero normal $s$ merely permutes nonzero targets.

By additive-character orthogonality, $\sum_{z\in F}K(z)=0$ and $\sum_{z\in F}K(z)^2=q(q-1)$: in the squared expansion only ordered pairs with equal inverse coordinates survive summation in $z$. Since $K(0)=-1$, the sum of squared discrepancies from $(q+1)/2$ over the nonzero targets, on either half, is $(q(q-1)-1)/4$. This needs no Weil bound. Here the fiber formula follows from quadratic factorization, not empirical tests.

Reproduce with the [exact fixture](../experiments/norm_slice_kloosterman.py), using the finite-field operations from the original norm test. It tests all dual normals for $m\le4$, deterministic subsets at $m=5,6$, and compares both halves at every nonzero target. Character-sum identities and the inequality are also checked exactly on the finite cases. No proof assistant was run.

