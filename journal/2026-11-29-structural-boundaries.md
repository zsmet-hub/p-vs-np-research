# Restricted results: private columns and fixed-order exact counting

P versus NP remains unresolved. The experiments here are finite controls for scoped statements, not evidence that arbitrary systems share this structure.

- [Private-column rank](../research/private-column-maximum-rank.md): independent column blocks make maximum rank computable by matroid intersection. This bypasses an [exact rank-loss estimator](../research/private-column-rank-screen.md) whose evaluation is #P-hard on some inputs.
- [Two versus three rows](../research/private-column-scope-two.md): target feasibility with at most two touched rows per private column reduces to matching; [three touches can encode 3-CNF](../research/private-column-target-hardness.md). [Exact counting is already hard at two touches](../research/private-scope-two-counting.md), even for an automatically feasible zero target.
- [Affine-fiber streaming](../research/multi-center-marks-and-streaming-fibers.md#streaming-exact-count-after-fixing-a-selector-support): count exactly with small fixed-order states when the residuals compress. The 256-variable example needs two states but supplies no unrestricted bound.
- [Structured defects](../research/bad-star-cluster-and-affine-fibers.md#one-bad-center-gives-a-compound-poisson-dense-count): a single center with atypical columns changes the dense-root law. [A fixed number of centers](../research/multi-center-marks-and-streaming-fibers.md#conditional-marked-law-with-finitely-many-bad-centers) can give jumps of size three. These are model-specific limit theorems, not worst-case guarantees.

The linked notes give direct reproduction commands and distinguish reported, reproduced and unverified claims. The arguments are not certified by a proof kernel.
