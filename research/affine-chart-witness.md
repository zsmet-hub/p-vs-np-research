# Affine chart witnesses without verifier-side elimination

Status: elementary restricted lemma with independent mathematical audit, executable differential checks, and no novelty or P vs. NP claim. No proof-assistant validation. This checks the affine normalization substep only; the table checker still uses its existing span/meet compiler.

## Exact certificate

Suppose A is an explicit m × n binary matrix and b a binary m-vector. Select distinct original row indices J and distinct pivot column indices P, both with r entries. The order of each list binds the indexing of the r × r minor M=A[J,P]. Let F be the increasing complement of P and q=n−r. Supply a shift s in GF(2)^n, a kernel matrix K with q columns, and an r × r matrix H. Check

- s restricted to F is zero and K restricted to F is the q × q identity;
- As=b and AK=0 on every original row, not only J;
- HM=I_r.

Every y in GF(2)^q gives a solution x=s+Ky. Its F-coordinates are y, so the chart cannot overcount. For any solution x choose y=x_F. The difference d=x−(s+Ky) has d_F=0 and Ad=0, hence Md_P=0 and d_P=H(Md_P)=0. Thus the chart cannot undercount. The checked identity forces rank(A)≥r; the q independent kernel columns force rank(A)≤r. For any consistent affine system, choose a maximal nonsingular minor and solve by taking each choice on F as free coordinates; the remaining original equations follow from consistency and row span. Thus a witness exists, not necessarily uniquely in P or J. If r=0 the accepted chart has A=0, b=0, s=0, K=I. If q=0 it proves exactly one assignment. Zero rows and zero variables are included. No inconsistent system can produce a valid positive chart; a separate contradiction witness is needed to certify zero, e.g. a row mask u with uA=0 and ub=1.

The current checker takes full integer-bit-vector columns for easy comparison with the original compiler. A more compact wire representation may omit the fixed blocks and store s_P, K_P and H in r(q+1)+r² bits plus indices and framing. The equivalent checks are A[:,P]s_P=b, A[:,P]K_P=A[:,F], and HM=I_r. For the implemented dense direct check, an upper bound ignoring index format overhead is O(mn(q+1)+r³+n²+1) elementary bit operations, with explicit dimensions charged as part of input size. This does not claim to improve on Gaussian elimination or use less total work: the producer may use elimination, a dense inverse adds space, and valid inputs can admit different charts. It reduces verifier reliance on a shared elimination implementation.

## Reproduction and audit

From the repository root run `python3 proof_engineering/test_affine_chart.py`. Exhaustive n,m≤3 with all raw matrices and right-hand sides: 5,054 systems (3,138 consistent and 1,916 inconsistent), 5,994 accepted charts, 60,348 rejected single-bit mutations, 1,916 rejected inconsistent RHS controls, and 11 rejected malformed or deliberately inconsistent index/ordering cases. Positive control with coherently permuted pivot order passed. The oracle explicitly enumerated solutions using independent parity arithmetic and constructed inverse rows by enumerating tiny pivot images, not the verifier or the existing elimination routine. Tested whether every consistent raw case accepts a witness having exactly the existing compiler's shift and kernel. Measured 0.888 s wall time including shell pipeline in this run, not a scalability benchmark. Independent adversarial review confirmed both directions, rank and degenerate cases, compact wire formula, and the need not to reject an alternative valid chart. No Lean kernel run.

## Next milestone

Try an elimination-free meet witness for independently checked L,R bases. Give common vectors I and explicit complementary vectors X,Y. Verify L=span(I,X) and R=span(I,Y) by certifying both inclusions with coefficient maps. Verify independence of the stacked columns (I,X,Y) via a left inverse. Then uniqueness in their direct sum proves span(I)=L∩R. Check actual supplied basis orientation, basis of outside spans, and split equations before integrating; this is not yet wired into a counter or claimed novel.
