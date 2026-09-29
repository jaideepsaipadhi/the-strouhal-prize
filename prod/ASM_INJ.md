# ASM_INJ — injectivity of A (item asm-injectivity, prefix asm_inj_). Pure math, no runs.

Setting. NK (ASM_NKLEMMA) uses T(x)=x-A F(x), A:Y->X bounded, Z0>=||I-A DF(xbar)||_X<1. H1 = A injective.

## Lemma 1 (left-inverse criterion; replaces both (i) and (ii))
Suppose there is a linear D: dom(D)⊂X -> Y with range(A) ⊂ dom(D) and D A = I_Y.
Then A is injective (Ay=0 => y=DAy=0). If also Z0<1, then A is bijective Y->X, with A^{-1}=D, D bounded, and Fredholm of index 0.
Proof. Z0<1 => A DF invertible on X => A surjective. Injective + surjective + bounded => bijective (open mapping). ∎
So H1 needs NO analytic estimate. It needs only that the planned A is an EXACT right inverse of some operator D.

## Lemma 2 (block form)
Let X = X_f ⊕ X_t and Y = Y_f ⊕ Y_t with bounded projections (Fourier/Galerkin splitting k<k0 vs k>=k0; Omega and the phase row are in the f-block).
Let A = [[A_f, 0],[C, A_t]] or [[A_f, C],[0, A_t]] (block triangular: covers Schur coupling and the Omega column), with C bounded.
Then A is injective <=> A_f and A_t are injective, and A has a left inverse D <=> A_f and A_t do. Proof: triangular elimination. ∎
- Finite block: A_f=(L~U~)^{-1} is applied by triangular solves, so it is an exact inverse of the matrix L~U~ (NOT of DF_f) exactly when every pivot is nonzero. It does not matter that L~U~ only approximates DF_f; the approximation error goes into Z0, not H1.
- Tail block: A_t = L_t^{-1}, where L_t is the tail model operator (per mode k>=k0: ikΩ - Oseen/Stokes-type operator with its DtN boundary rows). A_t is injective as soon as it is a genuine solution operator, i.e. L_t A_t y = y for every y in Y_t. That is SURJECTIVITY/solvability of L_t on Y_t. An a priori bound ||x||<=C||L_t x|| is NOT enough, since it gives only that L_t is injective and A_t defined on range(L_t).

## Option (i) does NOT follow from the Z0 bounds
With DA=I: I - DF A = (D - DF) A. Its Y-norm ||(D-DF)A||_Y is a different ("right", Y-side) quantity from Z0=||A(D-DF)||_X. The operators are similar only when A is already invertible, which is circular. So (i) would need a NEW certificate row Z0' := ||(DF(xbar)-D)A||_{Y->Y}<1. That is not needed; use Lemma 1.

## Extra certificate quantities needed (all cheap, structural)
(Q1) FINITE: rigorous nonsingularity of L~U~. Either min_i |U~_ii| > 0 checked in interval arithmetic on the stored factors (L~ unit-diagonal), OR, if A_f is stored as a dense/sparse matrix M rather than applied through the factors, ||I - M B||<1 for some matrix B (e.g. B = DF_f as a matrix, which the ccert_ Z0 finite-block computation already bounds; then M is invertible). The ccert Z0 finite-block bound ||I - A_f DF_f|| <1, if computed on the finite block ALONE (square matrices, no tail coupling), already implies A_f is invertible. A square matrix with a left inverse is invertible, so NO extra run is needed provided the ccert Z0 table reports the block-diagonal finite-block entry separately and <1.
(Q2) TAIL: a proof that L_t is onto Y_t (existence of the mode-k Oseen-periodic solution for each k>=k0, with the X_t bound). This is the existence half of the round-7 tail estimate. D3_EXTERIOR / GALDI_B supply it via the resolvent (ikΩ-L) for Re(ikΩ)≠0 on the exterior domain (Galdi: the Oseen resolvent is an isomorphism for iλ, λ≠0, in the appropriate spaces). To state explicitly: the X_t-to-Y_t spaces in which the round-7 estimate is proved must be ones where Galdi's isomorphism holds, and the estimate must be applied to L_t, not merely as an inequality.
(Q3) STRUCTURE: A as implemented must be block triangular (or diagonal) with respect to the same splitting used in Z0. A dense coupling C with no triangular structure would need Z0' instead.

## Conclusion
H1 holds given (Q1)+(Q2)+(Q3). (Q1) is subsumed by the finite-block Z0 entry, provided that entry is certified separately and is <1. Q2 is a MATH obligation (existence for the tail, citing Galdi), not a computation. No MORNING_RUNS entry.
Status: Lemmas 1-2 PROVED (elementary). Q1: reduction PROVED, value pending the ccert Z0 table. Q2: ARGUED (standard, Galdi), needs a referee check that the round-7 spaces match. Q3: needs confirmation from nk_/ccert_ code conventions (not checked).
