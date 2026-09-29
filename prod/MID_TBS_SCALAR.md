# MID_TBS_SCALAR — scalar rows (phase, amplitude/arclength, drag) in Lemma B1
Item mid-tb-scalar (prefix mid_tbs_). Fixes referee error 3 on mid-trunc-bdry (MIDDLE_LOG l.435).
Pure mathematics. The only thing run was mid_tbs_check.py (sympy/numpy, about 1 s). No MORNING_RUNS entry.

## 0. Setting
P = {|k|<k0, |m|<=M, n<=N} ⊕ scalars. X weight w(k,n,m) = ρ_t^|k| ρ_φ^|m| ρ_x^n g_n(1+m^2) (additive variant as in MID_TBM), with w >= 1.
Every scalar row is a functional ℓ_s of the field unknowns, plus its own scalar unknown. The rows are:
- amp:   Re⟨φ,ω_1⟩ − ε (arclength variant: Re⟨t, X − X_prev⟩ − ds);
- phase: Im⟨φ,ω_1⟩ (ASM form ⟨ω_1, ∂_s ω̄_1⟩);
- drag:  D − 𝒟[ω_0].

Code facts (arclen.py, MACHINERY §68–69):
- φ is the k=1 critical mode.
- t is the steady-branch tangent: k = 0 plus Re.
- the pairings are np.vdot on discrete vectors.
- θ = g(φ) = φ − a sin φ, so g' = 1 − a cos φ (angular.py).

The row contribution of ℓ_s to a Q column e_q is |ℓ_s(e_q)|/w(q). B1 needs this contribution to be zero, or to be bounded in closed form.

## 1. Lemma S1 (time support) [PROVED]
Each scalar functional has k-support K_s:
- K_s = {±1} for amp and phase;
- K_s = {0} for drag and for the arclength tangent;
- K_s ⊂ {|k| <= K̄} for any x̄-built functional ⟨x, ∂_t x̄⟩ or ⟨x, x̄⟩, where K̄ is the harmonic cutoff of x̄.

So if k0 >= max(2, K̄+1), then ℓ_s(e_q) = 0 for every column with |k| >= k0.
This is exactly hypothesis (S) in its time part, and it holds automatically when x̄ ∈ P.
Proof: each functional is a finite sum of pairings over the harmonics in K_s. Distinct harmonics are orthogonal in the time pairing (∫_0^{2π} e^{i(k−k')s} ds = 0). ∎
Consequence: the step "|k|>=k0 hits no P-row" in B1 holds for the scalar rows, and holds EXACTLY (not only through k-diagonality).

## 2. Lemma S2 (coefficient-space pairings: fully supported in P) [PROVED]
Suppose ℓ_s(x) = Σ_q \bar c_q x_q (a Euclidean pairing of spectral coefficients), and supp c ⊂ P. Then ℓ_s vanishes on all of Q, and the scalar rows contribute 0 to ℬ_bdry, Λ̂, Λ^off and 𝒞.
This is the recommended DEFINITION for the continuum NK proof. Any bounded functional is admissible as a gauge row. Its only job is transversality:
- phase: ℓ(∂_t x̄) ≠ 0 (indicative value 0.42, ASM §9);
- amp: ℓ(φ-direction) ≠ 0.
Both conditions are finite-dimensional checks on P. They are already part of N5.0.
Its |·| row norm is bounded by ‖c‖_{w^{-1},∞} := max_q |c_q|/w(q) (the w^{-1}-weighted sup over q ∈ P), since |ℓ(x)| <= max_q(|c_q|/w_q) · ‖x‖_{ℓ¹_w}.

## 3. Lemma S3 (L² / physical-measure pairings) [PROVED, closed form]
Suppose instead ℓ_s(x) = ∫∫ \bar f(s,φ) x(s,φ) dμ, where dμ = J(s)(1 − a cos φ) ds dφ is the physical measure. Here:
- s ∈ [−1,1] is the Chebyshev variable;
- ξ = ξ(s) is affine, so J = (dξ/ds) e^{2ξ(s)} is entire;
- f ∈ P has degree <= N̄ and Fourier band |m| <= M̄.

(a) φ-direction. The measure factor 1 − a cos φ has band 1. So ℓ(e_{k n m'}) = 0 for |m'| > M̄ + 1. If M >= M̄ + 1, then Λ^off_scalar = 0 exactly.

(b) ξ-direction. Let a_j be the Chebyshev coefficients of h := \bar f J restricted to one (k,m). Then

    ∫_{-1}^{1} T_n T_j ds = 1/(1−(n+j)²) + 1/(1−(n−j)²)   if n+j is even, and 0 otherwise.

This identity is sympy-verified for n, j <= 8. It is classical. For n >= 3 it gives

    |ℓ(T_n)| <= 8‖a‖_1/(n² − 4) + 2 Σ_{j>n/2} |a_j|.

If h is analytic in the Bernstein ellipse E_σ with sup |h| <= H_σ, then |a_j| <= 2H_σ σ^{-j}, and

    |ℓ(T_n)| <= 8‖a‖_1/(n²−4) + 4H_σ σ^{-n/2}/(1 − σ^{-1}).

Numerical sanity check on an analytic test weight: the ratio exact/bound is <= 0.137 for 3 <= n < 100. This is VERIFIED only as a check, not as a proof. Hence the scalar contribution to the first entry of B1 is

    ν_s sup_{n>N} |ℓ(T_n)|/(ρ_x^n g_n) <= ν_s [8‖a‖_1/((N+1)²−4) + 4H_σ σ^{-(N+1)/2}/(1−σ^{-1})] ρ_x^{-(N+1)}/g_{N+1}   (N >= 2).

This uses the fact that both factors decrease in n.
It shrinks with N even at ρ_x = 1, when g_n = (1+n)².
It is added to Λ̂-term of B1 as a separate summand; Λ̂ itself (the BC rows) is unchanged.

(c) The drag functional as a wall trace. If 𝒟 is a wall-trace formula, for example ∮ (ν∂_rω + ...) sinθ, it has the BC-row form Σ_p c_p ∂_s^p T_n(−1) = Σ_p c_p (−1)^{n+p}(2/L)^p n^{2p}. It is k-diagonal (k = 0) and φ-band <= M̄ + 1. So it is covered VERBATIM by B1's Λ̂_p construction, with its own constants Λ̂_p^D. No new lemma is needed.

## 4. Lemma S4 (nonlinear scalar rows) [PROVED]
Some scalar rows are quadratic, for example |⟨ω_1, ω_1⟩| or Im⟨ω_1, ω_1⟩. Such a row equals q(x, x) with q bilinear. Then:
- Dℓ(x̄) = q(x̄,·) + q(·, x̄) is supported where x̄ is. S1/S2 apply to it.
- Dℓ(x) − Dℓ(x̄) = q(x − x̄,·) + q(·, x − x̄) enters Z2, not B1.
- In the coefficient pairing, |q(u,v)| <= Σ|u_q||v_q| <= ‖u‖_{ℓ¹_w}‖v‖_{ℓ¹_w}, because w >= 1.
- So the row adds 2ν_s to the Z2 constant.
In the linear forms used in the code (Re/Im⟨φ,ω_1⟩ with fixed φ, and ⟨t,·⟩), Dℓ is constant and the Z2 contribution is 0.

## 5. Restated B1 (scalar part)
Take k0 >= max(2, K̄+1), and M >= M̄+1 in the L² case. Then:
- (i) Coefficient-pairing definition (recommended): the scalar rows add 0 to ‖ℬ_bdry‖ and 0 to 𝒞. Hypothesis (S) of MID_TBM is then a theorem, not an assumption.
- (ii) L² definition: they add the §3(b) term to the n>N entry of the max, and 0 to the Λ^off entry. The drag functional in wall-trace form enters Λ̂_p like a BC row.

## Verified vs estimated
- VERIFIED: the I_nj identity (sympy, n, j <= 8); the numerical bound ratio 0.137 (sanity check only).
- PROVED: S1–S4 and §5.
- GIVEN / MISSING: which definition (coefficient vs L²) the certificate uses (a design decision for nk_/asm_); the constants ‖a‖_1 and H_σ for the actual φ, t and x̄; the exact 𝒟 formula (ASM leaves 𝒟 unspecified).
