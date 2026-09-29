# ASM_NKLEMMA — the exact NK / radii-polynomial lemma implemented by asm_nk_check.py
(item asm-nk-lemma, prefix asm_nklemma_; pure mathematics, nothing run)

## 1. Setting
X, Y real Banach spaces (X = ASM_YNORM X with w_Om = 1, w_D = 1 per ASM_NORM; Y = ASM_YNORM Y1-Y6).
U ⊂ X open, F: U -> Y of class C^1 (Fréchet), F contains the Im phase row (ASM_NORM Prop 3/4).
xbar ∈ U, A ∈ L(Y,X). Norms: ||A|| = ||A||_{Y->X}; ||M|| = ||M||_{X->X} for M = I - A DF(xbar).

## 2. Lemma (NK-R). Hypotheses
 (H0) Closed ball B̄(xbar, r*) ⊂ U, for some r* > 0.
 (H1) A is injective.
 (H2) Y0 >= ||A F(xbar)||_X  (the harness uses Y0 := ||A||·||F(xbar)||_Y, which is admissible).
 (H3) Z0 >= ||I - A DF(xbar)||_{X->X}, and Z0 < 1.
 (H4) ||DF(x) - DF(xbar)||_{X->Y} <= Lip·||x - xbar||_X for every x ∈ B̄(xbar, r*)
      (only the CENTRED bound is needed). Set Z2 := ||A||·Lip (or any Z2 >= sup ||A(DF(x)-DF(xbar))||/||x-xbar||).
 (H5) There is r0 ∈ (0, r*] with p(r0) := Y0 - (1-Z0) r0 + (Z2/2) r0^2 < 0, AND Z0 + Z2 r0 < 1.

Conclusion. F has exactly one zero x* in B̄(xbar, r0); ||x* - xbar||_X <= r0. It is also the only
zero in B(xbar, ρ) for every ρ <= r* with Z0 + Z2 ρ < 1, i.e. for ρ < min(r*, (1-Z0)/Z2).
With ASM_NORM Lemma 1: |Om* - Om_bar| <= r0/w_Om, so St* ∈ (Om_bar ± r0/w_Om)·St_scale/(2π),
St_scale = D/U = 2 in the spec_core nondimensionalization (St = Om/π).

## 3. Proof
T(x) := x - A F(x) on B̄(xbar,r*). DT(x) = [I - A DF(xbar)] + A[DF(xbar) - DF(x)], so by (H3),(H4)
  ||DT(x)|| <= Z0 + Z2 ||x - xbar||.                                             (*)
Self-map: for ||x-xbar|| <= r0, mean value along s -> xbar + s(x-xbar):
  ||T(x) - xbar|| <= ||T(xbar)-xbar|| + ∫0^1 (Z0 + Z2 s r0) r0 ds <= Y0 + Z0 r0 + Z2 r0^2/2 = r0 + p(r0) < r0.
Contraction: for x,y ∈ B̄(xbar,ρ) (convex), ||Tx - Ty|| <= (Z0 + Z2 ρ)||x-y||, and Z0+Z2ρ < 1 by (H5)/choice of ρ.
Banach => unique fixed point x* of T in B̄(xbar,r0); unique fixed point in B(xbar,ρ).
Fixed points of T = zeros of F exactly because A is injective (H1): T x = x <=> A F(x) = 0 <=> F(x) = 0.  ∎
Remarks. (a) Z0<1 alone gives A·DF(xbar) invertible, hence A SURJECTIVE only; injectivity is extra.
Sufficient for (H1): (i) ||I - DF(xbar) A||_{Y->Y} < 1, or (ii) A Fredholm of index 0 (e.g. A = finite block
inverse ⊕ tail inverse, each injective) — then surjective => injective. (b) (H5) second clause holds
automatically when r0 < (1-Z0)/Z2, which is true for any r0 in the negative set of p below the vertex;
the smaller root r_- = ((1-Z0) - sqrt(disc))/Z2 < (1-Z0)/Z2 when disc > 0.

## 4. Audit of asm_nk_check.py against the lemma
- Implements: Y0 = ||A||·||F||, Z2 = ||A||·Lip, p, disc > 0, r0 = r_-(1+1e-6), rigorous p(r0) upper < 0, rstar = (1-Z0)/Z2. OK.
- NOT asserted: Z0 + Z2 r0 < 1 (H5 second clause). Holds since r0 ≈ r_-(1+1e-6) < vertex whenever disc is not
  tiny; but should be asserted in interval arithmetic (needs (1-Z0-sqrt(disc))(1+1e-6) < 1-Z0, i.e. fails only if
  sqrt(disc) < ~1e-6(1-Z0)). Recommend a new asm_ file adding the assertion; no run needed (arithmetic).
- NOT encoded: (H0) r* input (r_max_request is read by nothing — should be r* and must satisfy r0 <= r*, and the
  printed uniqueness radius should be min(r*, (1-Z0)/Z2)); (H1); that Lip is valid on B̄(xbar, r*); optional
  direct ||A F(xbar)|| input.
- St: harness uses St = St_scale·Om/(2π); correct value St_scale = "2" (ASM_NORM), indicative JSON wrong ("1").

## 5. Hypothesis -> certificate map
| Hyp | Quantity | Supplying certificate | Status |
|---|---|---|---|
| xbar | numerical orbit (spectral, phase-normalized) | spec_orbit (forward) | MISSING (run withdrawn/REJECTED) |
| H0 | r* with B̄ ⊂ U (Om>0, D-param domain) | trivial once r* <~ 1e-3 and Om_bar ≈ 0.45 | PROVED-TRIVIAL given xbar; must be stated in cert |
| H1 | A injective | A structure (ccert/nk_ block form) + Fredholm index 0 (ASM_NORM H1, tied to N5.7) | MISSING |
| H2 | ||F(xbar)||_Y (interior + tail + DtN/exterior) | residual cert (spec_/tail_/D3_EXTERIOR); ASM_WRES target <= 7.6e-10 (1.9e-10) | MISSING (no residual data; D3 exterior restatement MISSING) |
| H2/H3 | ||A||_{Y->X} | ccert_/nk_ + asm_schur closure | MISSING; ASM_N57 shows ||A|| = ∞ in current X/Y -> norm redesign (R-a/R-b) required FIRST |
| H3 | Z0 | Schur closure (asm_schur: d = joint Q coercivity MISSING; θ<1 needs k0 >~72 or g_B < 0.96 at 48) + ccert_ finite block | MISSING |
| H4 | Lip on B̄(xbar,r*) | ASM_YNORM: Lip = max(1+l1+m1, l2+m2, 1)+L_ext+L_mix (formula PROVED, centred) | PARTIAL: l1 ESTIMATED, l2 INDICATIVE, m1,m2,L_ext,L_mix MISSING. Note: bilinear interior part is x-independent, so centred bound holds on any ball; DtN Om-dependence needs bounds uniform for |Om-Om_bar| <= r* |
| phase | Im phase row in F, square system at fixed Re | ASM_NORM Prop 3/4, forward 'fixRe' | FLAG: forward confirmation MISSING |
| St | |Om-Om_bar| <= r0/w_Om | ASM_NORM Lemma 1 | PROVED (requires Om_weight = w_Om used for A, Z0, Lip) |
| consistency | same X,Y norm in ||A||, Z0, Lip, ||F|| | ASM_YNORM + asm_schur caveat 3 (§9.1 norm <= X) | OPEN |

## 6. Summary
The lemma and proof are complete [PROVED]. The harness is a correct instance of it except two unasserted items
(Z0+Z2 r0 < 1; r0 <= r*) and two unencodable hypotheses (A injective; Lip valid on the ball). Every numerical
input is MISSING; the blocking one is ||A||_{Y->X} (infinite in current norms, ASM_N57). No MORNING_RUNS entry
proposed: per the user's directive, computation is handed over only when absolutely sure, with referee agreement,
that it closes a gap — none here does.
