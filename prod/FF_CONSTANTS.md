# FF_CONSTANTS — rigour audit of the exterior / k = 0 constants (ff_, Sept 25)

Scope: K_ext(25), η_in, the Lemma C tail sum, b_in = 29.3, ‖L₀⁻¹‖ ≲ 52 + 70A₁², G_s = 2.84, Y₀ = 12.8.
Method: mathematics only. The only computation was a few-second closed-form/quadrature check
(c₁ exact, K_ext integral, Y₀ at ν = 0.04, explicit tail resolvent). No MORNING_RUNS entry is proposed (see §8).

Verdict up front: **none of the seven constants is rigorous today.** Two are formula errors (fixed below),
one is a structural misplacement (A₁² term), the rest are floating-point / wrong-ν / grid-sup estimates.

## 0. Provenance and the Λ-fix question
- omann.py's Λ fix (exact |m| multiplier, `fix=True` default) is dated 03:18. d3q13.py (source of b_in, η) is dated 03:55,
  and B_ROUTE.md (table) 03:58. **b_in and η were computed on the Λ-fixed operator.** No recompute is needed for that reason.
  G_s, ‖U‖, ‖ω‖ are labelled "Λ-fixed mean flow" in CRUSH2; accepted.
- **But every constant is at Re_c = 46.34–46.37 (ν = 0.0431), not at Re = 50 (ν = 0.04),** and about the STEADY/MEAN
  flow at Re_c, not the orbit's mean flow v̄₀ at Re = 50. That is the real defect, not the Λ fix.

## 1. K_ext(25) = 2.4 (Lemma A) — formula OK as arithmetic, lemma NOT rigorous
Arithmetic check: (2π)⁻¹√(ν/R₀)·4/(2c₁) = 2.41 (ν = 0.0431), **2.18 at ν = 0.04, Ω = 0.3825**.
Exact c₁ = Re√(k² + iΩ/ν) − k = 0.005845 (ν = 0.04) vs the approximation νΩ² = 0.005852 (upper, so the approx is on the
wrong side by 0.1%; use the exact value). Doing the 1-D integral exactly instead of √s/(s−R₀/2) ≤ 2/√R₀:
**K_ext(25) = 0.82 (ν = 0.04)**, 0.74 (R₀ = 50), 0.65 (R₀ = 100). So the crude bound overstates by 2.7×.

Non-rigorous steps (each must be fixed before the number means anything):
1. **Decay hypothesis on v̄₁ beyond R₀** (|v̄₁| ≤ A₁ e^{−c₁(r−R₀)} in a strip of width 2√(νr), faster outside).
   c₁ is the Oseen rate about the FREE STREAM. v̄₁ is a harmonic of the orbit about v̄₀, which has a wake deficit
   ~ D/√(4πνr) (0.2 at r = 100). Nothing proves the Oseen rate or the strip. Fix: this must be an OUTPUT of the
   exterior part of the certificate (the X-norm weight W^p gives |v̄₁| ≤ ‖v̄₁‖_X W^{−p}, algebraic, not exponential).
   With algebraic decay W^{−p} the integral must be redone; with p = 3 (ASM §8.4 weights) it still converges.
2. **Reynolds stress uses ∇v̄₁, not v̄₁.** F = −⟨(v₁·∇)v̄₁⟩ (or its curl in ω-form) is bounded by A₁·sup|∇v̄₁|, not A₁².
   The lemma needs A₁·A₁′ with A₁′ = sup_{r≥R₀}|∇v̄₁| (Oseen scaling: A₁′ ≈ k·A₁ = 12.5 A₁ across the wake!). This alone
   can multiply K_ext by up to ~12. **Must be fixed**; the weighted-∇ω X-norm of ASM §8.4 supplies A₁′.
3. **Only valid for |x| ≤ R₀/2 = 12.5.** The certificate domain reaches r = R. For R₀/2 < |x| the 1/(s − R₀/2) bound
   fails (kernel singular at the source). Fix: split |x−y| < 1 (use the local L¹-integrability of the 2D kernel,
   (2π)⁻¹∫_{|z|<1}|z|⁻¹ = 1) and |x−y| ≥ 1; the bound then holds for all x with (s − R₀/2) replaced by max(1, s − |x|).
4. **Kernel constant.** "Potential part ≤ (2π)⁻¹|z|⁻¹" and "wake part ≤ e^{−kR₀/2}" are stated, not proved, for the
   2D Oseen tensor (Oseen 1927 / Galdi Ch. VII give explicit forms). Needs a cited explicit bound, incl. the √ prefactor
   of the wake part and the case x lateral (not strictly upstream) to y.

## 2. The A₁² term in ‖L₀⁻¹‖ — STRUCTURAL ERROR
L₀ is the k = 0 diagonal block, linearised about v̄₀ only. It contains no v̄₁, so ‖L₀⁻¹‖ has **no A₁ dependence**.
The coupling k = 0 ↔ k = ±1 is LINEAR in v̄₁ (entries ±(v̄₁·∇)· + (·∇)v̄₁) and lives in 𝔒 / the coupled block (ASM N5.1).
A₁² appears only in the Schur product 𝔒₀₁ L₁⁻¹ 𝔒₁₀, i.e. as K_ext·A₁·A₁′ · ‖L₁⁻¹‖ · b_in — **the factor ‖L₁⁻¹‖ is missing**
(indicative b₁ ≈ 18, so "70A₁²" → ~1300 A₁A₁′-scale terms). Correct statement:

  ‖L₀⁻¹‖ ≤ b_in/(1 − η_in)   (pure k = 0 exterior truncation; this is Lemma C + D3),
  exterior part of the 0↔1 coupling: bounded in Z₀ of the coupled certificate by K_ext(R₀)·(A₁ + A₁′)·b_in·(...),

and since round 7 (coupled certificate on k < k₀) the 0↔±1 coupling in r < R is inside the coupled block; only r > R
remains, which is ASM N5.6's [MISSING] "exterior argument for the coupled operator". Lemma A (fixed per §1) is the
k = 0 ← ±1 entry of that; the k ≥ 1 ← 0, 2 entries are still unwritten.

## 3. η_in = 0.13 and the Lemma C tail sum — NOT rigorous
- 0.13 = ‖T_200 − T_103‖/b_s from floating-point dense inverses (np.linalg.inv, no residual bound), row-sums in d3q13's
  ad hoc weights (so = 1/(r log(e+r)), W^{a}/log; sd = W^{−4}), which are **not** the NK X/Y norms of ASM §2.
- **Tail sum.** CRUSH2 uses 0.13·Σ_j 2^{−j/2} = 0.44 (asymptotic ratio 0.71), but the MEASURED ratios are 0.82, 0.77.
  Using the measured 0.82 gives 0.13/(1 − 0.82) = 0.72 and b_in/(1−η) = 29.3/0.28 = **105**, not 52. Using the proved
  O(R^{−1/2}) rate requires the constant C_C explicitly; with only the rate, the tail sum is not bounded.
- **Lemma C's multipole sum 1.2e-3 is a ROW residual**, not an η. To make η: η ≤ ‖T_R‖·(row residual in the Y-norm of
  the outer rows) — Neumann-series form ‖(T + Δ)⁻¹‖ ≤ b/(1 − b‖Δ‖). With b ≈ 30, ω-row part: 30·1.2e-3 = 0.036 (fine,
  at z = kR = 12.5·200 = 2500, even smaller: 24⁵/(4·2500³) = 1.3e-4 → 0.004). The ψ-row part (non-harmonic companion,
  O(R^{−1/2})) has NO explicit constant: fix = compute ∫_R^∞ (R/s)^{|m|} s|ω_m(s)| ds for e^{kx}K_m(kr) in closed form
  (Laplace/Watson asymptotics of K_m give ≤ (2/π)^{1/2}·Γ-type constant·(kR)^{−1/2}); that is pure analysis, open.
- Also the |E_m| bound dropped the 13m²/8 z^{−3} term and the m⁴/4 z^{−5} term; harmless (< 1%) but must be kept.
- Rigorous form, then: η_in = b_in·(ε_ω + ε_ψ(R)) with ε_ω ≤ Σ_{m≤M}(m⁴/4 + 13m²/8 + m⁴/(4z²))/z³ and ε_ψ(R) ≤ C_ψ (kR)^{−1/2};
  the doubling sum is then NOT needed (single truncation at one R, no extrapolation).

## 4. b_in = 29.3 — NOT rigorous (INDICATIVE)
Floating inverse at Re = 46.367 (not 50), FD operator (not spectral, ASM N5.2), steady base flow at Re_c (not v̄₀ at 50),
d3q13 weights (not X/Y). Rigorous replacement: it is exactly the k = 0 row of the coupled certificate (ccert_/N5.1) in
Fix(S) at ν = 0.04, with the Higham-γ defect bound of d5fast. No separate run should be made for it.

## 5. G_s = 2.84, ‖U‖ = 1.18, ‖ω‖ = 6.35 — NOT rigorous
Grid maxima of FD fields of the steady/mean flow at Re_c. A sup over nodes is not a sup over the domain; wall vorticity
is under-resolved at 64×48. Required: sup over (x, t) of the ORBIT U(t) = e₁ + Σ v̄_k e^{iks} at ν = 0.04, from the
spectral x̄ with a derivative (Bernstein/Lipschitz) enclosure between nodes. This is a finite evaluation of x̄ (spec_),
cannot be done before x̄ exists. Note sup_t of the orbit exceeds the mean-flow values (oscillation adds ~2Σ|v̄_k|).

## 6. Y₀ = 12.8 — formula verified; constant and closure made explicit
Arithmetic: 1.18·√(2.84/0.0431) + 6.35/2 = 12.75 ✓. **At ν = 0.04 with the same (Re_c) field values: 13.12**, k₀ = 35
(Ω = 0.38249); the NK_ASSEMBLY threshold for k₀ = 36 is Y₀ < 13.77 — margin 0.65, entirely inside the unverified
field sups of §5.

Derivation made explicit (replaces "(1 + O(δ⁻¹))"). With a = ‖v‖, g = ‖∇v‖, φ = ‖f‖ (L² velocity):
  real part:  νg² ≤ G_s a² + φa;  imaginary part: kΩ a² ≤ φa + ‖U‖_∞ g a + ½‖ω_U‖_∞ a².
Then g ≤ √(G_s/ν) a + √(φa/ν), and ‖U‖√(φa/ν) ≤ ε a + ‖U‖²φ/(4εν). Hence, for μ = kΩ − Y₀ > ε > 0,

  **‖(ikΩ − L)⁻¹‖_{L²→L²} ≤ (1 + ‖U‖²_∞/(4εν)) / (μ − ε),  optimal ε = √(c² + cμ) − c,  c = ‖U‖²/(4ν).**

With c = 8.70 (ν = 0.04): k = 36 → **85**, k = 37 → 34, k = 40 → 8.2, k = 45 → 2.5. The old implicit "1/(kΩ − Y₀)"
(≈ 1.5 at k = 36) understated the tail resolvent by ~55×. Consequence for N5.5: μ must be taken with k₀ ≈ 40–45, not 36,
for a Schur tail constant of O(1–10); the finite block grows accordingly. Two further unresolved rigour points:
(i) this is the L² VELOCITY resolvent of the Leray-projected operator; conversion to the ψ-ω X-norm is not written
(ASM §2.2); (ii) for time-dependent U(t) the block structure is lost; the round-6 ∂_t-pairing version gives the same
inequality with sup_t constants, but the pairing ⟨U(t)·∇v, ∂_t v⟩ has no clean imaginary-part structure — written only
as a sketch in ROUTE_B_RESIDUAL; must be proved.

## 7. Summary table
| constant | stated | status | corrected / honest value |
|---|---|---|---|
| K_ext(25) | 2.4 | formula valid only for |x| ≤ 12.5, missing ∇v̄₁, assumed Oseen decay | 0.82 (exact integral, ν=.04) × (A₁′/A₁ factor) ; lemma OPEN |
| η_in | 0.13 | float, Re_c, ad hoc norms | replace by b·(ε_ω+ε_ψ); ε_ω ≤ 1.3e-4 at R=200 PROVED; ε_ψ constant OPEN |
| tail sum | 0.44 | uses 0.71, measured 0.82 | 0.72 with measured ratio; not needed in corrected form |
| b_in | 29.3 | INDICATIVE (float, FD, Re_c) | comes from coupled certificate row |
| ‖L₀⁻¹‖ | 52+70A₁² | A₁² term misplaced; missing ‖L₁⁻¹‖ | ‖L₀⁻¹‖ ≤ b_in/(1−η_in) (≈ 30–105 indicative); A-term → Z₀ |
| G_s, ‖U‖, ‖ω‖ | 2.84, 1.18, 6.35 | grid sups, Re_c, mean flow | need sup_{x,t} of spectral orbit at ν=.04 |
| Y₀ | 12.8 | arithmetic ✓ | 13.12 at ν=.04; tail resolvent 85 at k=36 (explicit formula §6) |

## 8. Computation
No run is proposed. Re-running d3q13 at Re = 50 would still be a floating inverse in non-X norms and would close no gap.
Every remaining numeric input (A₁, A₁′, G_s, ‖U‖, ‖ω‖, b_in) is a finite evaluation of the spectral orbit x̄ or a row of
the coupled certificate, both of which depend on items not yet available (spec_, ccert_). Open mathematical items:
ε_ψ explicit constant (§3), Lemma A for all x and with ∇v̄₁ (§1.2–1.4), decay of v̄₁ from the X-norm (§1.1),
time-dependent Lemma 1 (§6 ii), velocity-L² ↔ X-norm conversion (§6 i).
