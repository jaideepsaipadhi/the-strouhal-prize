# ASM_CC — explicit Lemma C constant C_C, the ratio q, and the corrected D3 bound B_in (asm-cc, Sept 25)
Pure mathematics. The only run was a one-second evaluation of closed-form sums. No MORNING_RUNS entry.
Builds on FFP_EPSPSI.md (Lemma P, which gives ε_ψ) and FF_CONSTANTS §3 (which gives ε_ω). Setting: k = 0, Fix(S), λ = 1/(2ν), z = λR, sine modes m ≤ M, drag Oseenlet column exact.

## 1. The defect at truncation radius R (convention (i): ℓ∞ amplitudes, Fourier-mode sup)
ε(R) := ε_ω + ε_ψ ≤ Σ_{m≤M}(m⁴/4 + 13m²/8 + m⁴/(4z²)) z⁻³ + C_ψ·M(M+1)/2·z^{−3/2},  C_ψ = π^{5/2}/(4√2) = 3.0924.
- ε_ψ comes from Lemma P: the per-mode bound C_ψ n z^{−3/2}, summed over n ≤ M.
- ε_ω comes from the D17 closed form.
- At z = 2500 and M = 24: ε_ψ = 7.422e-3, ε_ω = 2.87e-5, **ε(200) = 7.451e-3**. [arithmetic VERIFIED]

## 2. C_C and q. PROVED, given Lemma P and D17.
Put η(R) := b·ε(R), where b is the certified truncated inverse bound in the convention-(i) norm pair.
(a) Fixed M (the angular modes beyond Nt/2 are counted in the residual budget, as in FFP_EPSPSI †2). Both terms are ≤ ε(R₀)(R₀/R)^{3/2} for R ≥ R₀, because z⁻³ ≤ z^{−3/2} z₀^{−3/2}. So
   **η_j ≤ C_C R_j^{−1/2} with C_C = b·ε(R₀)·R₀^{1/2} = 0.10537·b** (R₀ = 200, ν = 0.04). The true rate is R^{−3/2}, so **q = 2^{−3/2} = 0.354 rigorously**. This is better than the unproved 2^{−1/2}. The measured 0.82 and 0.77 were ratios of the full FD operator, which includes the ψ-row error that D3-q round 2 found; they are not this quantity.
(b) Wake rule M = c√z. Then S = M(M+1)/2 ≲ c²z/2 + c√z/2, and Σ m⁴ ≲ M⁵/5 + O(M⁴). This gives ε ≤ [C_ψ c²/2 + c⁵/20]·z^{−1/2} + O(z⁻¹). That is exactly Lemma C's R^{−1/2} with **C_C = b(C_ψ c²/2 + c⁵/20)λ^{−1/2}(1 + O(z^{−1/2}))**, and q = 2^{−1/2}. Warning: with c = 1 at R = 200, ε_ψ = 3.15e-2. With b ≈ 29 this gives η ≈ 0.92, which is marginal.
At ν = 0.0431 (Re_c), multiply by (2500/2320)^{3/2} = 1.118.

## 3. Fix of the D3 product B_in. PROVED (a Neumann argument; no q is needed).
The recursion b_{j+1} ≤ b_j/(1 − b_j ε_j) is equivalent to 1/b_{j+1} ≥ 1/b_j − ε_j. Telescoping gives
   **B_in ≤ b̃/(1 − b̃ Σ_{j≥1} ε_j)**   (valid when b̃Σε_j < 1).
This replaces Π(1 − η_j)⁻¹, where η_j implicitly contained the unbounded b_j. The two agree to first order, but the telescoped form is rigorous without an a-priori bound on b_j.
Better still: Lemma E compares T_R directly with the exact exterior DtN, so no doubling ladder is needed at all:
   **B_in ≤ b̃_in(R)/(1 − b̃_in(R)·ε(R))**   (single R).
Indicative numbers, with b̃ = 29.3† (old norms, FD, Re_c):
- single R = 200 (Lemma E): η = 0.218, **B_in ≤ 37.5**.
- ladder from R₁ = 400 with fixed M (Σ_{j≥1} ε_j = ε(200)·2^{−3/2}/(1 − 2^{−3/2})): B_in ≤ 29.3/(1 − 0.1194) = 33.3. This form needs b̃ certified at 200 AND the transfer 200→400, so it is not better unless b̃ is rigorous.
- the old q = 2^{−1/2} R^{−1/2} form summed from j = 0 gives 115, which is why the rate matters.

## 4. Verified vs estimated
- PROVED: the formulas for ε(R), C_C (both regimes), q = 2^{−3/2} (fixed M) or 2^{−1/2} (M ∝ √z), the telescoped D3 bound, and the single-R form.
- CONDITIONAL on: Lemma P and Lemma E (FFP_EPSPSI; Lemma P was checked there with about 4× slack); hypothesis H; the D17 ε_ω bound in convention (i) (FFP †4); and the s_src enclosure (FFP †3).
- INDICATIVE: every B_in value, because b̃_in = 29.3 is in the wrong norm pair (ASM_K0 M5). B_out is still MISSING.
- REMAINS: b̃_in re-certified in the convention-(i)/N5.7 norm pair (this is the k = 0 row of ccert_); a decision on the fixed-M versus wake-rule accounting of modes m > 24 (whether they go in the residual budget); and B_out.
