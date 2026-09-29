# ASM_THM_RHO — reconciling ρ ≥ 1 (ASM_THEOREM §10.3) with the forward team's ρ's
Pure math. Nothing was run. No MORNING_RUNS entry.

## 1. Four different "ρ"s are in the files. Only one of them is a harmonic weight.
| file | symbol | meaning | relation to the ASM weight ρ_w |
|---|---|---|---|
| ASM_YNORM / ASM_NORM / ASM_THEOREM §10.3 | ρ | harmonic WEIGHT ρ_w^{|k|} in X, Y | this is the one that must be ≥ 1 |
| MID_TRUNCATION §0 | ρ_t, ρ_x, ρ_φ | ℓ¹ weights | already declared "all ρ ≥ 1" ✓ |
| TAIL_CONSTANTS §5, tail_fieldsups.py | ρ ≈ 10–13 | DECAY factor, |u_k| ≈ ρ^{−k}; fitted as sqrt(a1/a3) | written q := 1/ρ_decay ≈ 0.08–0.10 |
| ROUTE_B_RESIDUAL item 3 | ρ ≈ 0.15 | decay RATIO |ω_{k+1}|/|ω_k| | q ≈ 0.15 (vorticity L² ratios 0.121, 0.124) |
| NIGHT_LOG spec2, ROUTE_B_RESIDUAL §φ | ρ = 0.798 | Fourier-in-φ ellipse parameter of 1/(1−a cos φ) | spatial, not harmonic; irrelevant |
| FFT_TAIL §2.3 | ρ in n_k ≤ ρ^{−|k|}‖h‖ | the SAME harmonic weight ρ_w | smallness of c needs ρ_w > 1; consistent |
| ASM_G1 | ρ ≈ 30 | a radius | irrelevant |

**Finding: no forward-team file uses a harmonic weight ρ_w < 1.** The small numbers (0.15, 0.12, 0.798) are decay ratios or spatial parameters. No j≠0 Wiener step has to be redone. Recommendation: rename the decay ratios to q (forward) and keep ρ for the weight only.

## 2. ρ_w ≥ 1 is sharp and needed everywhere [PROVED]
- k=0 flux row (§10.3): the j-term is bounded by a_h d_k only if 1 ≤ |j| ρ_w^{2|j|} for all j ≥ 1. At j=1 that is ρ_w ≥ 1. So the condition is exactly ρ_w ≥ 1 and cannot be weakened.
- k≠0 rows: ρ_w^{|j+l|} ≤ ρ_w^{|j|}ρ_w^{|l|} (Wiener algebra, constant 1) needs ρ_w ≥ 1 by the same argument (take j = −l). So ρ_w < 1 already breaks MID_TRUNCATION Lemma 0.1 and ASM §3. The new §10.3 requirement adds nothing beyond this.

## 3. Upper limit: X-membership of x̄ and the tails [PROVED given q̄]
Let q̄ be a RIGOROUS enclosure of the per-harmonic ratio sup_k (s_{k+1}/s_k) for the relevant weighted sups s_k (at present it is only fitted: q ≈ 0.08–0.15, INDICATIVE).
- d(x̄) = Σ ρ_w^{|k|}|k| s_k < ∞ ⇔ ρ_w q̄ < 1. Admissible window: **1 ≤ ρ_w < 1/q̄** (≈ [1, 6.7) with q = 0.15).
- Weighted tail beyond K: Σ_{k>K} ρ_w^k s_k ≤ s_K ρ_w^K · (ρ_w q̄)/(1 − ρ_w q̄). The d-tail picks up an extra factor (K+1)/(1−ρ_w q̄) in the worst case.
- Rewrite of the TAIL_CONSTANTS form |ĉ_N|ρ⁻¹/(1−ρ⁻¹) (decay ρ): with weight ρ_w it becomes |ĉ_N| ρ_w^N · (ρ_w/ρ_dec)/(1 − ρ_w/ρ_dec). At ρ_w = 1 it is unchanged.
- The residual: the products of harmonics ≤ K land in |k| ≤ 2K with weight ρ_w^{2K}. So the residual budget is amplified by up to ρ_w^{2K} relative to ρ_w = 1 (K = 7: 1 at ρ_w=1; 1.6e4 at ρ_w = 2).

## 4. Choice [DECIDED, pending referee]
- **Adopt ρ_w = 1** as the default. It satisfies §10.3 with equality at j=1 (the proof there uses ≥, so this is fine). It leaves every forward tail formula unchanged, and it costs no residual amplification. d(x̄) < ∞ only needs q̄ < 1.
- Cost: FFT_TAIL §2.3 already notes that with ρ_w = 1 the finite→tail coupling c is O(1). The Schur product must therefore close through ‖𝒟⁻¹‖, which is the route FFT_TAIL already takes. If c has to be small instead, take ρ_w ∈ (1, 1/q̄). §2 and §3 still apply, and the tails pick up ρ_w^K.
- ASM_NORM Lemma 3 phase row: C_φ/ρ_w becomes C_φ at ρ_w = 1. It is still bounded, and rescaling φ is allowed.
- ASM_YNORM ℓ₂ ≈ 7.4e-4·ρ_w becomes 7.4e-4 (INDICATIVE).

## 5. Status
| item | status |
|---|---|
| no forward file uses a harmonic weight < 1 | VERIFIED (grep of tail_, spec_, spec2_, TAIL_CONSTANTS, FFT_TAIL, MID_TRUNCATION, ROUTE_B_RESIDUAL, NIGHT_LOG) |
| ρ_w ≥ 1 necessary and sufficient for §10.3 and Wiener | PROVED |
| window 1 ≤ ρ_w < 1/q̄; tail and residual scalings | PROVED given q̄ |
| q̄ rigorous | MISSING (forward team: needs a Bernstein/Cauchy enclosure of the harmonic decay) |
| ρ_w = 1 adopted | DECIDED, pending referee |
