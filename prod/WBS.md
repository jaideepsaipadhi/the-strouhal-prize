# WBS.md — weighted Biot–Savart constant C_BS and the DtN rows under the W³ weight (G7)
Item: weighted-biot-savart (prefix wbs_). Worked by hand. The only computation was a <5 s floating-point read-out of the Ann(64,32,100,ν=0.04) boundary-row matrices, for G7 (§3). No MORNING_RUNS entry was proposed.

Conventions: W = √(1+r)·√(1+r−x₁), from ASM_THEOREM §0. The domain is D = {1 < r < R}, R = 100. Write t := 1+|x|, and N_p := sup_D W^p|ω|.
Elementary facts [PROVED]:
- 1 ≤ √(1+r) ≤ W ≤ √t·√(2t−1) ≤ √2·t.
- W_max on D is √101·√201 = 142.48, attained at x₁ = −R.
- On r = R, W ranges from √101 = 10.05 to 142.48, a ratio of √201 = 14.18.

**Context. ASM_THEOREM §9.1 already removed C_BS from the critical path**, by putting ∇ψ in X with the graph norm, which gives Lip(DF) ≤ 1. The constant below is therefore only needed if someone returns to the Lemma 2′ route. It also shows quantitatively why they should not.

## 1. Free-space part u_f = K*ω, with |K| = 1/(2π|x−y|)
Split ∫ into two regions.
- Region A: |x−y| < t/2. There 1+|y| ≥ t/2.
- Region B: |x−y| ≥ t/2. There |x−y|⁻¹ ≤ 2/t, and ω lives in |y| < R.

**k ≠ 0 (ω weight W³).** Use |ω| ≤ N₃(1+|y|)^{−3/2}.
- Region A: (t/2)^{−1/2} = √2 t^{−1/2}.
- Region B: (2/t)·∫₀^R r(1+r)^{−3/2} dr, where ∫₀^R r(1+r)^{−3/2} dr = 2√101 − 4 + 2/√101 = 16.30. So Region B gives 32.60/t.
- Result: |u_f| ≤ N₃[√2 t^{−1/2} + 32.60/t], and **sup_D W|u_f| ≤ N₃(2√t + 46.1) ≤ 66.2·N₃**. [PROVED]

**k = 0 (ω weight W).** Use |ω| ≤ N₁(1+|y|)^{−1/2}.
- Region A: (t/2)^{1/2}.
- Region B: (2/t)·∫₀^R r(1+r)^{−1/2} dr, where ∫₀^R r(1+r)^{−1/2} dr = (2/3)(101^{3/2} − 1) − 2(√101 − 1) = 657.9. So Region B gives 1315.9/t.
- Result: **sup_D W|u_f| ≤ N₁(t^{3/2} + 1861) ≤ 2876·N₁**. [PROVED]
- The t^{3/2} term is real, not an artifact of the estimate. A W⁻¹ vorticity with nonzero mass gives u ~ log, so no R-uniform bound exists. This is consistent with the §9.2 finding that N5.7 fails without the divergence/mass split.

## 2. Boundary correction (no-slip at r = 1, DtN at r = R)
We have u = u_f + ∇^⊥h with h harmonic in D. Each component of ∇h is harmonic, so the maximum principle gives:
- sup_D W|∇h| ≤ W_max·(max_{r=1}|u_f| + max_{r=R}|u_f| + τ_R), where τ_R := max_{r=R}|u|. No-slip gives u = 0 at r = 1.
- Boundary values of u_f from §1:
  - k ≠ 0: at t = 2, 17.3·N₃; at t = 101, 0.46·N₃.
  - k = 0: at t = 2, 659·N₁; at t = 101, 20.1·N₁.

**Result [PROVED, conditional on τ_R]:**
- C_BS(k≠0) ≤ 66.2 + 142.48·17.76 = **2.60e3**, plus 142.48·τ_R/N₃.
- C_BS(k=0) ≤ 2876 + 142.48·679 = **9.96e4**, plus 142.48·τ_R/N₁.

Here τ_R is the trace of u on r = R. It is fixed by the ψ-DtN row (Λ = |m|), so C_BS is closed only together with G7(ψ) in §3.

Verdict: these constants are explicit but huge. The factor W_max = 142 in the harmonic correction and the missing k = 0 mass cancellation dominate. Plugged into Lip = 2(C_BS+1), they would destroy the closing condition. **Recommendation: keep ASM §9.1, where ∇ψ is in X, Lip ≤ 1, and there is no C_BS.** The sharper version would use a weighted maximum principle for W|∇h|, and it is not needed.

## 3. G7: DtN rows at r = R in the weighted sup norm
These are boundary rows, and they are linear, so they enter only ‖A‖ / δ_fin (NK_ASSEMBLY §4). In the weight-p norm the relevant quantity is the conjugated row norm ‖W^p M W^{−p}‖_{∞→∞} along the circle (the max over rows of Σ_j |M_ij|·W_i^p/W_j^p).

### 3a. Continuum, ω-row
The ω-row is rs·(q₂ + t sinθ ∂_θ + j₂/(2z) ∂²_θ), and it is local in θ.
- Conjugating with W^p gives W^p ∂_θ W^{−p} = ∂_θ − p(∂_θ log W).
- ∂_θ log W = R sinθ / (2(1+R−R cosθ)), and its max is R/(2√((1+R)² − R²)) = 100/(2√201) = **3.527** [PROVED].
- So the weight penalty is 3.53·p, which is 10.58 for W³. This is a bounded, grid-independent perturbation.
- ∂²_θ is not controlled by X. It is fine only because on the finite block 𝓛₀ is a matrix (graph norm, ASM §8.2).
- In X-terms: |∂_θω| ≤ R|∇ω|.

### 3b. Discrete values from Ann(64,32,100,0.04) with wake map a = 0.9
These are floating-point numbers, NOT interval-verified. They are max products, so each is an upper bound up to rounding.

Weighted row-sum norms:

| operator | p=0 | p=1 | p=2 | p=3 |
|---|---|---|---|---|
| Λ (ψ-row, dense) | 161.7 | 154.5 | 151.4 | 184.2 |
| D_θ | 295.2 | 217.1 | 188.5 | 1280 |
| D²_θ | 2.10e4 | 1.57e4 | 1.41e4 | 1.11e5 |

Row coefficients:
- k = 0 (λ_e = 0): max|rs| = 0.9997, max|rs·q₂| = 0.9996, max|rs·t sin| = 0.154, max|rs·j₂/2z| = 4.0e-4, z = 1250.
- k = 1, 2, 3: I *assumed* λ_e = ikΩ with Ω = 0.38249. This must be confirmed against corb.py.
  - max|rs·q₂| = 0.9996 for all three.
  - max|rs·t sin| = 0.0112, 0.0064, 0.0044.
  - max|rs·j₂/2z| = 1.04e-5, 5.2e-6, 3.5e-6.

Resulting G7 bounds, using weight p = 1 for the k = 0 ω-row and p = 3 for k ≠ 0 (ESTIMATED, floating point):
- ω-row, k = 0, W¹: ≤ 1.00 + 0.154·217.1 + 4.0e-4·1.57e4 = **40.7**.
- ω-row, k = 1, W³: ≤ 1.00 + 0.0112·1280 + 1.04e-5·1.11e5 = **16.5**. For k = 2 and 3 it is smaller: ≤ 10.3 and ≤ 7.0.
- Structural point: the W³ blow-up in D_θ (188 → 1280) comes from the wake-mapped non-uniform grid conjugated against the full 14.18³ weight ratio. The continuum penalty is only 10.6.
- **Recommendation:** state the DtN ω-row in X-variables, as rs·q₂·ω + rs·t sinθ·R(e_θ·∇ω) + (graph term). This gives the bound 1.00 + 0.0112·100 = 2.12 for k = 1, using the ∇ω row of X instead of D_θ on grid values.
- ψ-row (Λ): the discrete Hilbert-type operator is not bounded on continuum L∞. Its bound is necessarily grid-dependent: 154 at W¹ with Nt = 32, growing about like log Nt. It feeds τ_R in §2.

## 4. Status
- PROVED:
  - §1 constants: 66.2 for k ≠ 0 and 2876 for k = 0.
  - The §2 maximum-principle reduction and the C_BS formulas, conditional on τ_R.
  - The §3a continuum weight penalty 3.527·p.
- ESTIMATED (floating point, 64×32 grid): all of §3b. The k ≠ 0 λ_e convention is assumed.
- OPEN:
  - τ_R, i.e. the weighted trace from the Λ row in a grid-independent form.
  - An interval-arithmetic version of §3b. It would be tiny, but it is not proposed: it does not by itself close a gap, since G7 is only needed once ‖A‖ is certified.
  - The k = 0 mass issue stays with N5.7 (§9.2).
