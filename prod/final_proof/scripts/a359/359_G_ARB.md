# 359: G of 356 in arb. Certified G ≤ 1.5302 (s = −1, physical), G ≤ 2.4356 (s = +1, worst). With P = 1.006: Z₁ = 0.0887 / 0.0949 < 0.1327. Status: **ARB on the n = 401, E = 14 discretised operator + explicit tail bound; FD→continuum remainder still IND** (see §4).

Script `g359.py [NC=48]` (python-flint 0.9, prec 96), run from `scripts/`: `python3 a359/g359.py 100` (926 s). Log `g359.log`. Nothing outside a359 edited.

## 1. Route
- 356's sharp G_LN needs Λ(ε) = sup Sym(Q_L + ε𝓡) with the FD Q_L. Not certifiable as is: FD μ_L = +7e-4 > 0 (flux-mode residue), so ∫Λ⁺·2de/e diverges at e → 0 at matrix level.
- Used instead 356's **crude** bound (needs only analytic Q_L ≤ 0, 356 item 3):
  G ≤ (1 + ε₀c_S)(1 − ε₀)^{−½}·exp(2ε₀ sup_{ε≤ε₀} μ_R(ε)⁺/(1 − ε₀)), ε₀ = 0.16716 (R₀ 200, D 1.47).

## 2. Certification of the matrix quantities (arb)
- Operators N, K, G, L, 𝓖_ε, 𝓡_s built exactly as in 356 (n 401, E 14), converted to arb balls; A⁻¹, solves, products in arb_mat.
- μ_R at a node ε_c: t certified by arb Cholesky of t·M_w − Sym(PᵀW𝓡P) (all pivots > 0 for every matrix in the ball).
- ε-cells: ball-ε arithmetic blows up (L ~ h⁻²; widths 10³). Replaced by the resolvent identity
  𝓡(e) − 𝓡(e_c) = −sΔe·K(I + sΔeY)⁻¹Z, Y = A_c⁻¹(G+K), Z = A_c⁻¹(N − (G+K)𝓖_c),
  so ‖Δ𝓡|odd‖_w ≤ Δe(‖KZ‖ + Δe‖K‖‖Y‖‖Z‖/(1 − Δe‖Y‖)); norms bounded rigorously by √(‖·‖₁‖·‖_∞) of W^½·W^−½ in arb (‖KZ‖ 4.50, ‖Z‖ 1.63e3, ‖Y‖ 7.94, ‖K‖ 7.49). 100 cells of half-width 8.4e-4 cover [0, ε₀]; cell slack ≈ 0.066.
- c_S at ε₀: Cholesky of t·M_w − Pᵀ XᵀWX P, X = sε₀K A⁻¹.

## 3. Tail |η| > 14
- Odd tail mass enters the core only through F (∫_tail φ ≤ τ_w‖φ‖_w, τ_w² = 2∫₁₄^∞ w⁻¹ ⇒ τ_w ≤ 1.288e-3) times Gaussian-localised coefficients: κ = ‖c₁‖_w + ‖ηφ̂_D′/2‖_w + 2‖ηφ̂_D′‖_w + ¼ ≤ 12.36. δ_tail = κτ_w/(1 − ε₀) ≤ 1.91e-2, added to both μ_R and c_S. Q_L on the tail is analytically dissipative (q ≤ −0.41), so dropping it is safe.
- Caveat: the K𝓖 term sees the tail of Lφ through ∫_tail Lφ (boundary terms at η = 14). These are absorbed by the tail dissipation only heuristically. **Not proved.**

## 4. Numbers (g359.log)
| s | μ_R float | μ_R cert (+cell, +tail) | c_S cert | **G cert** | 356 float (crude) | P·G (P 1.006) | τ_eff | **Z₁** |
|---|---|---|---|---|---|---|---|---|
| −1 | 0.178 | 0.2941 | 1.4414 | **1.5302** | 1.458 | 1.539 | 0.288 | **0.0887** |
| +1 | 1.244 | 1.3448 | 1.7676 | **2.4356** | 2.336 | 2.450 | 0.458 | **0.0949** |

- τ_eff = 0.188·P·G/1.00567 and Z₁ = 0.0851 + 0.03645(τ_eff − 0.188), as in 354/356.
- Margin against 0.1327: 0.044 (s = −1) and 0.038 (worst). Room P ≤ 7.44/G: P_max = 4.86 / 3.05.
- Sharp G_LN (1.356 for s = −1) is not certified; only the crude form is.

## 5. Status / open
- **ARB:** the rounding and the ε-interpolation of the n = 401 model; the tail (F-channel) bound.
- **Open:**
  1. The FD→continuum discretisation remainder. This is grid-converged to 3 digits only (356 IND). A true interval Galerkin needs an L-free form of K𝓖, because Z carries h⁻².
  2. The ∫_tail Lφ boundary channel (§3).
  3. Analytic Q_L ≤ 0 (356 item 3).
- Even an O(1) relative error in μ_R leaves Z₁ < 0.1327 (μ_R = 3 gives G ≈ 4.7 and Z₁ ≈ 0.111).
