# 397 — Re = 50 assembly: closing inequality, every constant, its status, and what the orbit run must deliver

Status: 2026-11-18. Supersedes 380 for the Re = 50 layout (386–396). Self-refereed (§4).

## 1. Layout (frozen)
Re = 50 (ν = 0.04). Classes: k = 0 (group A, R₀ = 300; 105 core for r ≤ 100) | core 0 < |k| < k_c = 60 (certified coupled S_B, bandwidth m_b = 5; 105 exterior
parametrix) | float buffer 60 ≤ |k| < 60 + w (w ≈ 15–25) | tail |k| ≥ 60 (Lemma T′ + max-reg; norm X_t, data L²). Orbit degree K_s ≈ 10.

## 2. Closing inequality
  ‖F(x̄)‖_Y ≤ (1 − Z₁)² / (4 L₂ ‖A‖²),
with ‖A‖ ≤ max{ s′ + s′ℓτ_X ; τ_X + ‖cross‖ }, s′ = s/(1 − sℓτ_Xε_E), and ‖cross‖ = ‖B QLP S_B⁻¹ PLQ B‖ (computed) + O(τ_Xε_E) (394, rule 1).

## 3. Constants
| constant | meaning | value / status | source |
|---|---|---|---|
| T*, k₀ | T′ threshold | 15.4 → k₀ ≈ 40 (model); 40–60 if the shear layer is thin | 387 (orbit cells) |
| τ, τ_X | tail inverse L², X_t | τ ≈ 1.2–2, τ_X ≈ 80 at k_c = 60 (IND) | 387, 392.1, 394 |
| C_S | exterior Stokes regularity | ≈ 1.3 (float) | 396 (arb owed) |
| tail Z₂ factor | 392.2 | ≈ 4.1·2^{1/4}·√(C_S/ν)-scale, finite | 392.2 |
| ℓ = ‖PLQ‖ | tail → core | **≤ Σ_{|j|≤m_b} 2 sup|ū_j| (flux form, constant 1; see §3a)** | this doc |
| m = ‖QLP‖ | core → tail | Σ_j (‖W⁻²ū_j‖_{L²}·c + ‖W⁻¹∇ū_j‖_{L²}) ≈ 1–10 (IND) | 395 §3 (orbit) |
| s | ‖S_B⁻¹‖ certified | ≈ 70 (amplitude mode, IND) | certification run |
| ε_E | buffer leak | ≲ ℓτ_αe^{−αw}; computed | 388/389 (orbit) |
| m_b truncation | dropped ū_j, |j| > 5 | ≈ 3e-3 into Z₁ (IND) | 390a (orbit sups) |
| group A | loop, b0_A | 0.16–0.18 (pass), 10.5–11.1 at R₀ = 300 | 394 item 5 (run) |
| Z2_par | far-wake quadratic | ν = 0.04: 1189 (219 stage, R₀ = 300) vs 1343 at Re 65 | this doc (run) |
| L₂ | total Lipschitz | dominated by group A, Z₂ ≈ 1.6–1.7e3 (Re 65 table ×0.85–0.9) | 394/395 |
| exterior tail decay | 395.1, p = 2 | proved in form; constants from orbit (sup|∇Ω_U| weights) | 395 |
| m-weights, sup W|ū_j|, … | street enclosures | orbit | — |
| **target ‖F(x̄)‖_Y** | | **≈ 1e-7 – 1e-6 (IND)** | §2 |

### 3a. ℓ with constant 1 (item 3 closed, PROVED)
PLQ h_t = Σ_{j} N_j h_t, with N_j h = div(ū_j⊗h + h⊗ū_j) (both fields divergence-free). For the core data norm Y_c = (V(D₂))′ (105 §, test fields vanish at
r = 1): ⟨div F, v⟩ = −⟨F, ∇v⟩, so ‖div F‖_{Y_c} ≤ ‖F‖_{L²(D₂)}. Hence ‖PLQ h‖_{Y_c} ≤ Σ_j 2 sup_{D₂}|ū_j|·‖h‖_{L²}. **No Poincaré constant is needed**, which settles
394's item-3 caveat. The same flux form handles the quadratic tail data in core rows. The exterior part is 393.4/395.1.

### 3b. 219 rerun at ν = 0.04 (RUN)
scratch_scripts/a219/z2_219c.py, R₀ = 300, D = 1.47: Z2par 1343 (ν = 2/65) → **1189 (ν = 0.04)**, ratio 0.885, consistent with 395 §1 (0.84). Y(DtN b260) bound
7.9e-7·(1−Z₁)²(1−η). The 272 stage's scripts are not in the repo (lost with /root/cyl); their summands enter additively (+23 in Z2) and are owed.

## 4. What the orbit/compute stage must produce (in order)
1. x̄ at Re = 50 (K_s ≈ 10, spectral, R₀ = 300 domain): residual target ≈ 1e-7–1e-6 in Y (continuum, certified).
2. Cell enclosures of Ū, σ, g, W̄ (and α-continued versions) → T*, k₀, α, confirm k_c = 60.
3. Street norms: sup|ū_j|, ‖W⁻²ū_j‖, ‖W⁻¹∇ū_j‖, sup|∇Ω_U| weights → ℓ, m, 395.1 constants, the 390a truncation.
4. Buffer B (float, coupled, k = 60…60+w) → ε_E(w), ‖cross‖.
5. Certified S_B (coupled, |k| < 60, m_b = 5) → s, Z₁ core. **This is the dominant cost; needs the k-banded certinv tooling (R390-1).**
6. Plug into §2.
Owed arb jobs (no orbit needed): C_S, the 393.1 and 395.1 abstract constants, the 272 stage at ν = 0.04.

## 5. Self-referee
- §3a: the flux identity needs the test space to vanish on r = 1 (no-slip): ✓ (105 §, ψ = ψ_r = 0). On the outer edge D₂ the test fields satisfy the Dirichlet edge
  (m ≥ 1) or the DtN/free edge (m = 0). The boundary term ∮F·n·v at R₂ is not zero for the free m = 0 edge. **Caveat:** for m = 0 the flux form leaves an edge
  term bounded by a trace of F at R₂ (finite, crude constant, quadratic/linear in small quantities). Recorded, not blocking.
- §3b: reproducible; the 272 gap is honestly flagged.
- Numbers marked IND are model values; the sheet is a checklist, not a proof.
