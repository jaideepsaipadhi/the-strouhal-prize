# 122 — High-k exterior: plain Oseen-about-e₁ inverse with the wake as a Neumann perturbation

2026-09-28, round v22. Owned: this doc, `scripts/hke_*.py/.log/.json`. 02_LEAF_LEDGER.md untouched. Inputs: 105 (parametrix, X = L_ext⁻¹), 106 (wake term (c) = 0.49 at k = 64), 111 (ū₁-transport reference), 12 (norm, Lemma U), 83 (SPLIT norm, K_E = 290), 99 (Λ_R(k) ≤ 26.57 for k ≥ 290). Numbers are **float, IND** unless marked. The base flow is the drag-1.36 Oseen wake (ASSUMED, as in 106/111). The oscillating harmonics use 106's model (ASSUMED).

## 0. Verdict

1. **Theorem 122-N (structure PROVED).** Take the norms of 12/83: N(v_k) = sup W|v_k|, flux data n = sup W²|G|, output weight (1+|k|). Take the wake w = Ū − e₁ = Σ_j w_j e^{ijs}, acting on r ≥ R_w (the support of χ₂). Then the output-k row of K := L_ext⁻¹ B_w satisfies

   **Row(k) ≤ 2·C(k)·ŵ + 2·sup(W|w₀|)·C_far(k),   C(k) ≤ c*(k)/√(νkΩ̄),**

   with ŵ := Σ_j sup_{r≥R_w}|w_j|·(1+|j|/(1+|k|/2)). Here c*(k) is the scale-free L¹(W) constant of ∇E_λ (λ = ikΩ̄). The proof is in §1 and is elementary given c*.
2. **Constants (IND, `hke_kernel.log`).** c*(k) = 5.02 / 4.44 / 4.11 / 3.96 / 3.88 / 3.82 at k = 64 / 128 / 290 / 600 / 1200 / 2500. It decreases monotonically to about 3.8, which is the Stokes-resolvent limit. C_far ≤ 0.012 for all k ≥ 64. Numerically, (νkΩ̄)^{-1/2} is the right law.
3. **k₁, the smallest k where Row(k) ≤ 1/2 (IND, `hke_wake.log`):**

   | R_w | wake in ŵ | ŵ | **k₁** |
   |---|---|---|---|
   | 100 | steady only | 0.2165 | **≈ 1.1·10³** |
   | 100 | steady + 106 osc. model | 0.594 | ≈ 7.6·10³ |
   | 300 | steady only / + osc. | 0.126 / 0.343 | ≈ 400 / 2.5·10³ |
   | 1000 | steady only / + osc. | 0.069 / 0.188 | ≈ 140 / 820 |

   Closed form: **k₁ ≈ (4c*ŵ)²/(νΩ̄ (1 − 4·2.19·C_far)²) ≈ 1.1·10⁴·ŵ²**, taking c* = 3.9 at k ~ 10³.
4. **106's "|k| ≳ 64–100" does NOT hold in the 12/83 norm.** Its (c) = 0.49 at k = 64 came from ∫|∇𝔈₆₄| ≈ 0.6 on a grid with h > δ = √(ν/kΩ̄) = 0.033. The resolved value is ∫|∇E₆₄| = 4.8, or 5.4 with W and the core bound, and the scalar part alone is 3.1 (checked two ways, §2). With R_w = 100 the row at k = 64 is **2.40** (steady wake only), so it fails.
5. **Consequence.** k₁ = 1.1·10³ is above K_E = 290. Plain Oseen therefore does **not** cover the whole ℓ² tail block of 83. The band 290 ≤ |k| < k₁ must be handled another way: 111's reference, or a larger R_w for the tail block. The per-k plan is in §4.

## 1. Proof of the row bound (Theorem 122-N)

For div v = div w = 0: B_w v = (w·∇)v + (v·∇)w = ∇·G with G_il = v_i w_l + w_i v_l, so |G| ≤ 2|v||w| (Frobenius norm). This is pure flux; there is no Ω-class part. For output harmonic k, (B_w v)_k = Σ_j ∇·G(v_{k−j}, w_j), and u_k = ∇E_λ ∗ G with λ = ikΩ̄ (12 Lemma U representation; the pressure is included in E_λ). Then

  W(x)|u_k(x)| ≤ ∫|∇E_λ(z)|·W(x)·2|v(y)||w(y)| dz,  y = x − z,
       ≤ 2N(v)·∫|∇E_λ(z)|·W(x)/W(y)·|w(y)| dz.

- **Near part (|z| < ρ).** By (W1) of 12, W(x) ≤ W(z)W(y), so the integrand is ≤ |∇E_λ(z)|W(z)·|w(y)|. The contribution is ≤ 2N(v)·C_near(k)·sup_{r≥R_w}|w|, with C_near := ∫_{|z|<ρ}|∇E_λ|W dz.
- **Far part (|z| ≥ ρ).** Write |w(y)| ≤ sup(W|w|)/W(y) and use |∇E_λ(z)| ≤ T(k)|z|^{−3}. The contribution is ≤ 2N(v)·sup(W|w|)·T(k)·S(ρ), with S(ρ) := sup_{|x|≥R₁} W(x)∫_{|z|≥ρ}|z|^{−3}W(x−z)^{−2}dz.

The Wiener weight is handled by (1+|k|)/(1+|k−j|) ≤ 1 + |j|/(1+|k−j|). For |j| ≤ |k|/2 this is ≤ 1 + |j|/(1+|k|/2). For |j| > |k|/2 the factor multiplies |w_j| at |j| ≥ k₁/2, which is exponentially small for x̄. In the ℓ² block (|k| ≥ K_E), Young's inequality in j gives the same factor. ∎

**Notes on the proof:**
- Keeping 1/W(y) is essential. Dropping it, as in the first draft of `hke_kernel.py`, gives sup W|w| = 2.19 in place of sup|w| = 0.22, a factor of 10. This is exactly 106 §3's "scale-critical" obstruction.
- At high k the kernel is local on the scale δ, so the relevant quantity is |w| near x, not W|w|.
- The price is that sup_{r≥R_w}|w₀| ≈ A/√R_w decays only like R_w^{−1/2}.

## 2. c*(k): the (νkΩ̄)^{−1/2} law (`hke_kernel.py`, 2048² FFT per k, box L = max(40/κ_k, 60δ), h ≤ δ/14)

- The full Oseen tensor symbol iξ_m(δ_il − ξ_iξ_l/|ξ|²)/(λ + iξ₁ + ν|ξ|²) is used, with a Gaussian mollifier at 3h.
- The core r < 12h is replaced by the proved Stokeslet-limit bound |∇E| ≤ c₀_M/(ν r), c₀_M = 0.2034 (12). This bound is conservative: it is 15% of C at k = 290.
- A first unmollified run showed square-truncation ringing, visible as a 1/r ridge along the axes. It was removed. `hke_kernel.log` is the mollified run.

| k | 16 | 32 | 64 | 128 | 290 | 600 | 1200 | 2500 |
|---|---|---|---|---|---|---|---|---|
| C(k) = ∫\|∇E_λ\|W (+far) | 21.3 | 9.67 | 5.42 | 3.39 | 2.08 | 1.40 | 0.97 | 0.66 |
| c* = C√(νkΩ̄) | 9.86 | 6.34 | 5.02 | 4.44 | 4.11 | 3.96 | 3.88 | 3.82 |
| C_far | 0.005 | 0.008 | 0.011 | 0.012 | 0.010 | 0.008 | 0.006 | 0.005 |

**Cross-checks:**
- The scalar part is computed separately. By FFT, ∫|∇G_λ| is 2.17 + 0.91 (core) at k = 64 and 1.01 + 0.25 (core) at k = 290.
- The proved majorant |K_n(w)| ≤ K_n(Re w) gives the 1-D integral ν⁻¹∫I₀(ar)(aK₀(αr) + |q|K₁(αr))r dr. Its values are 5.61 (k = 64) and 1.92 (k = 290). Times √(νkΩ̄) this is 5.20 / 3.79 / 3.42 / 3.17 at k = 64 / 290 / 1200 / 10⁵ (`hke_majorant.log`).
- So the scalar majorant loses about ×1.5 against the exact scalar kernel, and the Leray part adds about 0.8/√(νkΩ̄).

## 3. What arb needs (to make k₁ rigorous)

1. **Scalar part (rigorous route exists).** The 1-D majorant integral of §2 in arb, plus the (W1) weight factor ∫|∇G|(W − 1). The latter is O(δ) and bounded by the same integral with W ≤ √((1+r)(1+2r)).
   - Uniformity for k ≥ k_top: as k → ∞ the majorant tends to a Stokes-limit constant (3.17 at 10⁵, decreasing). A monotonicity lemma in |q|/α is needed; it is elementary.
2. **Leray part (∇³(G_λ ∗ Φ)).** A rigorous L¹ bound is needed. The oscillation-free majorant does not work, because the heat representation integrated along the ray diverges on the downstream axis. Proposed route:
   - Plancherel with a weighted-Fourier (Carlson) inequality on the smooth part, ∫|f| ≤ √π ℓ‖(1 + |z|²/ℓ²)f‖₂.
   - The explicit Stokeslet-limit for the singular part, with the ∇³Φ/λ far field bounded by T(k) ≤ (c/|λ|).
   - Float target: ≤ 0.8/√(νkΩ̄).
   - This is the one genuinely new rigorous piece.
3. **sup_{r≥R_w}|w_j| for the actual x̄.** This means the C-R tail bounds of 04/67 (x̄ far field) per harmonic. The Oseen-model values 0.2165 (R_w = 100), 0.1256 (300), 0.0689 (1000) are plug-ins. **The oscillating harmonics dominate ŵ in 106's model** (0.38 of 0.59 at R_w = 100), so their true sizes decide k₁.
4. **Rigorous k₁.** Proposed approach: use the rigorous c̄ ≈ 3.8 (scalar majorant) + 1.2 (Leray, margin) ≈ 5. Then k₁ ≈ 1.8·10⁴·ŵ², i.e. ≈ 850 at ŵ = 0.2165.

## 4. Combined per-k plan for the exterior reference

| harmonic | exterior reference | Neumann perturbation | source / status |
|---|---|---|---|
| k = 0 | **114 special**: the k = 0 wake inverse (111 notes both references coincide at k = 0; the norm issue is anisotropic, 106 §3 / 105 W1) | ū₂∂₂ + (·)·∇ū, anisotropic weight on u₂ | 114 (not in this doc) |
| 1 ≤ \|k\| < k₁ | **111: L_ref,k = ikΩ̄ + ū₁∂₁ − νΔ (+∇p)** | B = ū₂∂₂ + (·)·∇ū (111 §3) | 111: ρ ≤ 0.025 for k ≤ 16 (parabolic model). The full elliptic + pressure version in the 12/83 sup norm is OPEN. k = 32–100 runs are OPEN, and now k up to ~10³ is needed as well |
| \|k\| ≥ k₁ | **plain Oseen about e₁** (105's X, 12 Lemma U / 99 kernel) | full wake B_w, Row(k) ≤ 1/2 by Theorem 122-N | this doc. k₁ ≈ 1.1·10³ (R_w = 100, steady wake) to 7.6·10³ (+ osc. model). IND |

**Consequences for 83/99:**
- K_E = 290 < k₁. The ℓ² tail block therefore needs 111's reference on [290, k₁).
- Alternative A: raise R_w for the tail block only, with a k-dependent χ₂. R_w = 1000 gives k₁ ≈ 140 (steady) to 820 (+ osc.). This requires the core to contain r ≤ 10³ at those k, which is probably too expensive.
- Alternative B: use 111's reference for all k ≠ 0. This is the natural choice. The plain-Oseen block is then only needed where 111's model is unvalidated (νkΩ̄ ≳ 1, i.e. k ≳ 74; 111 self-referee 3). There the full elliptic form of 111's reference is needed anyway.
- 99's Λ_R(k) ≤ 26.57 (k ≥ 290) is the circle-data kernel for E_x. It is unaffected by this doc, and consistent with it.

## 5. Status

| item | status | evidence |
|---|---|---|
| Theorem 122-N: Row(k) ≤ 2C(k)ŵ + 2·2.19·C_far (flux booking, keeps 1/W(y)) | **PROVED** (structure) | §1 |
| C(k) ≤ c*(k)/√(νkΩ̄), c* ↓ 3.8 | REDUCED (IND, float FFT) | hke_kernel.log |
| scalar part majorant, 1-D, arb-ready | REDUCED (float; rigorous in form) | hke_majorant.log |
| Leray part rigorous L¹ bound | **OPEN** (minimal missing input #1) | §3.2 |
| sup_{r≥R_w}\|w_j\| for x̄ (esp. j ≠ 0) | **OPEN** (plug-in; minimal missing input #2) | hke_wake.log |
| k₁ | REDUCED (IND): ≈ 1.1·10³ (R_w = 100, steady); 7.6·10³ with 106 osc. model; formula k₁ ≈ 1.1·10⁴ŵ² | hke_wake.log |
| 106's "plain Oseen OK for \|k\| ≳ 64–100" | **REFUTED** in the 12/83 norm (under-resolved kernel) | §0.4, §2 |
| per-k plan (k = 0 → 114; 1 ≤ \|k\| < k₁ → 111; \|k\| ≥ k₁ → Oseen) | STATED; k₁ > K_E forces 111's reference into the ℓ² tail | §4 |

## 6. Self-referee

1. **FFT-kernel accuracy.**
   - The mollifier underestimates |∇E| only for r ≲ 3h, and that region is replaced by the proved core bound, which is conservative.
   - Box truncation: the kernel decays like e^{−κr} and, via the Leray tail, like |z|^{−3}/|λ|. The tail is bounded separately by T·S with a ×1.5 margin, and T is measured in the annulus L/4 ≤ |z| < L/2. That T matches ∇³Φ/(π|λ|)·O(1) (0.033 at k = 64) is a consistency check, not a proof.
   - Resolution: N = 1024 → 2048 changed C(64) by < 5% after mollification. Not re-run at 4096.
2. **Frobenius / triangle losses.** |∇E∗G| ≤ ∫|∇E|_F|G|_F loses up to ~√2. The sharp L² symbol ratio |w|/(2√(νkΩ̄)) is ≈ ×8 smaller than 2c*|w|/√(νkΩ̄). That gap is the price of the sup norm, not slack we can recover cheaply.
3. **Ω.** Everything uses Ω̄ = 0.436271. 12 used Ω ∈ [0.45, 0.52], and C decreases in Ω, so Ω̄ is the conservative end. An NK Ω-ball must use its lower endpoint.
4. **ŵ is the dominant uncertainty.** The steady Oseen wake's sup|w₀| = A/√R_w is solid. 106's oscillating model (|U₁| = 0.126 at R = 100) is an assumption and contributes ~65% of ŵ, and k₁ ∝ ŵ². If the x̄ lift harmonics are ×3 smaller, k₁ drops to ~2·10³.
5. **The monotone decrease of c*(k)** is observed on 8 points, not proved. The rigorous scalar majorant is monotone on its 8 points and tends to ~3.1.
6. **Not treated:**
   - The commutators (a), (b) and p∇χ at high k. 106 found them ≤ 0.035 at k = 64, decreasing.
   - The core side.
   - Row(k) is a row bound. Column/Schur coupling to the low block (inputs with |k−j| < k₁) goes into the block assembly (105), where the same constant bounds it.
