# 85 — A1 part 1: lowering K_E with a mean-flow-relative energy inverse

2026-09-28 (round v22). Inputs: 59 (GP-E, level-0 inverse, c* = G + C_U√(G_s/ν)), 60 (G_W ≈ 10–12, mean wall shear ≈ 6–7), 68 + REFEREE 68–70 (the energy test for L_k(Ū)⁻¹ against the oscillatory coupling only), 72 (A = −PΔ pairing, ‖Δv‖ ≤ 5.26‖Av‖), 78/91 main row (G = G_s = 12, C_U = 1.75, C_osc = 0.25, G_osc = 2, K_E = 290, α = ½).
**02_LEAF_LEDGER.md was NOT edited, and no other proof doc was edited.** Owned: this file, `scripts/ke_*.py`.

Scripts and logs (float, INDICATIVE; each run is < 5 min in the sandbox under load ≈ 20):
- `scripts/ke_threshold.py` → `ke_threshold.log`: Oseen symbol model, κ-scan, and the fully analytic Lemma-3 + Thm-1 threshold at the 59/78 sups.
- `scripts/ke_resolvent.py` → `ke_resolvent_sandbox*.log`, `ke_resolvent_potential.log`, `ke_base_fine.log`:
  - builds a proxy Ū: the steady symmetric Re = 65 NS base flow (ψ–ω, log-polar FD, R = 40). Files `ke_base65.npz` (h = 0.03, N_θ = 192) and `ke_base65_coarse.npz`;
  - computes the FD resolvent norm ρ₀(k) = ‖L_k(Ū)⁻¹‖_{H→H} by Lanczos on DXDᵀ (§4).
- `scripts/ke_local.py` → `ke_local.log`, `ke_local_fine.log`: the localized Lemma 3L + Theorem 1 → K_E tables.

## 0. Status

**Result.** On a physical proxy for Ū, K_E(q ≤ ½) drops from 287–290 to **≈ 87–127**, and K_E(¾) from 166 to **≈ 62–84**. The inverse is PROVED given pointwise sups of x̄. No per-k resolvent certificate is needed.

| # | item | result | label |
|---|---|---|---|
| 1 | **Thm 1** (mean-flow-relative Neumann inverse): the Ū part is treated exactly per harmonic, Ũ perturbatively. Threshold θ = (1+δ)(C̃ρ₁ + G̃ρ₀) < 1 with C̃ = Σ_{j≠0} sup\|U_j\|, G̃ = Σ_{j≠0} sup\|∇U_j\| | outputs ‖wv‖, ‖w\|k\|Ωv‖, ‖w∇v‖, ‖wAv‖ per ‖wPf‖. No Hilbert transform, no no-crossing condition, no level-2 coercivity and no pressure pairing (level 2 comes by bootstrap in the 72 A-form) | **PROVED** |
| 2 | **Lemma 2** (ρ₁ from ρ₀) | ρ₁ ≤ √((ρ₀ + Ḡ_sρ₀²)/ν) | **PROVED** |
| 3 | **Lemma 3** (global Ū energy): 59's level 0 with Ū only | ρ₀(k) ≤ √(1+s²)/(s\|k\|Ω − Ḡ_s − sΓ̄ − s²C̄²/(4ν)), where Γ̄ = sup\|ω̄\|/2 (not sup\|∇Ū\|; §2.3) | **PROVED** |
| 4 | **Lemma 3L** (localized Ū energy): the sup of the SUM replaces the sum of sups | ρ₀ ≤ √(1+s²)/m and ρ₁ ≤ √(1+s²)/(2√((1−ε)νm)), with m = s\|k\|Ω − sup_x[σ̄ + s\|ω̄\|/2 + s²\|Ū\|²/(4εν)] | **PROVED** |
| 5 | Sharpness of Lemma 3L | FD resolvent on the proxy Ū: ρ₀(60) = 0.093 vs Lemma 3L 0.105 (×1.13); ρ₀(80) = 0.060 vs 0.067. The whole-plane Oseen symbol (U = 1) gives 0.083 / 0.055. The numerical κ = ρ₀/ρ₀^{Oseen} is 1.04–1.15 for k = 10–80 | INDICATIVE (FD, truncated domain) |
| 6 | **K_E, fully analytic at the 78/91 main-row sups** (Lemma 3 + Thm 1; Ḡ = Ḡ_s = 12, C̄ = 1.75, C̃ = .25, G̃ = 2) | **191** (q ≤ ½). The 59 value at the same sups is 287–290. With C̃ = 0.5: 283 | formula PROVED; sups ASSUMED |
| 7 | **K_E, Lemma 3L on the proxy Ū** (steady Re 65: C̄ = 1.19, sup\|ω̄\|/2 = 3.56, Ḡ_s = 3.55, wall τ 7.5, bubble to r = 8.7) | **q ≤ ½: 76 / 87 / 127 / 159–169** for (C̃, G̃) = (.25, 1) / (.25, 2) / (.4, 2) / (.5, 2–3). **q ≤ ¾: 54 / 62 / 83 / 100–108**. Grid-converged (±1) | INDICATIVE (proxy Ū, ASSUMED C̃, G̃) |
| 8 | E-block outputs at the design K_E (q = ½) | z_E = ρ₀/(1−θ) = 0.116 / 0.050 and y_E = 2.54 / 1.66 for C̃ = .25 / .5. ‖wAv‖ ≤ 250–330‖wPf‖. The 59 values were z_E = 0.02–0.05, y_E = 0.8–1.4, and 43–49 for Δ | INDICATIVE |
| 9 | What must be certified (§6) | Only pointwise sups of x̄'s harmonics on D, by arb branch-and-bound: one sup of σ̄ + s\|ω̄\|/2 + s²\|Ū\|²/(4εν) per design (s, ε), plus Ḡ_s, C̄, Ḡ, C̃ and G̃. **No resolvent certificate is needed** | OPEN (cheap) |
| 10 | Knock-on effects | T↔E band factor ≈ 2× 59's; Z₂ in the new X_E norm (§5.2); C1(b)/IFACE-REG realization at R₁ (§5.3) | REDUCED / OPEN, inherited |

---

## 1. Setting

- **Domain and spaces.** D = {1 < |x| < R₁}. H is the L²-closure of solenoidal fields with v·n = 0, V = H¹₀(D)² ∩ H, P is the Leray projector, and A = −PΔ with D(A) = H² ∩ V (the 72 convention). The E-block is B_E = {k : |k| ≥ K}, and w_k = |k|^α.
- **Split of the linearization.** U = Ū + Ũ, with Ũ = Σ_{1≤|j|≤J} U_j e^{ijΩt} and J = 25 (x̄ is a trigonometric polynomial).
- **Per-harmonic mean-flow operator.** L_k := ikΩ + νA + P[(Ū·∇)· + (··∇)Ū] : D(A) → H.
- **Compressed oscillatory coupling.** (Bv)_k := Σ_{j≠0, k−j∈B_E} P[(U_j·∇)v_{k−j} + (v_{k−j}·∇)U_j].
- **Tail problem.** (L_E v)_k := L_k v_k + (Bv)_k = P f_k for k ∈ B_E.
- **Pointwise quantities** (x ∈ D):
  - ū(x) = |Ū(x)|;
  - σ̄(x) = |sym∇Ū(x)|_op (the eigenvalues are ±σ̄ because div Ū = 0);
  - ω̄ = curl Ū;
  - C̄ = sup ū, Ḡ = sup|∇Ū|_op, Ḡ_s = sup σ̄, Γ̄ = sup|ω̄|/2;
  - C̃ = Σ_{j≠0} sup|U_j|, G̃ = Σ_{j≠0} sup|∇U_j|_op (U_j complex; |·| is the Hermitian norm).
- **Resolvent constants.** ρ₀(k) := ‖L_k⁻¹‖_{H→H} and ρ₁(k) := ‖∇L_k⁻¹‖_{H→L²}.

## 2. Lemmas on the per-harmonic mean-flow operator

Let v ∈ D(A) and g := L_k v. Write z = ‖v‖, y = ‖∇v‖ and ⟨a, b⟩ = ∫a·b̄. Then

⟨g, v⟩ = ikΩz² + νy² + ⟨(Ū·∇)v, v⟩ + ⟨(∇Ū)v, v⟩,

because ⟨Ph, v⟩ = ⟨h, v⟩ and ⟨νAv, v⟩ = νy².

### 2.1 Structure facts [PROVED]
- **(a) Transport is skew.** ⟨(Ū·∇)v, v⟩ ∈ iℝ. Proof: −½∫div Ū|v|² + ½∮(Ū·n)|v|² = 0, since v = 0 on ∂D. This holds for any Ū·n at R₁. Its modulus is ≤ ∫ū|∇v||v|.
- **(b) Reaction splits.** With S = sym∇Ū and W = skew∇Ū, v̄ᵀSv is real, v̄ᵀWv is purely imaginary, and |W|_op = |ω̄|/2. So Re⟨(∇Ū)v, v⟩ ≥ −∫σ̄|v|² and |Im⟨(∇Ū)v, v⟩| ≤ ∫(|ω̄|/2)|v|².

### 2.2 Lemma 2 (ρ₁ from ρ₀) [PROVED]
The real part gives νy² ≤ ∫σ̄|v|² + ‖g‖z ≤ Ḡ_sz² + ‖g‖z. Hence ρ₁(k) ≤ √((ρ₀(k) + Ḡ_sρ₀(k)²)/ν). ∎

### 2.3 Lemma 3L (localized energy bound) [PROVED]
Fix s > 0 and ε ∈ (0, 1). Define

  S(s, ε) := sup_{x∈D} [σ̄(x) + s|ω̄(x)|/2 + s²ū(x)²/(4εν)],  m := s|k|Ω − S(s, ε).

If m > 0, then L_k is invertible and

  ρ₀(k) ≤ √(1+s²)/m,  ρ₁(k) ≤ √(1+s²)/(2√((1−ε)νm)).

*Proof.*
1. Take Re⟨g, v⟩ + s·sgn(k)·Im⟨g, v⟩ ≤ √(1+s²)‖g‖z.
2. By 2.1 the left-hand side is ≥ ∫[ν|∇v|² − σ̄|v|² + s|k|Ω|v|² − sū|∇v||v| − s(|ω̄|/2)|v|²].
3. Apply Young **pointwise**: sū|∇v||v| ≤ εν|∇v|² + s²ū²|v|²/(4εν). This gives (1−ε)νy² + mz² ≤ √(1+s²)‖g‖z.
4. Hence z ≤ √(1+s²)‖g‖/m. Also (1−ε)νy² ≤ max_z(az − mz²) = a²/(4m) with a = √(1+s²)‖g‖.
5. Invertibility: L_k = (ikΩ + νA) + compact, since A has compact resolvent on the bounded D. So L_k is Fredholm of index 0 and injective, hence invertible. ∎

**Lemma 3 (global)** is the special case in which the sup is split: S ≤ Ḡ_s + sΓ̄ + s²C̄²/(4εν), with ε → 1 for ρ₀. This is 59 §2.1 for Ū alone, with G replaced by Γ̄ via 2.1(b).

**Monotonicity.** For a fixed (s, ε), both bounds decrease in |k|. So sup_{|k|≥K} is attained at |k| = K. One sup S(s, ε) covers the whole tail.

**Why the localization matters.** The bad product C_U√(G_s/ν) of 59 pairs the free-stream speed (far from the wall) with the wall strain (where ū ≈ τd → 0). The sup of the sum sees neither worst case at the same point. On the proxy flow, at k = 60 and the optimal s = 0.72, the sup sits at the shoulder (r ≈ 1.7, θ ≈ 94°, ū = 1.19, σ̄ = 0.12). There the bound is the Oseen resonance at speed 1.2, which the FD resolvent confirms is the actual behaviour (§4).

## 3. Theorem 1 (mean-flow-relative tail inverse) [PROVED]

**Hypotheses.** Let K > 0 and ρ₀ := sup_{|k|≥K} ρ₀(k) < ∞ (e.g. from Lemma 3L), with ρ₁ := sup_{|k|≥K} ρ₁(k) (e.g. from Lemma 2 or 3L). Put δ := (1 + J/K)^α − 1 and

  **θ := (1+δ)(C̃ρ₁ + G̃ρ₀).**

**Conclusion.** If θ < 1, then for every f with ‖wPf‖ := (Σ_{B_E} w_k²‖Pf_k‖²)^{½} < ∞, the tail problem L_E v = Pf has a unique solution v with the following bounds:

- ‖wv‖ ≤ ρ₀‖wPf‖/(1−θ),
- ‖w|k|Ωv‖ ≤ τ₀‖wPf‖/(1−θ), with τ₀ := sup_{|k|≥K} |k|Ωρ₀(k),
- ‖w∇v‖ ≤ ρ₁‖wPf‖/(1−θ),
- ‖wAv‖ ≤ β‖wPf‖/(1−θ), with β := sup_{|k|≥K} ν⁻¹(1 + |k|Ωρ₀(k) + C̄ρ₁(k) + Ḡρ₀(k)).

*Proof.*
1. **Fixed point.** Put R := diag(L_k⁻¹) and look for v = Rg. Then L_E v = Pf ⇔ g = Pf − BRg =: Φ(g).
2. **Weight bound.** For k, k−j ∈ B_E, w_k/w_{k−j} ≤ ((|k−j| + J)/|k−j|)^α ≤ 1 + δ.
3. **Contraction.** Minkowski in ℓ²_k and |Ph| ≤ |h| give

   ‖wBv‖ ≤ (1+δ)Σ_{j≠0}(sup|U_j|·‖w∇v‖ + sup|∇U_j|·‖wv‖) ≤ (1+δ)(C̃‖w∇v‖ + G̃‖wv‖).

   Since ‖w∇Rg‖ ≤ ρ₁‖wg‖ and ‖wRg‖ ≤ ρ₀‖wg‖, the map Φ is a θ-contraction on ℓ²_w(H). Its unique fixed point satisfies ‖wg‖ ≤ ‖wPf‖/(1−θ).
4. **Uniqueness.** If v solves L_E v = Pf, then g := (L_k v_k) is a fixed point of Φ, and v = Rg because each L_k is injective.
5. **Level-2 bound, by bootstrap, with no pairing.** νAv_k = g_k − ikΩv_k − P[(Ū·∇)v_k + (∇Ū)v_k]. So ν‖Av_k‖ ≤ (1 + |k|Ωρ₀(k) + C̄ρ₁(k) + Ḡρ₀(k))‖g_k‖.
6. The ‖w|k|Ωv‖ bound is the per-k bound |k|Ω‖v_k‖ ≤ τ₀‖g_k‖. ∎

**Remarks.**
- (i) This is the ℓ² test the 68 referee asked for, but with the resolvent norm replaced by the PROVED Lemma 3L bound. A certified numerical ρ₀ could replace it and would gain at most ×1.1–1.15 (§4).
- (ii) Sharper variant: θ′ := (1+δ)·sup_k Σ_j ‖P[(U_j·∇) + ∇U_j]L_{k−j}⁻¹‖ ≤ θ. It is not used here.
- (iii) Nothing here needs H-commutation, K > J/2, the pressure identity D1-b, or level-2 coercivity. The 59 level-2 cost (+40% in K) disappears.
- (iv) The weight α = ½ costs δ ≤ 0.14 at K = 87 and δ ≤ 0.08 at K = 160.

## 4. Sharpness check: FD resolvent on the proxy Ū [INDICATIVE]

**Method** (`ke_resolvent.py`):
- Unknowns are the disturbance (ψ′, ω′) on 1 < r < R_c, in ξ = log r and θ, with second-order FD and Thom closures (ψ′ = ψ′_r = 0 at both ends).
- The H-norm is the Dirichlet integral of ψ′, which is conformally invariant, so E = DᵀD with D the forward-difference gradient.
- Forcing is f = ∇^⊥χ with χ = 0 on both circles.
- So ρ₀ = σ_max(DXDᵀ), where X is the ψ-block of the inverse restricted to the vorticity rows. It is computed by Lanczos with full reorthogonalization.

**Proxy Ū.**
- It is the steady symmetric Re = 65 base flow on R = 40 (Newton, continuation Re 5 → 65, residual 6e-10).
- Recirculation reaches r = 8.7 (L/D ≈ 3.8, which matches the literature value 0.058·Re).
- Wall τ_max = 7.5, consistent with 60's 6–7 for the mean flow.
- The time-mean flow of the orbit has a shorter bubble and similar wall shear. The binding point (the shoulder) is insensitive to this.

| k | ω | FD ρ₀ (proxy Ū; R_c, grid) | Lemma 3L bound | Oseen symbol, U = 1 | potential-flow Ū (FD) |
|---|---|---|---|---|---|
| 10 | 4.2 | 1.97 (10, h .03, N_θ 256) | — (not coercive) | 1.90 | — |
| 20 | 8.4 | 0.575 | — | 0.513 | — |
| 30 | 12.6 | 0.281 | 0.458 | 0.251 | — |
| 40 | 16.8 | 0.178 (4, h .02, N_θ 384) | 0.218 | 0.155 | 0.212 |
| 60 | 25.2 | 0.093 | 0.105 | 0.083 | 0.118 |
| 80 | 33.6 | 0.060 | 0.067 | 0.055 | 0.078 |

- κ = FD/Oseen is 1.04–1.15. The wake's non-normality does not amplify at these frequencies; the gain is the free-stream Oseen resonance at local speed ≈ 1.2.
- The potential flow has speed 2 at the shoulder, which gives κ ≈ 1.4, consistent with this explanation.
- Caveats:
  - Truncated domains and FD under-resolution at large r and k (≤ 5 points per wavelength at r = 10, k = 30).
  - This proxy is not x̄'s Ū.
  - The numbers only show that Lemma 3L is within ≈ 15% of the true ρ₀ for k ≥ 40. **Nothing in the proof uses them.**

## 5. K_E and the E-block constants [INDICATIVE]

### 5.1 Tables
(`ke_local.log` and `ke_local_fine.log`. Proxy sups: C̄ = 1.19, Γ̄ = 3.56, Ḡ = 7.10, Ḡ_s = 3.55. Far field r > 40: ū ≤ 1.0, |∇Ū| ≤ 0.02; changing this to 1.05 / 0.1 does not change any entry.)

| C̃ | G̃ | K_E(½), Lemma 3L | K_E(½), Lemma 3 (same proxy, global sups) | K_E(¾), 3L | K_E(¾), 3 |
|---|---|---|---|---|---|
| 0.25 | 1.0 | **76** | 108 | **54** | 85 |
| 0.25 | 2.0 | **87** | 118 | **62** | 91 |
| 0.40 | 1.5 | **121** | 158 | **80** | 112 |
| 0.40 | 2.0 | **127** | 163 | **83** | 116 |
| 0.50 | 2.0 | **159** | 200 | **100** | 135 |
| 0.50 | 3.0 | **169** | 209 | **108** | 141 |

- **Compared with 59/78 at their own sups:**
  - Lemma 3 + Thm 1 with G = G_s = 12, C_U = 1.75, (C̃, G̃) = (.25, 2) gives **191**, against 287–290 (`ke_threshold.log [2]`); with C̃ = .5 it gives 283.
  - So even with no localization and the old sups, the Ū/Ũ split alone saves ≈ 1/3.
- **Realistic amplitudes.**
  - G̃: the wall part is 2·max|ω̂₁| + 2·max|ω̂₂| ≈ 0.69 (the 02 v11 FreeFEM table). The interior near-wake part is ≈ 1–2, giving **G̃ ≈ 1.5–2**.
  - C̃ = 2 sup|Û₁| + … is the peak oscillation speed. At Re 65 the literature gives v′_rms ≈ 0.25–0.3, i.e. an amplitude of ≈ 0.35–0.45. The 78 main-row 0.25 is probably low: **C̃ ≈ 0.4** (INDICATIVE, recalled from memory, not re-sourced).
  - **Design value: K_E(½) ≈ 125, K_E(¾) ≈ 82** (range 87–160 / 62–100 for C̃ ∈ [.25, .5]).
- **The threshold is dominated by C̃ρ₁.** At K_E, C̃ρ₁ ≈ 0.35–0.4 and G̃ρ₀ ≈ 0.1. ρ₁ ≈ 1/(νkΩ) is the Oseen resonance (k ≲ 1/(νΩ) ≈ 77) and cannot be beaten by any bound on ‖∇L_k⁻¹‖. **The next lever is the size of C̃** (a local/weighted oscillation norm), not ρ.

### 5.2 E outputs and knock-ons
- At the design points (q = ½): z_E = 0.116 / 0.050, y_E = 2.54 / 1.66, τ₀ ≈ 2.2 / 1.6, and ‖wAv‖ ≤ 328 / 248 per ‖wPf‖ (C̃ = .25 / .5).
- **The E-block starts lower, so its inverse is weaker.** The band factor C⁺y_E + G⁺z_E (C⁺ = C̃/2, G⁺ = G̃/2) is 0.44 / 0.46, against 59's 0.16–0.31. With 59/47's T factors, ℓ_TE rises from ≤ 0.23 to ≈ 0.2–0.45. **This must be re-run in the 75 Schur gluing.** It stays < 1 in every row, but it is no longer negligible.
- **Z₂ (replaces 59 §4.4).** Take X_E := max(a₀‖w|k|Ωv‖, a₁‖w∇v‖, a₂‖wAv‖). Agmon (with 72's ‖Δv‖ ≤ 5.26‖Av‖) gives

  Σ_k‖v_k‖_∞ ≤ c_∞·Ω^{−½}·(Σ_{|k|≥K}|k|^{−2})^{½}·(a₀a₂)^{−½}·‖v‖_{X_E},  with Σ|k|^{−2} ≈ 2/K.

  This is finite *without* level-2 coercivity, and better summable than 59's |k|^{−3/2}. The larger β (×5–7 vs 59) enters only as √β, i.e. ×2.3–2.6 in the Lip rows carrying c_∞. PROVED as a formula; the numbers are for the Z₂ owner.

### 5.3 Realization at R₁ (inherited C1(b)/IFACE-REG)
- Thm 1 and the bootstrap are stated with v = 0 at R₁, the standard Stokes realization.
- 59's V_E adds ∇v = 0 at R₁ (clamped). Lemmas 2 and 3L hold verbatim there, because the test function v itself is in V_E. But the equation then holds only weakly (tested on V_E), so step 5 (the A-bootstrap) is unavailable.
- **Recommendation:** use the Dirichlet realization for the E-block. The Agmon bound on the interface annulus [98, 100] then uses odd reflection across R₁ (v = 0 there suffices for H², since the reflected ∂_r v is continuous) instead of zero extension. The reflection constant, including curvature, is a new ≤ O(1) item for IFACE-REG. OPEN, cheap.

## 6. What needs arb certification, and how

All items are sups of explicit trigonometric/Chebyshev polynomials: x̄'s harmonics in the Spec (ξ, φ) chart on D = [0, log 100] × S¹. Method: branch-and-bound over (ξ, φ) boxes with arb/Taylor-model enclosures of ψ̄ and its derivatives up to order 2 (the chart Jacobian is included; the `delta` map is an exact polynomial, DCHEB). This is the same machinery as `gw_cw.py`/50/42, but rigorous.

| quantity | used in | cost |
|---|---|---|
| S(s*, ε*) = sup_x[σ̄ + s*\|ω̄\|/2 + s*²ū²/(4ε*ν)] for one (s*, ε*) per design (plus a 2nd pair if ρ₀ and ρ₁ are optimized separately) | Lemma 3L → ρ₀, ρ₁ at K_E and, by monotonicity, all \|k\| ≥ K_E | 1–2 B&B sups of the k = 0 field |
| Ḡ_s = sup σ̄ | Lemma 2 (optional, min with 3L) | 1 sup |
| C̄ = sup ū, Ḡ = sup\|∇Ū\|_op | β (level 2 bootstrap) | 2 sups |
| C̃ = Σ_{1≤\|j\|≤25} sup\|U_j\|, G̃ = Σ sup\|∇U_j\|_op | θ | 2 × 25 harmonic sups (U_{−j} = Ū_j, so 25 each) |
| δ, θ, m, the ρ's, τ₀, β | Thm 1 | arb scalar arithmetic |
| (optional) certified ‖L_k(Ū)⁻¹‖ | would gain ≤ 15% | not recommended |

**Chart caveat.** If the production x̄ uses the phase-conjugated variables (spec_core `set_conj(on=True)`), the E-block operator must be written for the lab-frame harmonics. The sups are then those of the lab-frame U_j, and the Φ-derivative corrections enter L_k. Current scripts run with CONJ off.

**Minimal missing input to turn §5 into numbers.** The x̄ orbit fields on D, i.e. the rdeal orbit, or FreeFEM mean/harmonic fields for an indicative pass. `ke_local.py` takes (ξ, θ, ψ̄, ω̄) on a log-polar grid; a converter from the Spec chart or FreeFEM is not written.
- The sandbox `orbit65_N24_Np25_K2.npy` is **unusable**: it stores Re = 50, and its mean wall vorticity oscillates in sign on every other node (−8 … +11), so it is under-resolved or aliased.

## 7. Status table

| item | status | evidence |
|---|---|---|
| Thm 1 (mean-relative Neumann tail inverse, ℓ²_w, level 2 by A-bootstrap) | **CLOSED (PROVED)** | §3 |
| Lemma 2 (ρ₁ ≤ √((ρ₀ + Ḡ_sρ₀²)/ν)) | **CLOSED (PROVED)** | §2.2 |
| Lemma 3 / 3L (global and localized energy bounds for L_k(Ū)⁻¹; Im reaction via \|ω̄\|/2) | **CLOSED (PROVED)** | §2.3 |
| K_E value | **REDUCED**: 191 at the 78 main-row sups (analytic, same inputs as 59); ≈ 87–160 (q ½), 62–100 (q ¾) on the proxy Ū; design ≈ 125 / 82 | ke_threshold.log, ke_local*.log |
| Sharpness (Lemma 3L vs true resolvent) | INDICATIVE, within ×1.15 | ke_resolvent_sandbox2.log |
| arb sups (S(s*, ε*), Ḡ_s, C̄, Ḡ, C̃, G̃) | **OPEN**, cheap. Needs the x̄ fields | §6 |
| T↔E / Schur gluing with the new (weaker) E constants | OPEN (re-run 75 with z_E, y_E of §5.2) | §5.2 |
| Z₂ in the new X_E | formula PROVED; numbers OPEN | §5.2 |
| Dirichlet vs clamped realization at R₁; reflection Agmon constant | OPEN (IFACE-REG, inherited) | §5.3 |

## 8. Self-referee (adversarial)

- **R1. Is Lemma 3L really legitimate with a pointwise Young inequality?** Yes. All three integrands are pointwise. ∫sū|∇v||v| ≤ ∫(εν|∇v|² + s²ū²|v|²/(4εν)), and |(Ū·∇)v| ≤ ū|∇v|_F with y² = ∫|∇v|_F². The only global step is taking sup_x of the bracket. ✓
- **R2. Im-reaction via |ω̄|/2.** v̄ᵀSv is real and v̄ᵀWv is imaginary for real S = Sᵀ and W = −Wᵀ. |W|_op = |ω̄|/2 in 2D. ✓ This also improves 59 (G → Γ̄ ≈ G/2 at the wall). Here it moved K_E by ≤ 1, because the binding point is the shoulder, not the wall.
- **R3. Does Thm 1 hide a crossing issue?** The coupling can connect k > 0 to k′ < 0 only if 2K ≤ J. The proof never uses a sign structure, only ℓ² Minkowski. ✓
- **R4. sup over k of ρ₁ vs per-k.** The contraction needs ‖w∇Rg‖ ≤ (sup_k ρ₁(k))‖wg‖. By monotonicity in k for fixed (s, ε), the sup is the value at K. The scripts take suffix maxima. ✓
- **R5. Fredholm/invertibility of L_k.** A has compact resolvent on bounded D. The lower-order terms are A^{½}-bounded, so L_k − (ikΩ + νA) is relatively compact, the index is 0, and injectivity gives invertibility. ✓
- **R6. Weaker E constants.** This is real (§5.2): y_E grows ×2–3 because the block starts at k where ρ₁ ≈ 1/(νkΩ) ≈ 1.3–2.4. It is the price of a low K_E. It must be re-checked in the 75 Schur/ε budget, **which is precisely where 75 needs ε ≲ 3e-3 on the coupled core, and the core is now ≤ K_E ≈ 80–125 harmonics instead of 290.** Net effect on cost: 68's corrected banded cost scales ∝ K, so ≈ ×0.3–0.45.
- **R7. Is the proxy flow representative?** It is the steady (not mean) flow. The steady flow has a longer bubble and a slightly higher wall shear. The binding sup sits at the shoulder (ū ≈ 1.2, σ̄ small), which is set by the potential-like outer flow and is robust. If x̄'s Ū had ū_max = 1.35, K_E would rise by ≈ (1.35/1.2)² ≈ 25%. **The C̃, G̃ values are ASSUMED** and dominate the uncertainty (factor 2 in K_E across [.25, .5]).
- **R8. The FD resolvent.** Domains are truncated (R_c ≤ 10), second order, and under-resolved at large r and k. It is used only as a sanity check that the energy bound is not wildly pessimistic. κ ≈ 1.1 is plausible physically (Oseen resonance at local speed). **Not load-bearing.**
- **R9. Missing terms?** There is no weight commutator beyond δ: the weights act on k and the coupling is handled by Minkowski with the ratio bound. P is a contraction in H. The reaction with U_j uses |∇U_j|_op ≤ Frobenius. The E↔core/T band terms are outside Thm 1 (gluing, §5.2). ✓
- **R10. Could q = ¾ be used?** The inverse is exact via the Neumann series, so q enters only as 1/(1−θ) in the constants: ×2 at ¾, which worsens §5.2's band factor to ≈ 0.9. **Stay at q = ½ unless the Schur gluing has room.**

## 9. Proposed ledger lines (02 not edited)
- **85 A1 part 1:**
  - Thm 1 (mean-flow-relative Neumann inverse for |k| ≥ K_E), Lemma 2 and Lemma 3/3L are PROVED. θ = (1+δ)(C̃ρ₁ + G̃ρ₀), with ρ₀ and ρ₁ from the localized energy bound m = s|k|Ω − sup_x[σ̄ + s|ω̄|/2 + s²|Ū|²/(4εν)]. Level 2 comes by A-bootstrap: there is no level-2 coercivity and no D1-b term in E.
  - K_E(½) is 191 at the 78 main-row sups (was 290). On the steady-Re65 proxy Ū it is 87 / 127 / 160 for C̃ = .25 / .4 / .5, and K_E(¾) is 62 / 83 / 100. All INDICATIVE.
  - Lemma 3L is within ×1.15 of the FD resolvent.
  - OPEN: arb sups of x̄ (§6), the Schur re-glue with the weaker E constants, and the R₁ realization.
