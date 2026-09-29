# 47 — D1 decision: sup/Wiener spatial tail vs energy-norm tail component

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG "2026-09-28 referee of 47", verdict ACCEPT-WITH-NOTES; the decision D1 = E stands). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> - **C1 (gap, add to D1-b).** (a) H²-bubbles (1−ξ²)²P_n^{(2,2)} are not H³-conforming across elements (ψ″(±1) ≠ 0 ⇒ ‖Δu_t‖ = ∞): use (1−ξ²)³ bubbles or 34's ψ/ω pair; same for the angular tail 𝔄_e. (b) The tail needs ψ = ψ′ = ψ″ = 0 at r = R₁ = 100; otherwise the boundary terms ∮ū∂_nu and ½∮(U·n)|∂_nu|² (Péclet ≈ C₀/(νΛ) ≈ 8 at Λ = 4) destroy q₂ < 1 in the far element. §2.1's "only the wall is OPEN" is wrong.
> - **C2.** ⟨(u·∇)U, Δu⟩ needs G_full = sup|∇U|, not sup|sym∇U|: q₂ = (G_sym/Λ₂² + G_full/(Λ₁Λ₂))/ν (≈ ×1.5 in q at the wall, ×1.22 in Λ, ×~1.5 in n). Apply in P10-2.
> - **C3.** c_E = √2 "for a flat wall" is FALSE (odd reflection is H² only if ∂_n²u = 0; needs a Hestenes/Seeley 3-term reflection; the non-convex exterior of the disc adds a curvature term; a second extension is needed at r = 100). **c_E OPEN, O(5–30) plausible.** Scales the interface bridge (up to ~600) and the tail×tail row 39c_E/θ_T; re-check the window κ_ct < θ_T ≲ 10³/C_∇ with c_E. D1-b must bound c_E before sizing θ_T.
> - **C4.** "Level 1 PROVED" holds for u ⟂ P_N, but ψ-bubble tails give u_θ = −∂_rψ not ⟂ P_N and polar Δ couples r, θ: **relabel INDICATIVE for T** (route: Poincaré on antiderivatives, ψ″ ∝ P_{n+2}).
> - **C5.** Row 7 should read: "exact ‖S‖ 1.5–4× below the sup Z₀ (1.5× at R = 20, M/R = 6); the certifiable bound (1.8–9.0) is NOT better than the sup-route Z₀ (0.82–5.6) on the high-Pe rows; test is level 1, not level 2".
> - **C6.** Zero-mean Schur rule: Λ = ΔU/(2ν) gives 0.64, not ≤ 0.5; use **Λ_θ ≥ ΔU/(1.6ν)** (ring-Fourier Np ×~1.25).
> - **C7.** The size table uses different rules for the two routes (sup: 1.2Λ per unit length, M = 2.44Λr; energy: ≈ 0.5Λ, M = Λr): ~×5 of the n-ratio is rule asymmetry. Normalised, E is still ≥ 10²× smaller in n; the claim survives.
> - **C8.** A contains −L_tt⁻¹L_tc C; its norm must enter ‖A‖ in the Y-bound and Z₂ (§4.1 uses ‖A_tt‖ only). The tail×tail Lip row misses the factor 2 of the symmetric B.
> - **C9.** Time-tail H² gap confirmed (∇K ∉ L², log): the b-row is unbounded at level 2. GP-E is the exit to evaluate first, but K_E ≈ 100 omits the Re⟨i·sgn·(U·∇)v, v⟩ term beyond the C₀ bound and the core↔GP-E Schur term, and needs C1(b) at R₁. Stays INDICATIVE.
> - R4 (ρ ≤ 1.01) confirmed as a real constraint on the tail-touching slots of 19/26.


2026-09-28. This answers 02 v10–v13 **D1**. It is x̄-free: every local sup (G, G_tot, C₀, C_osc, ΔU_θ) is 37's ASSUMED round value. **02_LEAF_LEDGER.md was not edited.** No other proof file was edited.

**New scripts** (float, INDICATIVE; all together take under 6 min):
- `scripts/d1_sizes.py` → `d1_sizes.log`, `d1_sizes.json`. Required Λ per element, block sizes n = 4·Nx·Np, and certinv cost, for both routes. Under 5 s.
- `scripts/d1_bridge.py` → `d1_bridge.log`. Bridge constants (Agmon, Hölder, Ladyzhenskaya, I_W), radial tail Poincaré constants, and the time-bridge factor. About 6 s.
- `scripts/d1_glue1d.py` → `d1_glue1d.log`. A 1-D test of the energy gluing on 37 §5's model rows. About 2 min.
- `scripts/d1_glue1d_scan.py [zm]` → `d1_glue1d_scan.log`. A Λ-scan of the Schur coupling ‖S‖, for mean drift and for a zero-mean coefficient. About 3 min.

Parameters: ν = 2/65, Ω = 0.42 (worst end), K_GP = 287, κ_R = 142.48. The elements are 33 (a1)'s 15 elements: edges 1, 1.5, 2.5, 4, 12, …, 100. Labels are PROVED, COMPUTED-RIGOROUS, INDICATIVE and OPEN, as in 15/37/42.

## 0. Decision and status

**DECISION: switch to the energy tail (option E).** The spatial complement of the certified core on D becomes a Hilbert component T of X, at the velocity-H² level, in ℓ²_k. The sup/Hölder slots of 15/18 stay on the core span, the exterior, the collar/interface rows and the time tail. Lemma ST (37/42) is no longer on the critical path. It becomes a fallback with no role in the recommended design.

Why:
1. **Size.** On the same element layout and the same ASSUMED sups, option E needs **n ≈ 0.75–2.0e6 per harmonic** (ring-variable Np). The sup route needs **3.6e8** with 37's own budget at 42's rigorous constants, **1.7e9** with 42's localised rigorous q ≤ 0.25, and **9e9** at the binding q ≤ 0.07 (Π₂ factor about 11). That is ×10²–10⁴ in n. In certinv cost it is **×10⁴–10⁸**. §4.
2. **What sets the threshold.** The sup route's threshold is controlled by C_osc/(νΛ) (the oscillating drift cannot be frozen) and by 42's outer localisation charge (2C₀ + C_osc)(1/ρ + 1.5)f₂/(νΛ²). The energy route's coercivity threshold sees only G_tot, because transport is skew in space–time L². The energy route does have its own Péclet-type cost: the Schur coupling of the gluing, §5.3. On ring-global Fourier angles that cost is **×2.6 in n**, and it can be removed with angular sectors. Even so it stays **≥ 10²× cheaper** than the sup route.
3. **Proof burden.** The sup route still has OPEN items that no computation closes: the outer b-row (q_b ≈ 10²), the e₀-Hölder row and the e-row, all of which need s-dependent kernels (42 #8, #10, #11). The energy route's OPEN items (§7) are standard-type estimates with explicit constants.

**Honest caveat.** Neither route is feasible with **dense** certinv. At the x̄ basis floor alone (N_tot 250, Np 351, so n = 3.5e5), the dense model gives **788 h per harmonic**. Option E therefore *requires* the structured (static-condensation) certinv of 33 (c)/38. That is a new, separate D-item (§4, D1-c).

| # | item | result | label |
|---|---|---|---|
| 1 | Tail norm (§1) | T = ℓ²_{\|k\|<K_GP} of div-free u = ∇^⊥ψ with ψ in the element-bubble ⊕ angular-high stream-function tail, ‖u_t‖_T = (Σ_k‖Δu_{t,k}‖²_{L²(D)})^{1/2}. Y_T = ℓ²_k L²(D) (velocity-form residual). X_E = max(X_S\|_core, θ_T‖·‖_T); Y_E = Y_S + θ_Y‖·‖_{Y_T} | DEFINED |
| 2 | Tail coercivity and contraction (§2) | Re⟨L u, −Δu⟩ ≥ ν(1 − q₂)‖Δu‖², **q₂ = 2G_tot/(νΛ_P²)**, element-local. ‖L_tt⁻¹‖_{Y_T→T} ≤ 1/(ν(1 − q₂)) | PROVED (periodic/whole-plane model, and IMS-free element-local version); wall and pressure boundary term OPEN **[RC-28 C1, C2: outer boundary r = 100 also OPEN; G_full in the cross term]** |
| 3 | Tail Poincaré (§2.2) | Level 1 radial: √((N+1)(N+2))/a, PROVED. Level 2 (‖∇u‖ ≤ ‖Δu‖/Λ): float ≈ level 1 (ratio 0.86–1.03) | L1 PROVED; L2 INDICATIVE **[RC-28 C4: L1 INDICATIVE for the ψ-bubble tail T]** |
| 4 | Bridge H² → sup/C^α (§3) | ‖u‖_∞ ≤ π^{−1/2}‖u‖^{½}‖Δu‖^{½} ⇒ ≤ **0.564·c_E/Λ_P·‖Δu‖**; [u]_{¾} ≤ **0.866·c_E·Λ_P^{−1/4}‖Δu‖**; ‖W⁻²‖_{L²(D)} = **1.584** | formulas PROVED (ℝ²); c_E (the extension across the wall) OPEN, √2 for a flat wall **[RC-28 C3: √2 is FALSE; c_E OPEN, O(5–30)]**; numbers COMPUTED (float quadrature for I_W) |
| 5 | Lip(DF) new rows (§4.1) | T-rows: 2θ_Y I_W C_∇; (θ_Y/θ_T)(1/Λ + C_∇/Λ²)/√2; (θ_Y/θ_T²)·√(2K_GP)·0.564c_E/Λ². S-rows fed by T: κ_R-weighted bridge. Scale-free Z₂ entries ≪ the existing ‖A‖·Lip ≈ 7.9e5 | formulas PROVED given the bridge; C_∇ and c_E OPEN |
| 6 | Gluing (§5) | A = C + L_tt⁻¹P_T(I − LC) ⇒ **Z₀ = max(κ_ct/θ_T, ‖S‖_T) + ε_core, S = L_tt⁻¹L_tc C L_ct**. There is no Π₂ factor, and q does not multiply κ | algebra PROVED; κ_ct, S OPEN (need x̄) |
| 7 | 1-D gluing test (§5.2) | ‖S‖ is 2–4× below the sup-route Z₀ of 37 §5 on every row. It fails (> 1) at the same high-Péclet, O(1)-variation rows **[RC-28 C5: exact ‖S‖ 1.5–4× below; certifiable bound not better on high-Pe rows]** | INDICATIVE |
| 8 | Schur Péclet rule (§5.3) | certifiable ‖S‖ ≲ 0.5 needs **ΔU/(νΛ) ≲ 2** in any basis direction whose transport coefficient varies by O(1). Polar angles: u_θ ~ −sin θ on every ring ⇒ Λ_θ ≳ 16–24, or angular sectors | INDICATIVE (1-D) |
| 9 | Sizes (§4) | see the table in §4 | INDICATIVE |
| 10 | Recommendation | **E**, with the D1-a…D1-e follow-ups in §7 | — |

---

## 1. The energy tail norm (precise)

**Domain and harmonics.** D = {1 ≤ r ≤ R₁ = 100}. The tail component covers harmonics |k| < K_GP. For |k| ≥ K_GP the existing sup-GP time tail (19/26) is unchanged; §6 gives an alternative.

**Core.** Let J ⊂ X_S be the certified core span: stream function ψ_c in 34's radial elements × angular Fourier |m| ≤ M_e, with 34's interface rows. The existing 15/18 slots (a₀, e₀, e, d½, b, n_v, p̂, …) are applied **to J-functions only**.

**Tail space.** For each |k| < K_GP:

  T_k := { u = ∇^⊥ψ : ψ ∈ H³(D), ψ = ∂_nψ = 0 on r = 1, ψ ∈ 𝔅_e ⊕ 𝔄_e on each element e }.

Here:
- 𝔅_e (radial tail) is the span of the element H²-bubbles (1 − ξ²)²P_n^{(2,2)}(ξ) with n > N_e − 4, times any angular dependence;
- 𝔄_e (angular tail) is (radial degree ≤ N_e, C¹ across elements) ⊗ span{e^{imθ}: |m| > M_e}.

With this choice:
- u is div-free by construction;
- the no-slip wall condition is built in (ψ = ∂_nψ = 0);
- **X_E = J ⊕ T ⊕ (exterior, collar, time tail) is a direct sum.** Every C¹ stream function on an element splits into Hermite-vertex + low-bubble + high-bubble parts, and every function splits into angular low + high parts. This resolves 37 §3's broken-element consistency: the core is conforming and the tail is bubble-type.

**Norms.**
- ‖u_t‖_T := (Σ_{|k|<K_GP}‖Δu_{t,k}‖²_{L²(D)})^{1/2}. This is unweighted ℓ²_k, which is **required**: any time weight w_k breaks space–time skewness by Σ_j(w_k/w_{k−j} − 1)sup|U_j|, and that reintroduces C_osc/(νΛ).
- ‖f‖_{Y_T} := (Σ_k‖f_k‖²_{L²(D)})^{1/2}. f is the velocity-form tail residual P_T F, where P_T is the ⟨·, −Δ·⟩-orthogonal projection onto T.
- **X_E norm:** ‖x‖ = max(‖x_S‖_{X_S}, θ_T‖u_t‖_T).
- **Y_E norm:** ‖y‖ = ‖y_S‖_{Y_S} + θ_Y‖y_T‖_{Y_T}.
- θ_T and θ_Y are free scalings, as with σ_b in 24.

**Why H² (level 2) and not level 1.** An H¹ velocity tail has no sup bound in 2-D, and the interface rows need sup W|u| on [98, 100] (n_v, T-row, P̃). The log-divergence Σ_m 1/m (§3) shows level 1 does not reach them. Level 2 gives velocity sup and C^α (§3).

**What level 2 does *not* give.** It gives no sup of ω_t, so the tail cannot feed the vorticity sup slots e₀, d½, b. §4.1 and §6 route around this.

## 2. Coercivity and the tail contraction

### 2.1 Level-2 energy identity [PROVED in the periodic/whole-plane model; wall OPEN] **[RC-28 C1: outer boundary r = 100 and H³-conformity also OPEN]**
L u = iΩk u − νΔu + P[(U·∇)u + (u·∇)U], with U(x,t) = Ū + Σ_j U_j e^{ijΩt}, div U = 0, and P Leray.

Pair with −Δu in space–time L², where −Δu is div-free and in T:
- Re⟨iΩk u, −Δu⟩ = 0.
- Re⟨(U·∇)u, −Δu⟩ = Σ_i Re⟨(∂_iU·∇)u, ∂_iu⟩ + Σ_i Re⟨(U·∇)∂_iu, ∂_iu⟩. The second sum is **0** by skewness, which holds in space–time for real U(x,t). The first is ≤ G_tot‖∇u‖².
- |⟨(u·∇)U, Δu⟩| ≤ G_tot‖u‖‖Δu‖.

So Re ≥ ν‖Δu‖² − G_tot(‖∇u‖² + ‖u‖‖Δu‖). With the tail Poincaré constants ‖∇u‖ ≤ ‖Δu‖/Λ₂ and ‖u‖ ≤ ‖∇u‖/Λ₁:

  **Re⟨Lu, −Δu⟩ ≥ ν(1 − q₂)‖Δu‖²,  q₂ = G_tot(1/Λ₂² + 1/(Λ₁Λ₂))/ν ≈ 2G_tot/(νΛ_P²).**

Hence ‖L_tt⁻¹‖_{Y_T→T} ≤ 1/(ν(1 − q₂)) by Lax–Milgram. This is an **exact** inverse bound, not a parametrix: I − L_tt⁻¹L_tt = 0 on T. **The "tail contraction" is q₂ itself.** There is no Π₂ factor, because P_T is an orthogonal projection of norm 1.

**Element-local form (PROVED, no cutoff needed).** Poincaré holds element by element, because the tail's element restrictions are themselves tails. So Σ_e G_e‖∇u‖²_e ≤ Σ_e (G_e/Λ_e²)‖Δu‖²_e, and q₂ = max_e 2G_e/(νΛ_e²).
- 37 §6's worry about localisation cost ("|U||∇χ|/χ") does not arise: transport is skew globally, and no cutoff is used.
- The only cost is that G_e is a ring/element max, since angular Fourier cannot localise sectors.

**OPEN (wall).** With a wall, −Δu is not div-free and Leray-compatible. The pressure term ⟨∇p, Δu⟩ and the boundary term ∫(U·∇u)·∂_nu (zero because U = 0 on the wall) must be handled with the Stokes operator A_S in place of −Δ. This is standard 2-D NS H² theory, but it needs explicit constants: **D1-b**. **[RC-28 C1(b): at r = R₁ the tail needs ψ = ψ′ = ψ″ = 0, else U·n ≠ 0 gives a Péclet ≈ 8 boundary term]**

### 2.2 Tail Poincaré constants
- **Level 1, radial** [PROVED]: for u ⟂ P_N on [−1, 1], ‖u′‖² ≥ ∫(1 − x²)|u′|² = Σ_{n>N} n(n+1)|c_n|²‖P_n‖² ≥ (N+1)(N+2)‖u‖². So Λ_r = √((N+1)(N+2))/a, times the r-weight ratio √(r_a/r_b) on L²(r dr).
- **Angular** [PROVED]: exact, (M+1)/r_max.
- **Level 2** [INDICATIVE, `d1_bridge.py`]: the min of ‖u″‖/‖u′‖ on the Legendre tail, truncated at K = 140, is 7.57, 14.9, 26.5 and 48.0 at N = 5, 10, 20 and 40, i.e. 0.86–1.03 × level 1. A truncated minimum is an upper bound on the true infimum, so this is not rigorous. The level-2 constant for the H²-bubble ψ-tail is **OPEN** (D1-b).

## 3. The bridge (T → sup/Hölder slots), with constants

All formulas are PROVED on ℝ² by a Fourier split; the numbers come from `d1_bridge.py`. E denotes an H²-extension across the wall r = 1. For a flat wall, odd reflection preserves H² and gives ‖E‖ ≤ √2 on both ‖·‖ and ‖Δ·‖. For the circle, c_E is **OPEN** (it is a Kelvin-inversion Jacobian factor). **[RC-28 C3: the flat-wall √2 claim is false; c_E OPEN, O(5–30)]**

| bridge | constant | with tail Poincaré |
|---|---|---|
| Agmon: ‖u‖_∞ ≤ π^{−½}‖Eu‖^{½}‖ΔEu‖^{½} | π^{−½} = 0.5642 | **‖u‖_∞ ≤ 0.564·c_E·‖Δu‖/Λ_P** |
| Hölder: [u]_α ≤ C_α‖u‖^{(1−α)/2}‖Δu‖^{(1+α)/2} | C_{½} = 0.863, C_{¾} = 0.866 | **[u]_{¾} ≤ 0.866·c_E·Λ_P^{−¼}‖Δu‖** |
| Ladyzhenskaya, vector, H¹₀ | ‖u‖₄² ≤ √2‖u‖‖∇u‖ | ‖u‖₄² ≤ √2‖∇u‖²/Λ_P |
| pointwise data → L²: ‖f‖_{L²(D)} ≤ I_W sup W²\|f\| | **I_W = ‖W⁻²‖_{L²(D)} = 1.584** (cf. \|D\|^{½} = 177) | — |
| sup W\|f\| → L² | ‖W⁻¹‖_{L²(D)} = 8.52 | — |
| weighted sup slot on D | W ≤ κ_R = 142.48 | sup W\|u_t\| ≤ 80.4·c_E‖Δu_t‖/Λ_P |
| time: tail (\|k\| < K_GP) → GP rows (\|k\| ≥ K_GP) | C_t ≤ (1+K_GP)ρ^{K_GP}Σ_d(ρ r_U)^d = **123** (ρ = 1), 2.2e3 (ρ = 1.01), with r_U ≈ 0.3 per harmonic ASSUMED | — |

**Which sup rows actually receive tail input:**
1. **Interface rows on [98, 100]** (n_v, T-row, P̃ on A). These are velocity-level, so the bridge suffices. The local Λ_P at r ≈ 100 is about 4 (energy q = 0.3), which gives a factor of about 20·c_E per unit ‖Δu_t‖.
2. **GP rows |k| ≥ K_GP** via U_j u_{t,k−j}. The d½ and e₀ outputs of the GP parametrix from data curl f with f ∈ H¹ are bounded by ‖K_k‖_{L²}·‖∇f‖, where ‖K_k‖₂ ≈ (8νΩk)^{−½} = 0.18 at k = 287 (no drift, INDICATIVE). The **b-row output is NOT bounded**, because ∇K ∉ L² (log). This is the one structural gap of level 2. The options are in §6.
3. **Core Q-rows.** They receive tail input only as ⟨u_t, L*t_i⟩. That needs only L², and it is the finite constant κ_Q := ‖C Q‖_{L²(D)→X_S}. certinv can compute it with L²-weighted columns (D1-c).

## 4. Lip, the Z₂ entries, and sizes

### 4.1 New Lip rows [formulas PROVED given §3; C_∇, c_E OPEN]
DF(x) − DF(y) = 2B(x − y, ·), with B the symmetric velocity-form product. Write C_∇ := sup ‖W∇u‖_∞/‖u‖_{X_S} on J (a weighted Biot–Savart/CZ constant, the A-side C_BS of 42 §3.5, OPEN). W_min = √2. Time convolutions: ℓ¹ ∗ ℓ² ⊂ ℓ², and ℓ² ∗ ℓ² on |k| < K_GP is ⊂ ℓ² with a factor √(2K_GP) = 24.

| row (inputs → Y) | Lip entry | scale-free Z₂ product with ‖A_tt‖ = θ_T/(θ_Yν(1−q₂)) **[RC-28 C8: use ‖A‖ incl. −L_tt⁻¹L_tc C; tail×tail ×2]** |
|---|---|---|
| core × core → Y_T | 2θ_Y·I_W·C_∇ = 3.17θ_Y C_∇ | θ_T·3.17C_∇/(ν(1−q₂)) = 147θ_T C_∇ (q₂ = 0.3) |
| core × tail → Y_T | (θ_Y/θ_T)(1/Λ_P + C_∇/Λ_P²)/√2 | (1/Λ + C_∇/Λ²)/(√2ν(1−q₂)) = **8.2(1 + C_∇/4)** at Λ = 4 |
| tail × tail → Y_T | (θ_Y/θ_T²)·24·0.564c_E/Λ_P² | 13.5c_E/(Λ²ν(1−q₂)θ_T) = 39c_E/θ_T at Λ = 4 |
| tail → interface (sup) | ≤ (κ_R²/θ_T)·0.564c_E/Λ_P per core unit | enters through the existing interface A-blocks |
| core × core → Y_S | unchanged: L₀ + L₁/σ (43: Lip 506 non-wall) | unchanged |

**Consequence.** The existing non-wall product is ‖A‖·Lip ≈ 1.56e3 × 506 = 7.9e5 (43). The new tail entries are 10¹–10³ × (C_∇, c_E, θ_T-dependent). So they do **not** move the residual target at leading order, provided θ_T ≲ 10³/C_∇ (INDICATIVE). The binding constraint on θ_T comes from Z₀: θ_T > κ_ct (§5). So D1 does not reopen the Lip/target bookkeeping of 24/27/43 beyond adding these rows.

### 4.2 Required Λ and certified-block sizes (`d1_sizes.py`; INDICATIVE, ASSUMED sups)

**Rules used:**
- **Sup route:** 37 §3 band resolution, radial 1.2Λ per unit length and angular M = 2.44Λr, with a uniform θ per ring.
- **Energy route:** Legendre-bubble Jackson per element, and M = Λ_θ r − 1.
- **Floor:** every block also contains the x̄ basis (33: N_tot ≥ 250, Np ≥ 351).
- **Cost:** certinv dense, (n/3.8e4)³ h per harmonic, following 02 v11 P10-3. The "fine-element" figure is a static-condensation model: element blocks n_e ≤ 2e4 plus interface Schur complements (4Np)³, at the same flop rate. It is optimistic, since the referee found 33's S3 about 10× optimistic.
- The sup route uses 37's heuristic k-reduction Λ_k² = Λ₀² − Ωk/ν. The energy route has no k-reduction.

| option | Λ per element (wall → far) | Nx | Np (max) | n = 4NxNp (ring-var) | dense h/harm (k=0) | fine-element h/harm (k=0) | total k < 287, fine-element |
|---|---|---|---|---|---|---|---|
| x̄ floor only | — | 250 | 351 | 3.5e5 | 788 | 2.6 | 7.3e2 |
| **Sup, 37 budget (like-for-like, 42 constants)** | 96 / 154 / 116 / 42 | 7518 | 20631 | 6.2e8 (3.6e8) | 4.4e12 | 1.9e5 | 1.3e7 |
| Sup, 42 localised, q ≤ 0.25 | 171 / 212 / 167 / 107 | 14832 | 52377 | 3.1e9 (1.7e9) | 5.5e14 | 1.4e7 | 2.6e9 |
| Sup, binding q ≤ 0.07 (Π₂ ≈ 11) | 356 / 606 / 466 / 238 | 36001 | 116021 | 1.7e10 (9e9) | 8.5e16 | 8.2e8 | 2.2e11 |
| **Energy, q₂ = 0.3, sectors** | 35 / 23 / 11 / 4 | 393 | 779 | 1.2e6 (7.5e5) | 3.4e4 | **5.5** | **1.6e3** |
| Energy, q₂ = 0.15, sectors | 49 / 33 / 16 / 6 | 537 | 1101 | 2.4e6 (1.4e6) | 2.4e5 | 10 | 2.9e3 |
| **Energy, q₂ = 0.3, ring Fourier + Schur rule (§5.3)** | 35 / 24 / 19 / 16 (Λ_θ) | 393 | 3249 | 5.1e6 (2.0e6) | 2.4e6 | **18** | **5.2e3** |

**Reading the table:**
- The sup route's far-ring Λ = 107 at rigorous q ≤ 0.25 comes from 42's outer charge with global C₀ = 1.6. 37's 29 omitted it. This further confirms the 42 referee's N1: the binding sup target needs Λ ~ 10²–10³.
- Energy costs about **2–7× the x̄ floor**. Sup costs **10⁴–10⁸×** the floor.
- Dense certinv is out for **every** option, including the floor.
- Memory, dense: floor 2.4 TB; energy 2.9e4 GB; sup ≥ 7e9 GB.

## 5. Gluing (the mixed κ)

### 5.1 Algebra [PROVED]
Take A := C + T(I − LC), with T := L_tt⁻¹P_T the exact tail inverse (it exists by §2) and C = J(QLJ)⁻¹Q the exact Galerkin core. Then I − AL = (I − TL)(I − CL). On J, (I − CL) = 0. On T, (I − TL)u_t = 0 and (I − CL)u_t = u_t − CL_ct u_t, so

  (I − AL)u_t = −CL_ct u_t + L_tt⁻¹L_tc C L_ct u_t,

  **Z₀ ≤ ε_core + max(κ_ct/θ_T, ‖S‖_T),  κ_ct := ‖C L_ct‖_{T→X_S},  S := L_tt⁻¹L_tc C L_ct.**

Here ε_core collects certinv's rounding and the non-tail parts (exterior, collar, time tail), which are unchanged.
- The spectrum of S is scale-free. Z₀ < 1 requires ‖S‖ < 1, and then θ_T > κ_ct.
- Computable bound: ‖S‖ ≤ ‖L_tc C L_ct‖_{T→Y_T}/(ν(1 − q₂)). This is a finite object, because L_ct and L_tc live on the band of top core / bottom tail modes. certinv can produce it together with κ_ct and κ_Q (D1-c).
- Swapping the order (tail first, then core) gives the same spectrum, so Gauss–Seidel ordering does not help.

**Comparison with sup:** there, Z₀ ≤ ε_band + κ_S + q(1 + L_Π + κ), with L_Π ≈ 10. Here κ is not damped by q, but there is no L_Π and no ε_band/κ_S (P_T is orthogonal).

### 5.2 1-D test (`d1_glue1d.py`; 37 §5 model rows; core in ℓ¹ as a sup proxy, tail in H¹)

| R | ΔU | σ | M/R | ‖S‖ exact | ‖S‖ coercivity bound | κ_ct | 37 sup-route Z₀ |
|---|---|---|---|---|---|---|---|
| 5 | 0.3 | 0.437 | 8 / 16 / 32 | 0.025 / 0.020 / 0.012 | 0.095 / 0.042 / 0.016 | 0.043 / 0.020 / 0.007 | 0.049–0.043 |
| 1 | 0.3 | 0.437 | 16 / 32 / 64 | 0.019 / 0.012 / 0.005 | 0.041 / 0.016 / 0.005 | 0.019 / 0.007 / 0.002 | 0.049–0.010 |
| 20 | 1.0 | 0.044 | 2 / 4 / 6 | 1.12 / 0.72 / 0.56 | 8.0 / 3.0 / 1.8 | 3.9 / 1.2 / 0.61 | 2.4–0.82 |
| 100 | 1.0 | 0.437 | 1.75 / 2.5 / 3.5 | 2.2 / 1.6 / 1.1 | 9.0 / 5.8 / 3.8 | 8.1 / 3.4 / 1.7 | 5.6–4.0 |

- Exact ‖S‖ is 2–4× below the sup-route Z₀ everywhere.
- Both fail on the O(1)-variation rows at low Λ.
- ‖L_tt⁻¹‖ exact is 26–33, against the bound 1/(ν(1 − q)) = 33–40: the coercivity bound is tight.

### 5.3 The Schur Péclet rule (`d1_glue1d_scan.py`, R = 20) [INDICATIVE]

| coefficient | Λ: 2 / 4 / 8 / 16 / 32 / 64 | ‖S‖ exact | ‖S‖ coercivity bound |
|---|---|---|---|
| U = 1 + cos (ΔU = 1) | Pe = 16 / 8 / 4 / 2 / 1 / 0.5 | 1.14 / 0.73 / 0.46 / 0.27 / 0.13 / 0.05 | 8.3 / 3.1 / 1.25 / 0.49 / 0.18 / 0.06 |
| U = 1 + 0.3cos | same | 0.025 / 0.024 / 0.023 / 0.019 / 0.012 / 0.005 | 0.41 / 0.19 / 0.09 / 0.04 / 0.016 / 0.005 |
| U = cos (zero-mean) | Λ = 4 / 8 / 16 / 32: Pe = 8 / 4 / 2 / 1 | 1.71 / 1.00 / 0.50 / 0.19 | 3.8 / 1.6 / 0.64 / 0.21 |

**Rule.** The certifiable bound satisfies ‖S‖ ≲ 0.5 when **δ²·Pe ≲ 1.8**, where δ = relative variation of the coefficient across the basis direction and Pe = |U|/(νΛ). For zero-mean or δ ≈ 1 coefficients this means **Λ ≥ ΔU/(2ν)**. **[RC-28 C6: use Λ_θ ≥ ΔU/(1.6ν)]**

**Mechanism.** Multiplication by a *non-constant* coefficient couples the top core modes to the bottom tail modes with amplitude δ|U|Λ. That coupling is not skew once it crosses the core/tail split.

**2-D consequence:**
- **Radial, element-local:** δ ≈ G·2a/|U| is small for the 33 elements (it is ≤ 0.8 in the street at a = 4, and shrinks with a). Not binding.
- **Angular, ring-global Fourier:** u_θ/r ≈ −sin θ/r plus wake, so δ = ∞ (zero mean). This needs Λ_θ ≥ ΔU_θ/(2ν) ≈ 16–24 on every ring, which is the "ring Fourier + Schur" row of §4 (Np 3249, ×2.6 n).
- **Sectors:** splitting each ring into sectors of Δθ ≲ 0.25–0.45 (C⁰ in θ) brings δ within the rule at Λ_P, which is the "sectors" row. The dof count is unchanged, but it needs 2-D elements in 34 (**D1-d**).

**This applies to the sup route too.** It is the κ term of 37 §5, made worse there by L_Π and ρ-weights. So it is not a point against E.

## 6. The b-row gap and the time tail

At level 2, tail × core products landing in **GP rows |k| ≥ K_GP** cannot feed the b slot (∇K ∉ L²). There are two ways out.

**(i) Level-3 tail** (velocity H³, so ω_t ∈ H² ⊂ C^α). Then flux data G = cω_t in Y1 carry sup and Hölder, and the existing 19/13 machinery applies unchanged. The coercivity costs q₃ ≈ 3G_tot/(νΛ²) plus ∇²U terms, i.e. ×√1.5 in Λ. The wall/Stokes-operator constants are harder (D1-b′). Sizes: about ×1.2 per direction over the table.

**(ii) Energy time tail ("GP-E"; recommended to evaluate first).**
- Pair with −i·sgn(k)(−Δu). Because x̄ is a trigonometric polynomial with K_x̄ = 25, U_j = 0 for |j| > 25. So for K_E > 13 no coupling crosses k = 0, and sgn commutes with transport on {|k| ≥ K_E}.
- Then Re ≥ ΩK_E‖∇u‖² − C₀‖Δu‖‖∇u‖ − G(…). Combined with the ν-part, the tail is coercive on all of D (no spatial core) once νa² ≥ 2G_tot at the worst a = ‖Δu‖/‖∇u‖ solving νa² + C₀a = ΩK_E.
- That gives **K_E ≈ 100** **[RC-28 C9: omits two terms; INDICATIVE]** (G_tot = 5.5, C₀ = 1.6, half-margin; INDICATIVE), against the sup K_GP = 287 and 40's 400–2000+.
- If this holds, the certified harmonics drop 287 → ~100: the energy totals in §4 become **5.6e2 h** (sectors) and **1.8e3 h** (ring Fourier). The sup-GP rows, including their b-row, leave D entirely, so the gap disappears at level 2.
- It also removes the D-interior uses of 40's second-order drift obstruction and of the wall b-row. Whether the *exterior* and *collar* GP (19 §2) still need them must be re-checked (D1-e).
- OPEN: the coupling between the certified core (|k| < K_E) and GP-E is a time-direction Schur term of the §5 type, with δ ~ C_osc·a/…

## 7. Ledger changes (for 02; not edited here)

**Changes under D1 = E:**

| ledger item | change |
|---|---|
| D1 (v10) | **DECIDED: energy tail (47).** Sup-route verdict: infeasible by ×10⁴–10⁸ cost (47 §4) |
| R0 / 33 counts | Block = max(x̄ basis, energy Λ_P): n ≈ 0.75–2e6 per harmonic (ring-var), about 2–7× the x̄ floor |
| 15/18 §2 X and Y | Add the T slot (θ_T‖Δu_t‖_{ℓ²_kL²}) and the Y_T slot (θ_Y‖·‖_{ℓ²_kL²}). The sup slots are restricted to J ⊕ exterior ⊕ collar ⊕ time tail |
| 18 §3 / 24 §3 / 27 / 43 §4 (Lip) | Add the 4 rows of §4.1. The existing L₀ + L₁/σ is unchanged |
| 37 (Lemma ST) / 42 (D5) | Demoted to fallback. 42's COMPUTED-RIGOROUS constants stand but are off the critical path. The OPEN b-outer, e₀-Hölder and e-rows are **no longer needed**. P10-4a (st_arb pod) is **de-prioritised** |
| 37 §6 | "Localisation OPEN" is RESOLVED (element-local Poincaré, no cutoff; §2.1). The q in 37 §6 is corrected to level 2, q₂ = 2G_tot/(νΛ²) (37's level 1 was not enough for the interface bridge) |
| 20/24 core–tail Z₀ terms | Replaced by 47 §5: Z₀ ≤ ε_core + max(κ_ct/θ_T, ‖S‖) |
| 38 certinv / P10-3 | **New requirement:** structured (static-condensation) certification, since dense is infeasible even at the floor (788 h/harm). Also new outputs κ_ct, κ_Q and the band bound of ‖L_tc C L_ct‖ |
| 34 SE basis | Tail = H²-bubbles ⊕ angular high modes (§1). Angular sectors are recommended (D1-d) |
| P10-2/P10-4b (x̄ local sups) | Still needed, but the inputs change to G_tot = sup_{x,t}\|sym∇U\| per element, C₀ and ΔU_θ per ring. C_osc is no longer a sizing input |
| 18 IFACE rows | Bridge constant 0.564·c_E·κ_R/Λ_P for tail velocity on [98, 100] |
| 19/26 time tail | Either unchanged, with a level-3 tail (§6 i), or replaced in D by GP-E (§6 ii) → D1-e |

**New OPEN items (replacing D1):**
- **D1-a:** x̄ fields for G_tot, C₀ and ΔU_θ per element, which fix Λ_P.
- **D1-b:** H²-level coercivity with the wall (Stokes operator; pressure and boundary terms), the level-2 bubble Poincaré constant, and c_E.
- **D1-c:** structured certinv, plus κ_ct, κ_Q and the ‖L_tc C L_ct‖ band bound.
- **D1-d:** angular sectors in 34, or accept ×2.6 n.
- **D1-e:** GP-E (the energy time tail) against a level-3 tail, and whether 40 and 39 remain for the exterior/collar.

## 8. Self-referee (adversarial)

- **R1. Is the energy advantage an artefact of ignoring Péclet?** Partly, yes, and 37 §6 did ignore it. §5.3 shows the Schur coupling *is* Péclet-controlled for O(1)-variation coefficients. After adding it (ring Fourier + Schur row), E is still ×10²+ smaller in n than the most favourable sup variant. The verdict survives. The E numbers are optimistic by at most the Schur rule's 1-D calibration.
- **R2. Is the sup route unfairly penalised?** The like-for-like variant uses 37's own budget with 42's rigorous F₁^w and no outer charge, and it still needs n = 3.6e8. 37's own figure of 10–25× per direction is consistent (Nx 7.5e3 vs 250; Np 2e4 vs 351).
- **R3. Are the dense costs the right model?** They are the brief's model. They rule out everything, including the floor, so the decision rests on the ratios and on the fine-element model. Those ratios are 10⁴–10⁸, far beyond any modelling error.
- **R4. Unweighted ℓ²_k vs ρ-Wiener.** The conversion at the GP rows costs C_t = 123 at ρ = 1, and grows like ρ^{287}. So option E effectively forces ρ ≤ 1.01 in the slots that touch the tail. That needs checking against 19/26's ρ (not fixed in 15). **Flag.**
- **R5. Truncated eigenvalues (§2.2 level 2).** They are upper bounds on the infimum, so INDICATIVE only, as labelled. Level 1 is PROVED.
- **R6. The 1-D ℓ¹ core norm as a sup proxy.** ℓ¹ ≥ sup, so κ_ct is conservative. ‖S‖ is norm-independent on the core side. ✓
- **R7. Is level 2 enough?** Not for the GP-row b-slot (§6). This is stated, and one of the two exits must be taken before ledger closure. GP-E's K_E ≈ 100 is a back-of-envelope figure with global sups, and it has not been derived with the coupling terms.
- **R8. c_E for the circle is unproved**, and all bridge numbers carry it. For a flat wall it is √2. **[RC-28 C3: false]**
- **R9. The local sups are ASSUMED** (37's values, plus ΔU_θ). The Λ_P ∝ √G_tot dependence is mild: a ×2 error in G_tot gives ×1.4 in Λ and ×2 in n.
- **R10. Nothing here is rigorous beyond the labelled formulas.** All sizes and costs are INDICATIVE.
