# 62 — Core–tail gluing for the energy tail: the Péclet limit, sectors, weights, and the Schur-coercivity fix

2026-09-28. This answers the gluing item left open by 47 §5 (D1-d) and REFEREE_LOG "referee of 47" C5/C6. It is x̄-free: every local sup is 37 §4/§6's ASSUMED value, as in 47. **02_LEAF_LEDGER.md was not edited.** No other proof file was edited.

**New scripts** (float, INDICATIVE; each part < 10 min on the shared 2-core box):
- `scripts/glue2d_model.py [const|ring|weight]` → `glue2d_const.log`, `glue2d_ring.log`, `glue2d_weight.log`. A 2-D strip model of one ring at level 2 (H²-tail). About 1 min, 7 min and 15 s.
- `scripts/glue2d_outflow.py` → `glue2d_outflow.log`. The same model with U·n ≠ 0 on the radial edge. The log is partial: the run was stopped after the sector rows, and the missing rows are not used.
- `scripts/glue2d_ls1d.py` → `glue2d_ls1d.log`. 1-D calibration of 47's model at level 1 and level 2, comparing a Galerkin core with a least-squares core. Under 2 min.
- `scripts/glue2d_schur.py [1d|2d]` → `glue2d_schur1d.log`, `glue2d_schur2d.log`. Schur-complement coercivity. About 2 min and 20 s.
- `scripts/glue2d_sizes.py` → `glue2d_sizes.log`. Block sizes for the four designs. Under 1 s.

**Model** (`glue2d_model.py`):
- Domain: x = rθ ∈ [0, 2πR) periodic (angular), y ∈ [0, a] Dirichlet (radial element), with R = 3, a = 0.75, ν = 2/65, k = 0, on a 128 × 12 grid.
- Operator: L = −νΔ + U·∇ in skew form. The flow is div-free, from the stream function G(x)·(a/π)sin(πy/a), so U·n = 0 on the edges. G = −sin(x/R), plus a wake deficit in the second case; max|U| = 0.97.
- Level-2 coordinates: w = Δu is orthonormal, so A = νI − (U·∇)Δ⁻¹.
- Core J: an x-core ⊗ 3 y-sines. Tail T = (ΔJ)^⊥, which is H²-orthogonal, as in 47 §1.
- Radial tail Poincaré constant Λ_y = 16.8. The angular Λ_x is the variable.

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | κ_ct and ‖S‖ in 2-D (§1) | ‖L_ct‖_{T→Y} ≤ (sup\|Ũ\| + sup\|U_⊥\|)/Λ + G_full/Λ². Here Ũ is the part of the transport that does **not commute** with the core projector: the θ-oscillating part for ring Fourier, and **all of \|U\|** in any direction with a local (element, sector or spline) basis. So κ_ct ≈ c·Pe_nc/\|1 + iPe₀\| and S_cert ≈ c·Pe_nc²/((1−q₂)\|1 + iPe₀\|), with Pe_nc = \|Ũ\|/(νΛ) the non-commuting cell Péclet number. Calibration: 1-D within ×1.6 (conservative); 2-D ring-Fourier S_cert ≤ 0.5 at Pe_Δ ≈ 2.3–2.8 | formulas PROVED as inequalities given C's band norm; constants INDICATIVE |
| 2 | Radial elements are Péclet-limited too (§2) | **New gap in 47 §5.3 ("radial not binding").** With a local basis, constant U already couples core and tail. 2-D constant-U test: ring Fourier ‖S‖ = 1e-27; splines and sectors ‖S‖ = 6–8, and S ∝ \|U\|² (0.60 / 2.3 / 8.2 at U = 0.25 / 0.5 / 1). S_cert ≤ 0.5 needs Λ ≳ 1.33\|U\|/ν ≈ 43 wherever \|U\| ≈ 1. On 33's radial Legendre elements this applies to \|U_r\| ≈ 1 in the far field | INDICATIVE (model) |
| 3 | Angular sectors under the 47 gluing (§2) | **47's D1-d fix is RETRACTED.** Sectors replace the zero-mean variation ΔU_θ with the full \|U_θ\|. They are worse than ring Fourier at equal dof on every row (zero-mean ring, K = 49: S_cert 1.88 vs 0.62 for Fourier). Sizes: n = 4.4e7 with sectors vs 2.1e7 with ring Fourier, both on the 47 route | INDICATIVE |
| 4 | Streamline/upwind weight (§3) | **Negative.** Weight ratios 1–20 leave ‖S‖ unchanged (0.419 → 0.420). At ratio ≥ 400 the tail coercivity is lost (γ_T < 0). Mechanism: U·∇w = 0 at stagnation points, which is where the core resolvent is largest. A weight of ratio ρ_w changes S by at most ρ_w | INDICATIVE; argument PROVED (§3) |
| 5 | Least-squares core (§3.2) | 2-D model: ‖S‖ and S_cert about ×0.5–0.6. 1-D with mean flow: **×1.6 worse**. Not robust, so not adopted for the gluing | INDICATIVE |
| 6 | **Schur-coercivity gluing (§4)** | Use the exact block inverse with Σ = L_tt − L_tc C L_ct. **Identity:** Re⟨Σu, u⟩ = Re⟨Lx, x⟩ with x = u − C L_ct u. So γ_Σ is a coercivity constant of L on a graph, and **no ‖S‖ < 1 condition is needed.** D-block Z₀ = ε_core·(1 + κ_ct‖L_tc C‖/γ_Σ). Models: γ_Σ ≥ γ_T on **every** row. That includes 1-D Pe = 16 (γ_Σ/ν = 0.52 where S_cert = 14) and 2-D splines with ‖S‖ = 8 (γ_Σ = γ_T = ν). The certifiable form γ_T − λ₊(sym L_tc C L_ct) loses 0–15% | identity and lemma PROVED (given 47 §2.1's energy identity, whose wall/outer terms are still D1-b); numbers INDICATIVE |
| 7 | Outer/element-edge flux (§1.4) | 2-D confirmation of RC-28 C1(b). With U·n ≠ 0 at y = a and a tail with ∂_n u ≠ 0, γ_T/ν is stuck at 0.465 for every angular M | INDICATIVE; confirms C1(b) |
| 8 | **Recommended design (§5)** | **Schur-coercivity gluing + wake-aligned angular sectors (E2), H²-conforming (C² for ψ) edges.** n ≈ **5.2e5** (ring-variable), against E1 (Schur + ring Fourier) 1.0e6, 47's ring Fourier + Schur rule 2.0e6 (C6: 2.5e6), and the corrected 47 route S1 **2.1e7**. Fallback if sectors are not built: E1 | INDICATIVE (ASSUMED sups and wake geometry) |

---

## 1. κ_ct and S in 2-D, with the actual advection

### 1.1 Setting
Use the level-2 pairing of 47 §2.1: Y_T = L², X_T = ‖Δ·‖, and J ⊥ T in ⟨Δ·, Δ·⟩. Write L = iΩk − νΔ + P[(U·∇)· + (·∇)U] with U = U(r, θ, t).

**Which terms couple J and T.**
- The viscous and iΩk terms satisfy ⟨−νΔu_t, −Δv_c⟩ = 0 exactly, by H²-orthogonality.
- ⟨iΩk u_t, −Δv_c⟩ = iΩk⟨∇u_t, ∇v_c⟩. This is **0** for the angular Fourier split, since Δ is diagonal in m. For radial bubbles it is a band term of size Ωk/Λ² relative to ν, which is small.
- The transport and stretching terms couple.

### 1.2 The commuting part drops out
Let Π_J be the core projector. Split the transport as U·∇ = 𝒰_c + 𝒰_nc, where [𝒰_c, Π_J] = 0:
- **Ring Fourier in θ, Legendre elements in r.** 𝒰_c = ⟨U_θ⟩_θ(r,t)/r ∂_θ. 𝒰_nc = Ũ_θ/r ∂_θ + U_r∂_r, with Ũ_θ = U_θ − ⟨U_θ⟩_θ. The radial part is non-commuting because Legendre projection does not commute with ∂_r, even for constant U_r.
- **Sectors, splines or any local basis, in either direction.** 𝒰_c = 0, so 𝒰_nc = U·∇ in full.

Then L_ct = Π_J 𝒰_nc|_T + Π_J(·∇)U|_T. Hence

  ‖L_ct‖_{T→Y}, ‖L_tc‖_{J→Y_T} ≤ sup|U_nc|·‖∇u‖/‖Δu‖ + G_full·‖u‖/‖Δu‖ ≤ **sup|U_nc|/Λ + G_full/(Λ₁Λ₂)**,

where |U_nc| = |Ũ_θ| + |U_r| for ring Fourier, and |U| for a local basis. In units of ν this is the **non-commuting cell Péclet number** Pe_nc := sup|U_nc|/(νΛ), plus the stretching term q' = G_full/(νΛ²). [PROVED given Poincaré on T; Poincaré is level 2, INDICATIVE per RC-28 C4.]

For a single-harmonic coefficient (Ũ = ΔU cos θ), the cross-split part has norm ΔU/2. The general sup bound is conservative by up to ×2.

### 1.3 κ_ct and ‖S‖
- **κ_ct** := ‖C L_ct‖ ≤ ‖C‖_band·ν(Pe_nc + q').
- **S_cert** := ‖L_tc C L_ct‖/γ_T ≤ ν‖C‖_band(Pe_nc + q')²/(1 − q₂).

‖C‖_band is the norm of the Galerkin core inverse on the top band, where L_ct lands. At the top modes L_cc ≈ ν(Λ² + i(Pe₀Λ²)), with Pe₀ = |⟨U⟩|/(νΛ) the commuting (mean) Péclet number. This gives the heuristic **‖C‖_band ≈ c_nn/(ν|1 + iPe₀|)**. The factor c_nn accounts for the core's non-normal amplification; it is only certifiable by certinv (D1-c). So

  **κ_ct ≈ c_nn(Pe_nc + q')/|1 + iPe₀|,  S_cert ≈ c_nn(Pe_nc + q')²/((1 − q₂)|1 + iPe₀|).**

**Calibration against 47 §5.3 (1-D, level 1).** Take c_nn = 1 and the ΔU/2 cross norm, so Pe_nc = ΔU/(2νΛ):
- U = 1 + cos, Λ = 16: formula 0.455, measured 0.497.
- Zero-mean, Λ = 16: formula 1.03, measured 0.64. Λ = 32: formula 0.26, measured 0.21.
- So the formula holds to within ×1.6 on the conservative side.
- Level 2 is equal to level 1 in this model (`glue2d_ls1d.log`, rows "2 G" vs "1 G": 0.638 vs 0.635).

This answers C5's "test is level 1": at level 2 the numbers are the same.

**2-D ring model** (`glue2d_ring.log`, Galerkin core, ring Fourier in x):

| Λ_x (Pe = 1/(νΛ)) | 2.3 (13.9) | 4.3 (7.5) | 8.3 (3.9) | 12.3 (2.6) | 16.3 (2.0) |
|---|---|---|---|---|---|
| zero-mean: ‖S‖ / S_cert / κ_ct | 0.28 / 0.70 / 0.90 | 0.42 / 0.93 / 0.92 | 0.39 / 0.62 / 0.72 | 0.34 / 0.46 / 0.60 | 0.30 / 0.37 / 0.56 |
| + wake deficit | 0.36 / 0.88 / 1.03 | 0.51 / 1.12 / 1.04 | 0.46 / 0.73 / 0.79 | 0.40 / 0.54 / 0.65 | 0.34 / 0.42 / 0.59 |
| γ_T/ν | 0.41 | 0.50 | 0.72 | 0.84 | 0.90 |

S_cert ≤ 0.5 at Λ ≈ 11.3 (zero-mean) and ≈ 13.5 (wake). That is Pe_Δ ≈ 2.8 and 2.3. The 2-D model is milder than the 1-D model (1.6, C6), because the radial profile spreads the coupling. **For sizing I keep the 1-D C6 rule, Λ_θ ≥ ΔU_θ/(1.6ν), as the conservative value.**

**Evaluated with 37's ASSUMED sups** (Λ_P from 47 with RC-28 C2's ×1.22; ring Fourier; Pe_Δ = ΔU_θ/(νΛ), Pe_r = |U_r|/(νΛ) with |U_r| ≈ C₀):

| region | Λ_P | ΔU_θ | Pe_Δ | C₀ | Pe_r (radial, local basis) | 47 route S-gluing |
|---|---|---|---|---|---|---|
| wall 1–1.5 | 29 | 0.5 | 0.56 | 0.5 | 0.56 | OK |
| near body 1.5–4 | 21 | 1.5 | 2.3 | 1.4 | 2.2 | marginal (θ), fails (r) |
| street 4–30 | 9.9 | 1.2 | 3.9 | 1.0 | 3.3 | fails |
| far 30–100 | 3.4 | 1.0 | 9.5 | 1.0 | 9.5 | fails by ×10–40 in S_cert |

### 1.4 Edge flux (RC-28 C1(b)), confirmed in 2-D
Take the outflow variant U = (f, −y f′), which has U·n ≠ 0 at y = a, with a tail that keeps ∂_y u ≠ 0 there (`glue2d_outflow.log`). Then γ_T/ν = **0.465 for every M** from 6 to 48. The boundary term ½∮(U·n)|∂_nu|² caps the coercivity, independent of the angular resolution.
- At **interior** element interfaces these terms cancel between the two sides only if the tail is globally H²-conforming (velocity; C² for ψ).
- At r = R₁ the tail must vanish to second order (C1(b)).

Both are **required** by every design below. For sectors, the sector edges must be C² in ψ as well; 47 §5.3's "C⁰ in θ" is wrong for an H³ stream function.

## 2. Angular sectors and local bases under the 47 gluing (‖S‖ < 1)

**Constant-U test** (`glue2d_const.log`, U = (1, 0)):

| core | ring Fourier M = 12 / 24 | splines K = 25 / 49 / 97 / 121 | sectors 4 × p12 |
|---|---|---|---|
| ‖S‖ | 2e-27 / 5e-27 | 7.7 / 8.2 / 3.5 / 2.4 | 6.2 |
| S_cert | 4e-27 / 9e-27 | 9.8 / 8.8 / 3.5 / 2.8 | 7.5 |

At K = 49, S scales as |U|²: 0.60, 2.3 and 8.2 at |U| = 0.25, 0.5 and 1. So S ≈ (0.5–0.95)·Pe_|U|², with **no mean-flow relief**. S_cert ≤ 0.5 needs Pe_|U| ≲ 0.75, i.e. Λ ≳ 1.33|U|/ν.

**The zero-mean ring** (`glue2d_ring.log`) shows the same ordering. At equal x-dof:
- splines K = 49: ‖S‖ 1.29, S_cert 1.88;
- sectors 8 × p6 (32 dof): ‖S‖ 0.99, S_cert 1.89;
- ring Fourier M = 24 (49 dof): ‖S‖ 0.39, S_cert 0.62.

**Mechanism** [PROVED, elementary]. Π_J commutes with ∂_θ for global Fourier, so only Ũ_θ couples. For a local polynomial or spline space, ∂ maps high tail functions into the core span; for Legendre, ∂P_n contains every P_{n−1−2j}. So the coupling has amplitude |U|Λ and not ΔU·Λ.

**Sector gluing bound (the requested "proof").** For a sector split, §1.2–1.3 give κ_ct ≤ ‖C‖_band·ν(Pe_|U| + q') and S_cert ≤ ν‖C‖_band(Pe_|U| + q')²/(1 − q₂), with Pe_|U| = sup_sector|U|/(νΛ_sector). This is a valid bound. It is simply **worse** than the ring-Fourier one, because |U| ≥ |Ũ| everywhere except at stagnation points. **Sectors therefore cannot fix the 47 gluing. 47 §5.3's sector claim and D1-d are retracted.**

**Consequence for 47's size table.** 33's radial elements are local, so the radial direction carries the full |U_r|. In the far field |U_r| ≈ |cos θ| ≈ 1, which needs Λ_r ≈ 43. 47 §5.3 wrongly calls the radial direction "not binding". Corrected 47-route sizes (`glue2d_sizes.log`):
- **S1** (ring Fourier, C6 + radial rule): n = **2.1e7**, Nx = 2497, Np = 4062.
- **S2** (sectors): n = **4.4e7**.

On the 47 route, then, the gluing costs ×20–40 over the coercivity size, not ×2.6. This is still ≥ 10²× below the sup route (3.6e8–9e9), so D1 = E is not threatened.

## 3. Alternatives that do not work

### 3.1 Streamline/upwind weights
Use the weighted energy ⟨Lu, −Δu·w⟩. Transport then contributes −½∫(U·∇w)|∇u|². With U·∇w ≤ 0 this adds coercivity to the **tail**. But S = L_tt⁻¹L_tc C L_ct is limited by the **core** band resolvent 1/|νΛ² + i⟨U⟩Λ|, and that resolvent is largest where U ≈ 0. There U·∇w = 0 for every w.
- A weight of ratio ρ_w = max w/min w changes every norm by at most √ρ_w, so it changes ‖S‖ by at most ρ_w.
- Removing Pe² would need ρ_w ~ e^{Pe}.

Model (`glue2d_weight.log`, w = exp(−βR cos(x/R)), ring Fourier M = 12):
- β = 0 to 0.5 (ratio 1 to 20): ‖S‖ goes 0.419 → 0.420 and S_cert goes 0.925 → 0.929.
- β ≥ 1 (ratio ≥ 400): γ_T < 0.
- Caveat: in this model U_x changes sign in y, so no weight can be streamline-aligned everywhere. The stagnation-point argument does not depend on this.

**Verdict: (3) is negative.**

### 3.2 Least-squares core (cf. 48)
C_LS = (LJ)⁺ still gives I − C_LS L = 0 on J, so 47's Z₀ formula holds.
- 2-D ring: ‖S‖ 0.42 → 0.31 and S_cert 0.93 → 0.79 at M = 12; at M = 24, 0.62 → 0.39.
- 1-D zero-mean: Λ for S_cert = 0.5 goes from 18.6 to 13.9.
- 1-D U = 1 + cos: **worse**, S_cert 0.50 → 0.82 at Λ = 16.

It is not robust, so it is not adopted for the gluing. **Flag for 48:** if the least-squares coarse correction is adopted for D2, the 47-route S must be recomputed with it. The §4 route below uses the Galerkin L_cc⁻¹ by construction.

## 4. The fix: Schur-coercivity gluing

### 4.1 Construction [PROVED algebra]
On the D-block (J ⊕ T), use the exact block inverse

  A_D = [[C + C L_ct Σ⁻¹L_tc C, −C L_ct Σ⁻¹], [−Σ⁻¹L_tc C, Σ⁻¹]],  Σ := L_tt − L_tc C L_ct,  C = L_cc⁻¹ (certinv).

- With exact C, A_D L_D = I, so the gluing contributes **nothing** to Z₀.
- With certinv's C, where ‖I − C L_cc‖ ≤ ε, write Σ̃ for Σ built from that C. The D-block Z₀ is then ≤ ε(1 + κ_ct‖L_tc C‖/γ_Σ̃).
- Σ⁻¹ is never computed. Every NK quantity needs only ‖Σ⁻¹‖ ≤ 1/γ_Σ:
  - **Y:** tail = Σ⁻¹(F_t − L_tc C F_c), bounded by ‖F_t − L_tc C F_c‖/γ_Σ; core = C F_c (computed) + C L_ct(that), bounded by κ_ct·(that).
  - **‖A‖** (RC-28 C8): the off-diagonal blocks are κ_ct/γ_Σ and ‖L_tc C‖/γ_Σ.
  - **Z₂** = ‖A‖·Lip, with 47 §4.1's rows.
  - The θ_T scaling is then fixed by balancing ‖A‖, not by θ_T > κ_ct.

### 4.2 The coercivity identity [PROVED]
For u ∈ T, let z := −C L_ct u ∈ J and x := u + z. Then L_cc z + L_ct u = 0, so (Lx)_J = 0 and (Lx)_T = Σu. Since J ⊥ T in the pairing,

  **Re⟨Σu, u⟩ = Re⟨Lx, x⟩.**

So γ_Σ is the coercivity of L restricted to the graph {u − C L_ct u}. It is not a contraction condition, and Pe² never appears.

### 4.3 Certifiable lower bounds

**(a) A priori** [PROVED given 47 §2.1's level-2 identity with RC-28 C2; wall/outer terms D1-b]. By H²-orthogonality ‖Δx‖² = ‖Δu‖² + ‖Δz‖². Define the weak-norm core responses

  κ₀ := ‖C L_ct‖_{T→L²},  κ₁ := ‖∇C L_ct‖_{T→L²},  κ₂ := ‖ΔC L_ct‖_{T→L²} = κ_ct.

Then

  **γ_Σ/ν ≥ 1 − (G_sym/ν)(Λ₂⁻¹ + κ₁)² − (G_full/ν)((Λ₁Λ₂)⁻¹ + κ₀)(1 + κ₂).**

The Péclet number enters only through the **weak** norms κ₀ and κ₁, which are ≈ κ₂/Λ² and κ₂/Λ for a top-band response, and always multiplied by G/ν. Writing k̂₁ = Λκ₁ and k̂₀ = Λ²κ₀, the condition is q₂^Σ := [G_sym(1 + k̂₁)² + G_full(1 + k̂₀)(1 + κ₂)]/(νΛ²) < 1. With κ₂ ≈ 0.6–2 (model values of κ_ct), this is lossy: up to ×4 in q, so ×2 in Λ.

**(b) Computed, the recommended form.**

  **γ_Σ ≥ γ_T − λ_max(sym L_tc C L_ct)₊.**

P = L_tc C L_ct is finite-rank. L_ct is band-limited because x̄ is polynomial in r of degree d_x̄ on each element and has angular bandwidth ≤ M_x̄. So certinv produces λ_max(sym P) together with κ_ct (D1-c's columns). Why it is small: L_tc = −L_ct* + D_tc, where D_tc is the O(G) non-skew cross part, so sym P = −L_ct*(sym C)L_ct + O(‖D_tc‖κ_ct). The first term is ≤ 0 wherever the core is accretive on the band.

**Models** (`glue2d_schur1d.log`, `glue2d_schur2d.log`; columns γ_T/ν, γ_Σ/ν, certifiable (b)/ν, and 47's S_cert):

| case | γ_T | γ_Σ | (b) | S_cert (47) |
|---|---|---|---|---|
| 1-D zero-mean, Λ = 2 (Pe 16) | 0.502 | 0.523 | 0.502 | **14.1** |
| 1-D zero-mean, Λ = 4 (Pe 8) | 0.867 | 0.870 | 0.867 | 4.15 |
| 1-D U = 1 + cos, Λ = 2 | 0.502 | 0.520 | 0.502 | 13.2 |
| 2-D const U, splines K = 25/49, sectors | 1.000 | 1.000 | 1.000 | 7.5–9.8 |
| 2-D ring, Fourier M = 12 / 24 | 0.497 / 0.719 | 0.503 / 0.720 | 0.470 / 0.702 | 0.93 / 0.62 |
| 2-D ring, splines K = 25 / 49 | 0.514 / 0.758 | 0.521 / 0.766 | 0.440 / 0.693 | 1.89 / 1.88 |
| 2-D ring, sectors 4×p12 / 8×p6 | 0.652 / 0.589 | 0.659 / 0.593 | 0.621 / 0.512 | 1.25 / 1.89 |

On every row γ_Σ ≥ γ_T, and the certifiable (b) loses at most 15%. The exact ν‖Σ⁻¹‖ is 1.0–1.14 on the O(1)-variation rows.

**The gluing is then sized by tail coercivity alone (q₂), for any basis.** Sectors become usable, for local resolution rather than to fix the Péclet coupling. The 47 route's two Péclet rules (Λ_θ ≥ ΔU/(1.6ν), Λ_r ≳ 1.33|U_r|/ν) disappear.

**What remains OPEN** in this route: D1-b (the wall/outer terms of the identity, c_E, and level-2 Poincaré, as in 47). The certified λ_max(sym P) and κ_ct come from certinv (D1-c). The margin rule "γ_Σ ≥ 0.85γ_T" is INDICATIVE only; it must be replaced by the computed (b).

## 5. Designs, sizes and recommendation (`glue2d_sizes.log`)

**Common assumptions:**
- q₂ = 0.3, with G_full = 2G_sym (C2).
- x̄ floor: Nx ≥ 250, Np ≥ 351.
- 47's Jackson rule; ring-variable n = 4Σ_eΣ_sectors N·P.
- Wake half-width 1 + 0.05r plus a 0.2 rad margin (ASSUMED).
- G_tot outside the wake = 0.01 (37 §6).
- Sector overhead ×1.25 (C² edges + Legendre vs Fourier; ASSUMED).

| design | gluing | Nx | Np_max | n | vs E1 | cost ∝ n² |
|---|---|---|---|---|---|---|
| S1: 47 route, ring Fourier (C6 + radial \|U_r\| rule) | ‖S‖ < 1 | 2497 | 4062 | 2.1e7 | ×20 | ×420 |
| S2: 47 route, sectors | ‖S‖ < 1 | 2497 | 8645 | 4.4e7 | ×42 | ×1800 |
| **E1: Schur-coercivity, ring Fourier** | γ_Σ > 0 | 467 | 954 | **1.0e6** | 1 | 1 |
| **E2: Schur-coercivity, wake sectors** | γ_Σ > 0 | 467 | 512 | **5.2e5** | ×0.50 | ×0.25 |

For reference, 47 had 7.5e5 (no gluing rule, no C2) and 2.0e6 (ring Fourier + Schur rule).

**Cost.** v15's measured structured-certinv rate is ~150–190 h per harmonic at n ≈ 1.2e6 (530 GB), and 1.5e4–3.6e4 pod-h in total under 71 GB. At n ∝ n² (ASSUMED scaling):
- E1: about 110–140 h per harmonic;
- E2: about 30–35 h per harmonic;
- S1: > 10⁴ h per harmonic, which is infeasible.

E2's sectors must also carry x̄, which still sets Np ≥ 351 on each ring. For r ≤ 4 E2 = E1: no saving at the body, where Λ_P is ring-uniform.

**RECOMMENDATION.**
1. **Replace 47 §5's Z₀ = max(κ_ct/θ_T, ‖S‖) with the Schur-coercivity gluing (§4).** Certify γ_Σ ≥ γ_T − λ_max(sym L_tc C L_ct)₊, using certinv outputs κ_ct and λ_max(sym P) plus the D1-b coercivity γ_T.
2. **Build E2:** wake-aligned angular sectors in the far rings r ≥ 4, with C² (ψ) sector and element edges, H³-conforming tail bubbles (1−ξ²)³ (C1(a)), and ψ = ψ′ = ψ″ = 0 at r = 100 (C1(b)).
3. **Fallback:** E1 (ring Fourier, same gluing) at ×2 n, if 2-D sectors are not built in 34.
4. **Do not use** sectors, weights or least-squares cores to satisfy ‖S‖ < 1.

## 6. Ledger changes (for 02; not edited here)

| item | change |
|---|---|
| 47 §5 / §0 row 6–8 | Z₀ gluing term → Schur-coercivity (62 §4). "Schur Péclet rule" and "sectors fix it" RETRACTED (62 §2) |
| D1-d | RESOLVED as: sectors are optional (E2 gives ×0.5 n). They are not needed for the gluing. Sector edges must be C² in ψ |
| D1-c (certinv outputs) | + λ_max(sym L_tc C L_ct) on the band. κ_ct is still needed (for ‖A‖, not for Z₀) |
| D1-b | unchanged (wall/outer terms, c_E, level-2 Poincaré). γ_Σ inherits them |
| 47 §4 size table | ring Fourier + Schur row → E1 1.0e6 / E2 5.2e5. 47-route rows corrected to 2.1e7 / 4.4e7 |
| RC-28 C8 | ‖A‖ now includes κ_ct/γ_Σ and ‖L_tc C‖/γ_Σ |
| 48 (D2, least-squares core) | flag: the LS coarse correction is not compatible with §4.2's identity. Use Galerkin L_cc⁻¹ inside A_D |

## 7. Self-referee (adversarial)

- **R1. Is Z₀ = ε_core "too good"?** No. It is the standard exact-block-inverse (Schur/LDU) choice. The work moves into ‖A‖, Y and Z₂ through 1/γ_Σ and κ_ct. Those are finite and Péclet-mild, and they must still be booked (C8). If γ_Σ were small, ‖A‖ would blow up instead of Z₀. The models give ν‖Σ⁻¹‖ ≤ 1.14.
- **R2. Is the identity Re⟨Σu, u⟩ = Re⟨Lx, x⟩ right?** It uses (Lx)_J = 0 and J ⊥ T in the pairing ⟨·, −Δ·⟩. Both hold by construction (47 §1, P_T orthogonal). With an **oblique** tail, such as bubble-only tails that are not H²-orthogonal to 34's core, the identity picks up ⟨(Lx)_J, z⟩-type cross terms. The tail must be defined as the H²-orthogonal complement, or the cross terms must be bounded. **OPEN with teeth** for 34's actual basis.
- **R3. Are the models representative?** Only the scalar and strip architecture transfers. They have no pressure, no wall, k = 0 only (iΩk only helps), and a small grid (128 × 12). The 2-D γ_T is set by the radial Λ_y. The sizes use ASSUMED sups and an ASSUMED wake geometry, with the same ±×2 sensitivity as 47 R9.
- **R4. Why is the 2-D ring-Fourier S non-monotone in M** (0.28 at M = 6, 0.42 at M = 12)? At small M the tail coercivity (radial) dominates and C's band response is smaller. This does not affect §4.
- **R5. The constant-U spline test uses a nominal Λ = πK/L.** The Poincaré constant of the spline complement is lower, so c_loc = 1.33 may be off by ~×1.5. S1/S2 are indicative, but their verdict (×20+) is robust.
- **R6. Is the γ_T − λ₊ form certifiable?** Only if the band of L_ct is finite. It is finite because x̄ is a polynomial/trigonometric object per element (degree d_x̄, bandwidth M_x̄). The band size is the same as κ_ct's column count, i.e. the same certinv cost as 47 already required. That cost is **not** evaluated under 71 GB (v15).
- **R7. Outflow log is partial.** Only the rows printed are used (§1.4, γ_T = 0.465 for Fourier M = 6–48).
- **R8. The weight test is model-limited** (U changes sign in y). The negative verdict rests on the stagnation-point argument (§3.1), which is model-independent.
- **R9. Nothing here is rigorous beyond the labelled identities and inequalities.** All numbers are float and INDICATIVE.
