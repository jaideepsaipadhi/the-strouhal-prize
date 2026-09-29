# 138 — 127 redone at R₂ = 100 with the DtN edge: pressure edge condition, ρ_R′ measured, σ₃ and Π_S

2026-09-28, round v27, item 4. Inputs: 127 (Lemmas 127-Y/A/P/T), 116 (σ₃ closed form, rows P₀), 119 (Lemma 119-S, `hk_bound.py`), 112 (X̂ = L_w⁻¹, χ_w), 126 (R₂ = 100 decision, DtN edge), REFEREE "124/126/127".
Layout used throughout: R₁ = ρ₀ = 20, χ_w: 0 at ρ_a = 28.9 → 1 at ρ_b = 34.7 (112 "equal" layout on [20, 50]), S₁ = [ρ_c′, ρ_c] = [37, 50], R₂ = 100 (DtN edge). **134/135: no documents or scripts present at run time**, so no second R₂ was run. Every script takes the radii on the command line.

| script | log / json | what | run |
|---|---|---|---|
| `scripts/s3r_press.py [rc' rc R2]` | `s3r_press_37_50_100.log/.json` | §1: DtN-edge pressure π: orbit check plus operator Π_S(k); 127's Dirichlet-edge formulas at the same layout for comparison | < 1 min |
| `scripts/s3r_rhoR.py [Ms hmax Rout rc' rc ρ_a ρ_b]` | `s3r_rhoR_M24.log`, `s3r_rhoR_M24_h0.3_R70.json`, `s3r_rhoR_freqscan.log`, `s3r_rhoR_M36.log` | §2: direct solve of the inner reflection R about the time-mean of pol_k16 | 40–280 s per solve (pod load 20–26 on 2 cores) |
| `scripts/s3r_sigma.py rhoR.json [ρ_b]` | `s3r_sigma_M24.log`, `s3r_sigma.json` | §3: σ₃ and route-R3 loss with ρ_R′ measured and d-words | < 5 s |

No other file edited; 02 not edited. Labels: PROVED / PROVED form / IND (float, model) / OPEN.

## 0. Verdict

1. **Pressure edge condition with the DtN edge [PROVED form].**
   - Beyond R₂ the model exterior is homogeneous Oseen-e₁ at frequency λ = ikΩ. Taking the divergence gives Δp = 0 there, so p is exterior-harmonic and decaying. The edge condition is therefore **Robin: R₂∂_r p_m + |m|p_m = 0**, not 119-S's Neumann ∂_rπ = νR_D⁻¹∂_θω.
   - Consequence: the wall-vorticity pressure is the exterior-harmonic field π_m = b_m r^{−|m|} with |b_m| = ν|ω_m(1)|, and it has **no growing r^{|m|} part and no edge term**.
   - The edge's non-transparency, i.e. rows A/B are not the L_w DtN (T2), enters only through the reflection d. 117's ρ_R already includes d's pressure π_d on S₁, so it is not a Π_S term.
   - **Lemma 138-P:** Π_wall ≤ ν·γ/ρ_c′·‖ω(1,·)‖_{L²(dθ)}, with γ = √(1 − (ρ_c′/ρ_c)²) = 0.673. This is sharp: it is attained at |m| = 1.
2. **Π_S at R₂ = 100 (IND, 119's proxy ρ₀/ρ₁, c_A = 5.26):**

   | k | 120 | 200 | 400 | 10³ | 10⁴ |
   |---|---|---|---|---|---|
   | **Π_S (DtN edge)** | **4.9e-2** | **2.2e-2** | **1.4e-2** | **9.4e-3** | **4.7e-3** |

   - I reproduce the referee's Dirichlet-edge value at this layout: 0.073 + 0.135 = **0.208** at k = 120.
   - The DtN edge removes the 0.135 edge part. The γ factor lowers the wall part by ×0.67.
   - Net: **×4.3 below the referee's 0.2**, but **×3.3 above 127's 1.5e-2**, because ρ_c′ fell from 2885 to 37.
3. **Orbit check (float, pol_k16).**
   - The 138-P bound is at or above the exact exterior-harmonic π in every row, by a factor of 1.03–5.4.
   - The referee's "full value at (40, 100) is 7× the wall-only bound" is now explained. That full value (k = 1: 1.24e-3) comes from 127's **Neumann-edge model at R = 100**, i.e. an edge artefact. The exterior-harmonic π on the same ring is 1.6e-4, which is ≤ the 138-P bound of 2.0e-4.
4. **ρ_R′ derived [PROVED form] and measured [IND]. It is NOT O(1) at k = 1.**
   - 112 defines X̂ as the whole-plane inverse L_w⁻¹, with no inner boundary. So R = X̂g − C^Tg = −u_sc is the **scattering** of the incoming field u_in = X̂g by (i) the no-slip cylinder and (ii) the core coefficient difference (1−χ_w)B_w on r < ρ_b.
   - Correction to 127-Y: R is homogeneous only on r > ρ_b, not r > ρ₀. Its vortical part is the scattered **wake**, which crosses S₁ with no (ρ₀/ρ_c′)^{m+1} decay.
   - Measured ρ_R′(S₁) = ‖u_sc‖_{H¹(S₁)}/‖u_in‖_{H¹(S₁)}, time-mean model:

     | k | ρ_R′ (max over families) | largest family |
     |---|---|---|
     | 0 | **0.42** | cross-flow e₂ (lift) |
     | 1 | **6.5** (cross-flow) and **57** (upstream-wake family) | — |
     | 2 | **0.073** | — |

   - A frequency scan at the cross-flow family gives 0.35 / 1.04 / **6.56** / 0.69 / 0.066 at ω = 0.30 / 0.40 / **Ω** / 0.48 / 0.60. This is a **resonance**: the time-mean flow's marginal shedding mode at iΩ (Barkley's mean-flow marginality).
5. **σ₃ and Z₂ at this layout (IND):**
   - **k = 1:** r = ‖YX‖ ≈ yρ_R′ ≈ 42–58, so σ₃ ≈ 44–61. That is back in the P₀ regime; the 127-Y gain is **lost**. The R3 loss is 1e-3, against 127's 0.29.
   - **k ≥ 2:** r ≈ 0.05–0.075, so σ₃ ≈ 1 + √P₀ (4.3 / 3.3 / 2.5 at k = 2 / 4 / 16). The R3 loss is 0.51 (y = 0.736) or 0.42 (y at the 116-F floor, 1.03). With ρ_R = 0.1 / 0.5 d-words it falls to 0.45 / 0.30.
   - **The referee's warning "127-Y gain not automatic" is confirmed, and is sharper than stated.** The issue is not the (ρ₀/ρ_c′)² = 0.29 factor, which is irrelevant for the wake part. It is the k = 1 resonance.
6. **Minimal missing input for k = 1:** ρ_R′ for the **bordered Floquet** operator. That is the scattering computed with the phase/Ω border, which removes the neutral direction ∂_τx̄ whose k = 1 component is this resonant mode, and with the full harmonic coupling. It must come with a proof that the bordered resolvent at k = 1 is O(1). Without it, route R3 fails at k = 1.

## 1. The pressure edge condition under the DtN edge

### 1.1 Lemma 138-P [PROVED form]
**Hypothesis (H-DtN).** u = C_k f is the restriction to 1 < r < R₂ of a solution on Ω_e = {r > 1} of
- L_w in r < R₂,
- homogeneous Oseen-e₁ in r > R₂, decaying,
- no-slip at r = 1,

plus a reflection d, the edge mismatch, which is booked in 117-R's ρ_R (that definition already contains π_d on S₁).

**Claim.** Let π be the ν-vorticity pressure piece of 119-S, taken with the Leray projector P_e of Ω_e: ∇π = ν(I − P_e)∇^⊥ω. Then:
- π_m(r) = −(iνm ω_m(1)/|m|) r^{−|m|} for m ≠ 0, and π₀ = const;
- ‖∇π‖_{L²(S₁)} ≤ ν γ ρ_c′⁻¹ ‖ω(1,·)‖_{L²(dθ)}, with γ = √(1 − (ρ_c′/ρ_c)²);
- the edge contributes nothing.

*Proof.*
1. **Exterior pressure.** On r > R₂, taking the divergence of (λ + ∂₁ − νΔ)u + ∇p = 0 with div u = 0 gives Δp = 0. Decay gives p_m ∝ r^{−|m|} for m ≠ 0, hence R₂∂_r p_m + |m|p_m = 0. So p is continuous across R₂ and is harmonic, with no source there.
2. **Harmonic piece.** ∇^⊥ω is divergence-free on Ω_e, with normal trace ∂_τω at r = 1, and it decays. Hence (I − P_e)∇^⊥ω = ∇π, with π harmonic on Ω_e, ∂_rπ = ∂_θω at r = 1 (unit radius), and π → 0 at infinity.
3. **Mode formula.** Solving mode by mode, −|m|b_m = iνm ω_m(1), which gives the formula for π_m.
4. **Ring norm.** On S₁, ‖∇π_m‖² = 2π|m||b_m|²(ρ_c′^{−2|m|} − ρ_c^{−2|m|}). The ratio (ρ_c′^{−2μ} − ρ_c^{−2μ})μρ_c′² is maximal at μ = 1, where it equals 1 − (ρ_c′/ρ_c)². Summing with ‖ω(1)‖² = 2πΣ|ω_m|² gives the bound.
5. **Other pieces.** The remaining Helmholtz pieces are q_f and q_N (source (L_w − L_ext)u). They are 119's ψ + q_f + q_N terms, now on Ω_e. ∎

**Remarks.**
- **Old edge term.** 127-P's edge term νγ_e(ρ_c/R_D)(R_D − 1)^{−1/2}‖ω(R_D)‖ is specific to a Dirichlet (u = 0) edge, where the momentum balance gives a Neumann pressure datum. With the DtN edge it is absent.
- **T2 (Oseen-e₁ edge vs L_w).** For C^T the wake beyond R₂ is part of L. Its pressure is inside q_N: s3r_press measures sup_{τ,θ}|ū − e₁| = 0.19 at r = 100, which is below 119's proxy C̄ = 1.2. For the certified C_k it is a mismatch and lives in d, i.e. ρ_R, not Π_S.
- **Trace lemma.** 127-T, ‖ω(1)‖² ≤ 2‖∇u‖‖Δu‖ + ‖∇u‖², is local to the wall and unchanged.
- **Caveat.** c_A = 5.26 (‖Δu‖ ≤ c_A‖Au‖) was measured for the Dirichlet D₂ (121). On Ω_e it is not re-measured (S2).

### 1.2 Numbers (`s3r_press_37_50_100.log`)
**Operator, Π_S = νγ/ρ_c′·Tr(k)** (edge term 0), next to 127's formulas at the same layout (Dirichlet edge R_D = 100):

| k | Tr (c_A = 5.26) | **Π_S (DtN)** | 127 Π_wall | 127 Π_edge | 127 sum |
|---|---|---|---|---|---|
| 120 | 87.6 | **4.90e-2** | 7.28e-2 | 1.35e-1 | 0.208 |
| 200 | 38.5 | **2.15e-2** | 3.20e-2 | 5.95e-2 | 9.1e-2 |
| 400 | 24.4 | **1.36e-2** | 2.03e-2 | 3.77e-2 | 5.8e-2 |
| 10³ | 16.7 | **9.36e-3** | 1.39e-2 | 2.59e-2 | 4.0e-2 |
| 10⁴ | 8.47 | **4.74e-3** | 7.05e-3 | 1.31e-2 | 2.0e-2 |

- In 119-U's pressure bracket (1.5/ℓ)P_ℓ[… + Π], Π_S ≤ 0.05 at k₀ = 120. That is ≪ the ψ + q_f + q_N floor (0.58 + 0.32 at k = 10³).
- So **Π_S is not the binding term at R₂ = 100, even though it is 3.3× larger than at R₂ = 10⁴.**
- For another R₂ with a DtN edge, Π_S changes only through S₁: rerun `s3r_press.py rc' rc R2`.

**Orbit** (exact exterior-harmonic π against the bound; Neumann-edge model shown for comparison):

| k | ‖ω(1)‖ | [37, 50]: π_DtN / bound | [40, 100]: π_DtN / bound | [40, 100]: Neumann-edge full / wall-only |
|---|---|---|---|---|
| 0 | 10.7 | 4.26e-3 / 6.00e-3 | 5.37e-3 / 7.57e-3 | 6.06e-3 / 5.78e-3 |
| 1 | 0.283 | 1.28e-4 / 1.58e-4 | 1.62e-4 / 2.00e-4 | **1.24e-3** / 1.74e-4 |
| 2 | 8.6e-3 | 8.9e-7 / 4.8e-6 | 1.1e-6 / 6.1e-6 | 2.4e-5 / 1.2e-6 |
| 4 | 8.0e-6 | 8.3e-10 / 4.5e-9 | 1.0e-9 / 5.6e-9 | 8.2e-7 / 1.1e-9 |
| 16 | 3.3e-12 | 1.80e-15 / 1.86e-15 | 2.27e-15 / 2.35e-15 | 2.45e-15 / 2.45e-15 |

- The bound holds everywhere.
- The Neumann-edge "full" value (the referee's 7× excess) is the Dirichlet-edge artefact, which grows where the ring touches R = 100.

## 2. ρ_R′ (REQUIREMENT R′)

### 2.1 Derivation [PROVED form, under 117's T1–T3]
Setup, from 112 §2: X̂ = L_w⁻¹ on the whole plane, with L_w = L_ext + χ_wB_w and B_w = ((Ū − e₁)·∇) + (·∇)Ū.

**The equation for R.**
- C^T solves Lu = g on r > 1 with no-slip.
- For data g supported in r ≥ ρ_c, put u_in := X̂g. On r < ρ_a, u_in is a homogeneous Oseen-e₁ field, regular in the core.
- Since L − L_w = (1 − χ_w)B_w,

  **L(C^Tg − X̂g) = −(1 − χ_w)B_w u_in on r > 1, and C^Tg − X̂g = −u_in at r = 1.**
- Hence R = −u_sc, with u_sc the scattered field. The source is supported in r < ρ_b, and so is the wall datum.

**Corrections to 127-Y.**
- (a) R is homogeneous only on r > ρ_b.
- (b) The potential m-modes of u_sc decay like r^{−m−1} from ρ_b, not from ρ₀.
- (c) The **scattered wake**, which contains the drag and lift changes of the cylinder plus near wake, is advected through S₁ at θ ≈ 0. It decays only like x^{−1/2}. There is no geometric factor.

So ρ_R′ := ‖R‖_{H¹(S₁)}/‖u_in‖_{H¹(S₁)} must be computed. 127-Y's r = ‖YX‖ ≤ y′ρ_R′ then holds with this S₁-level ρ_R′ (the (ρ₀/ρ_c′)² factor is already inside it).

### 2.2 Computation (`s3r_rhoR.py`) [IND]
**Model.**
- L is linearised about the **time-mean** of pol_k16 (c_{k=0} + base), per harmonic k with λ = ikΩ. The orbit's k ≠ 0 harmonics are dropped, as in gal_pc 'oseen'.
- ψ–ω formulation, Fourier in θ (|m| ≤ M_s, padded products), 2nd-order finite differences on a graded r-grid (h = 0.01 at the wall), Thom wall condition.
- Outer boundary at R_out = 70: ω = 0, and a Laplace DtN for ψ.
- The source is the curl of (1 − χ_w)B_w u_in, with the cut placed on the vorticity (S3).

**Families (exact Oseen-e₁, regular in the core).**
- U1: uniform e₁.
- U2: uniform e₂ (cross-flow).
- S2: strain r² sin 2θ.
- Wup: the wake of an Oseen source at (−100, 0), i.e. an upstream exterior datum.

**Results** (M_s = 24, h_max = 0.3, N_r = 274):

| k | U1 | U2 | S2 | Wup |
|---|---|---|---|---|
| 0 | 4.4e-2 | **0.42** | 4.3e-2 | 0.30 |
| 1 | 4.7e-2 | **6.5** | 3.2e-3 | **56.6** |
| 2 | 1.7e-3 | 2.8e-3 | 3.0e-4 | 7.3e-2 |

**Refinement** (M_s = 36, h_max = 0.2, N_r = 382; `s3r_rhoR_M36.log`): at k = 0, U1 goes 4.4e-2 → 5.1e-2 (+15 %) and U2 goes 0.42 → **0.32** (−25 %). The run was stopped after these two solves (compute budget; ~200–280 s per solve under pod load). **Discretisation error is ~20 %, so these values are indicative only.**

**Frequency scan, U2** (`s3r_rhoR_freqscan.log`), with λ = iω in place of iΩ:

| ω | 0.30 | 0.40 | **0.4414 = Ω** | 0.48 | 0.60 |
|---|---|---|---|---|---|
| ρ_R′ | 0.35 | 1.04 | **6.56** | 0.69 | 0.066 |

The peak is sharp, with a half-width of about 0.04, and is centred on Ω.

**Reading.**
- **k = 0.** ρ_R′ ≈ 0.4 is first order. The mechanism is the lift/drag change of the cylinder plus near wake under an incoming cross-flow or uniform stream. Its wake crosses S₁. It is not small, but it is O(1), as 127 assumed.
- **k = 1.** The time-mean operator has a marginal eigenvalue at iΩ, which is the mean-flow marginal-stability property of cylinder wakes (Barkley 2006). So its scattering resolvent is nearly singular at the shedding frequency.
  - In the exact Floquet linearisation, the corresponding neutral direction is ∂_τx̄, which the NK phase/Ω border removes (gal_bc §3).
  - So the value 6.5–57 is the **unbordered, time-mean-model** value. It is an upper-type warning, not the Floquet ρ_R′.
  - But nothing yet shows that the bordered k = 1 resolvent is O(1). A resonant mode with half-width 0.04 also makes G₁-type constants large even after bordering.
- **k ≥ 2.** ρ_R′ ≤ 0.073, where the wake family dominates.

## 3. σ₃ and route R3 at this layout (`s3r_sigma_M24.log`) [IND]
Inputs and conventions:
- r = yρ_R′ (the measured value, S₁ level).
- x = P₀/0.736 uses 116's rows, which were computed at (20, 10⁴) and are **not re-measured at (20, 50)** (S4).
- y takes two values: 0.736 (116), and the 116-F floor at this layout, (ρ_b/ρ_c)/√(1 − (ρ_c′/ρ_c)²) = **1.03**. y cannot be below the floor.
- R3 with d-words: ‖A₃‖_θ ≤ (1 + y)(1 + ρ_R) + (1 + ρ_R′)/θ. It is additive, as 127-S1 said.

| k | P₀ (y = 1.03) | ρ_R′ | r | σ₃ (P₀ majorant) | **σ₃ (measured r)** | 1 + √P₀ | **R3 loss** ρ_R = 0 / 0.1 / 0.5 |
|---|---|---|---|---|---|---|---|
| 1 | 67 | 57 | 58 | 69 | **61** | 9.2 | **1e-3** / 1e-3 / 1e-3 |
| 2 | 15.4 | 0.073 | 0.075 | 17.4 | **4.97** | 4.93 | 0.42 / 0.37 / 0.24 |
| 4 | 7.2 | 0.073* | 0.075 | 9.1 | **3.73** | 3.69 | 0.42 / 0.37 / 0.24 |
| 16 | 3.0 | 0.073* | 0.075 | 4.8 | **2.77** | 2.73 | 0.42 / 0.37 / 0.24 |

\* k ≥ 4 uses the k = 2 value. The potential families decrease with k, but the wake family has not been run at k ≥ 3.

With y = 0.736: σ₃ = 43.8 / 4.35 / 3.30 / 2.49, and the R3 loss is 0.51 for k ≥ 2.

- **k ≥ 2:** 127's conclusions survive at R₂ = 100. σ₃ ≈ 1 + √P₀, and R3's loss of 0.24–0.51 is uniform in k, so it is as good as or better than 127's placeholder 0.29 at ρ_R ≤ 0.5.
- **k = 1:** the gain is lost in the time-mean model.

## 4. Status

| item | status | evidence |
|---|---|---|
| Pressure edge condition for the DtN edge (Robin, exterior-harmonic); Lemma 138-P with sharp γ; no edge term, edge non-transparency booked in ρ_R | **CLOSED (PROVED form**, under H-DtN; c_A on Ω_e not re-measured) | §1.1 |
| Π_S at R₂ = 100 | **IND**: 4.9e-2 (k = 120) → 4.7e-3 (10⁴); 127-formula value 0.208 reproduced | `s3r_press_37_50_100.log` |
| Orbit check incl. the full ring value (referee must-fix 3) | **CLOSED (float)**: bound ≥ exact, ratio 1.03–5.4; the 7× excess is the Neumann-edge artefact | same |
| ρ_R′: definition, scattering equation, correction of 127-Y (homogeneous only for r > ρ_b; wake not decayed) | **CLOSED (PROVED form**, T1–T3) | §2.1 |
| ρ_R′ values k = 0 / 2 | **IND**: 0.42 (0.32 refined) / 0.073 (time-mean model, M_s = 24; refinement ±15–25 %) | `s3r_rhoR_M24.log`, `_M36.log` |
| ρ_R′ at k = 1 | **OPEN, negative indication**: 6.5–57 from the time-mean resonance at Ω (scan) | `s3r_rhoR_freqscan.log` |
| σ₃ / R3 at R₂ = 100 | **REDUCED**: k ≥ 2, σ₃ ≈ 1 + √P₀ and R3 loss 0.24–0.51; k = 1 back to the P₀ regime | `s3r_sigma_M24.log` |
| R₂ from 134/135 | **not run**: files absent; scripts parametrised | — |

**Minimal missing input.** A certified or float ρ_R′ at k = 1 for the **bordered Floquet** operator, with the full harmonic coupling and the phase/Ω border. Concretely, rerun the §2.1 scattering with the gal_jac k-coupled Jacobian (bordered) in place of the time-mean block. If it stays ≫ 1, route R3 at k = 1 needs the resonant mode split off explicitly, as a rank-one border in the parametrix.

## 5. Self-referee
- **S1 (time-mean model).** Dropping the orbit's k ≠ 0 harmonics is the largest modelling error. gal_pc measured |u′| at about 70 % of the free stream at k = 1. The k = 1 resonance is a real property of the time-mean operator, but its size in the Floquet problem is not measured here. **Do not use 57 as a certified number.**
- **S2 (c_A).** Π_S uses 121's c_A = 5.26 from the Dirichlet D₂. On Ω_e, ‖Δu‖² = ‖Au‖² + ‖∇π‖² still holds with P_e, but c_A itself (a ratio for the core inverse) is not re-measured. Π_S is linear in √c_A.
- **S3 (source cut and discretisation).**
  - The χ_w cut is applied to the vorticity source, which drops a commutator ∇^⊥χ_w·B_wu_in of O(1/(ρ_b − ρ_a)) = O(0.17) relative on [28.9, 34.7].
  - Radial differences are 2nd order and central, with cell Reynolds numbers up to 10 at h_max = 0.3.
  - M_s = 24 underresolves the scattered wake at r = 50, where its angular width is about 0.03.
  - The two completed refinements moved U1 by +15 % and U2 by −25 %. The resonance is robust under the frequency scan, not under refinement (unchecked).
- **S4 (116 rows).** P₀ and x come from (20, 10⁴). At (20, 50) the ring widths are the same in log-scale, so the potential parts are scale-free, but the vortical b_loc is not. The σ₃ numbers at k = 1 are dominated by r, not P₀, so the verdict there is insensitive to this.
- **S5 (y floor).** The 116-F floor at this layout is 1.03 > 0.736, so 116's y cannot be reused as is. Both values are shown.
- **S6 (Wup normalisation).** The Wup family is normalised on S₁, where it is a thin wake spot. Its ρ_R′ is therefore sensitive to M_s. The k = 1 U2 value (6.5, a smooth incoming field) is the robust one.
- **S7 (not done).** No arb. No k ≥ 3 wake runs. No bordered run. No R₂ ≠ 100 (134/135 absent).
