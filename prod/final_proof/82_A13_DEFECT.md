# 82 — A13 under E(ii), defect targets in the Schur gluing, and the Galerkin defect-certification plan

2026-09-28. Answers:
- REFEREE "71–73" (73's gap: "A13 is not simply E-i only … 73 must carry that replacement item");
- REFEREE "74–76" 76-C ("§3 must be redone in 75's Schur gluing") and 76-D (the certified core must be Galerkin);
- 02 v17 "A13 replacement terms still open" and v18 (x̄ produced in the Galerkin model, scripts/gal/).

Inputs read: 47 §6, 59 (§1–§4), 63, 72, 73, 75, 76, REFEREE_LOG (71–73, 74–76), 02 v16–v18, `scripts/gal/` (API.md, gal_core.py, gal_bc.py).
**02_LEAF_LEDGER.md was NOT edited.** Edited: **63** (block-table rows A6′ and A13, §3.1's E-ii sentence, one header line). New files: `scripts/a13_eii.py` (+ `.log`, float, ~1 min) and `scripts/gal/defect_dd.py` (prototype, selftest ~10 s).

Labels: PROVED / COMPUTED-RIGOROUS (C-R) / INDICATIVE (IND) / OPEN.

```
python3 scripts/a13_eii.py > scripts/a13_eii.log          # §1, §2 numbers (~1 min, float)
python3 scripts/gal/defect_dd.py                           # §3 prototype selftest (~10 s; --no-time skips timing)
```

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | What replaces A13 (𝔄_w, 𝔅_w) under E(ii) | The **core↔GP-E band coupling**, with E attached block-Gauss–Seidel to 75's Schur-glued D. Four coupling factors: e_c = ‖CL_cEL_EE⁻¹‖ and e_t = ‖L_tEL_EE⁻¹‖ (tail→core, the 𝔄_w analogue); f_c = ‖L_Ec‖ and f_t = ‖L_Et‖ (core/T→tail, the 𝔅_w analogue). They enter **Z₀ only, not ‖A‖** (except the E rows of A, §1.3) | algebra PROVED (§1.2) |
| 2 | The Z₀ entries (exact) | z_{c←E} = [e_c(1+κ_ctgβ) + κ_ctg e_t]/θ_E; z_{t←E} = (θ_T/θ_E)g(βe_c + e_t); z_{E←c} = θ_E·ε·[f_c(1+κ_ctgβ) + f_tgβ]; **z_{E←t} = 0**; **loop z_{E←E} = f_c[e_c(1+κ_ctgβ) + κ_ctg e_t] + g f_t(βe_c + e_t)** | PROVED (given 75's Schur blocks) |
| 3 | Why E-i's obstructions do not come back | All four factors are L²-velocity couplings (59 §4.1). No wall trace, no Wiener norm in θ, no level 3. 63 §3.3's "𝔅_w^T unbounded at level 2 by a log" does not arise | PROVED |
| 4 | Numbers | e_t = 0.16–0.31, e_c = (0.019–0.037)κ′_c (59). T↔E loop g·τ_T·e_t: **0.03–0.09 on the kΩ route**, 0.05–0.22 with element-local Λ, but **0.96–2.6 with the global Λ_P = 6.025 (fails)**. With θ_E optimised, the target changes 7.08e-12 → 6.59e-12 (f_c ≤ 1e-4), 5.3e-12 (f_c = 1e-3), 1.2e-12 (f_c = 1e-2); **no window for f_c ≳ 0.05** | IND (sups ASSUMED; f_c OPEN) |
| 5 | Deciding numbers | **f_c ≡ C⁺κ_∇ + G⁺κ₀ ≲ 1e-3** at the band harmonics (it plays the role of 63's "𝔅_w ≲ 0.45"), and a **kΩ-aware bound τ_T** for Σ⁻¹ on the band (not the global Poincaré constant) | OPEN (certinv band outputs) |
| 6 | Defect targets in the Schur gluing (76-C) | Y_tgt = (1−Z₀)²/(2Z₂) = **2.9e-8 (z_gg = 0.5, θ_T = 30) / 8.6e-8 (z_gg = 0.1, θ_T = 12)**. Tail slot ‖F̂_T‖ (F̂_T := F_T − L_tcCF_c): **8.3e-12 / 2.5e-11**. It is capped by row S's κ_ctg‖F̂_T‖ share, not by row T. Core ‖CF_c‖ ≤ 1.3e-8 / 3.9e-8; exterior ‖F_rest‖ ≤ 2.6e-12 / 7.8e-12 | IND (75 plug-ins) |
| 7 | Consequence for 76's precision verdict | Unchanged. 76's design value 9.9e-12 sits inside the new 8.3e-12 – 2.5e-11. x̄ noise must be ≤ 2^-61 … 2^-63 relative, so **dd plus Galerkin refinement is still required** | IND |
| 8 | Galerkin defect-certification plan (§3) | Evaluate the residual in **own dd arithmetic in numpy**: dd FFT (Fourier products), Ozaki-split BLAS for the radial contractions, and exact moments for the pressure-harmonic pairings. Refinement: 2–3 dd-residual + double-GMRES steps. Tail term: **‖F̂_T‖ ≤ ‖F − ∇g‖ + β‖CF_c‖** with any computed g (a variational upper bound, no subtraction). Rigour comes from a priori dd error bounds; arb is used for constants only | plan; items OPEN |
| 9 | Prototype `defect_dd.py` | The gal_core Galerkin residual evaluated in dd agrees with arb to **4.7e-32 relative**, versus 5.6e-16 for float64. The dd FFT product agrees with the direct convolution. A 2^-70 perturbation is resolved to 3.5e-11 relative; in float64 it is lost entirely | C-R (small test) |
| 10 | Production cost | Double-double residual in numpy: ≈ 1.8 h on 2 cores, ≈ 8–12 min on a 32-core pod, peak ≤ 30 GB with 8 workers (≤ 55 GB). Tail-term evaluation ≈ 2× that. Numpy dd costs ×350 per FFT; a compiled dd kernel would be ×10–20 | IND (extrapolated) |

## 1. A13 under E(ii): the replacement terms

### 1.1 What A13 was, and what takes its place
Under E-i, A13 collects the two Z₀ entries between the core A_c and the sup-GP time tail with its Bessel wall-layer loop (63 §3; 30 §6.2):
- Z_tc: tail layer → core, through 𝔄_w;
- Z_ct: core wall field → tail, through 𝔅_w.

Under E-ii (59, option A) the D-part at |k| ≥ K_E is the energy block E. There is no layer, no vorticity-sup slot and no wall trace (73 §1). The coupling between E and the rest of D is still there: it is the **band coupling** of 59 §4.1. x̄ has degree K_x̄ = 25, so E touches only the band B = {K_E − 25 ≤ |k| < K_E} of the core J and of the energy tail T, one-sided with C⁺ = C_osc/2 and G⁺ = G_osc/2 = G/4.

These are exactly "the time-direction Schur terms of 47 §6" that 63 §3.1 left OPEN. The dictionary:

| E-i (A13) | E-ii replacement | definition | 59 source |
|---|---|---|---|
| 𝔄_w (core inverse on tail flux) | **e_c** = ‖C L_cE L_EE⁻¹‖_{Y_E→X_S} | E datum → core slots | κ′_c·z_E (E → Q-rows by IBP onto the test function, ‖v‖ only) |
| (T part of 𝔄_w) | **e_t** = ‖L_tE L_EE⁻¹‖_{Y_E→Y_T} | E datum → tail rows | φ_E = C⁺y_E + G⁺z_E |
| 𝔅_w (core wall trace) | **f_c** = ‖L_Ec‖_{X_S→Y_E} | core field → E data | C⁺κ_∇ + G⁺κ₀ (κ_∇, κ₀ = ‖∇u_c‖, ‖u_c‖_{L²(D)} per unit X_S) |
| 𝔅_w^T (log-divergent at level 2) | **f_t** = ‖L_Et‖_{T→Y_E} | tail field → E data | C⁺‖∇u_t‖ + G⁺‖u_t‖ per ‖Δu_t‖ |

The time weights w_k = |k|^{1/2} of Y_E cancel in every loop product up to (1 + 25/K_E)^{1/2} ≤ 1.07 (59 §2.3). A single factor carries one power of w_{K_E} ≈ 14–18, and θ_E absorbs it. All numbers below are in the w-free normalisation.

### 1.2 The algebra [PROVED]
Order the unknowns as (D, E) with D = (c, t). Let A_D be 75's exact Schur inverse, taken with certinv's C:

  A_D = [[C + CL_ctΣ⁻¹L_tcC, −CL_ctΣ⁻¹], [−Σ⁻¹L_tcC, Σ⁻¹]].

Attach E block-Gauss–Seidel (59 §4.2):

  A = [[A_D, 0], [−L_EE⁻¹L_ED A_D, L_EE⁻¹]].

Then I − AL = [[I − A_DL_D, −A_DL_DE], [L_EE⁻¹L_ED(A_DL_D − I), L_EE⁻¹L_ED A_D L_DE]], and 75 §2 gives A_DL_D − I = −[[R + CL_ctΣ⁻¹L_tcR, 0], [−Σ⁻¹L_tcR, 0]] with R = I − CL_cc.

Put the graph norm on E, ‖x_E‖ := θ_E‖L_EEx_E‖_{Y_E}, so ‖L_EE⁻¹‖ = 1 exactly. 59 §2 proves L_EE is an isomorphism with an exact inverse, which makes this legitimate. In the scaled norms (s_c = 1, s_t = θ_T, s_E = θ_E), with ε := ‖R‖ and β := ‖L_tc‖_{X_S→Y_T} as in 75, the new entries are:

| entry | exact block | bound |
|---|---|---|
| c ← E | −(C + CL_ctΣ⁻¹L_tcC)L_cE + CL_ctΣ⁻¹L_tE | [e_c(1 + κ_ctgβ) + κ_ctg·e_t]/θ_E |
| t ← E | Σ⁻¹L_tcCL_cE − Σ⁻¹L_tE | (θ_T/θ_E)·g(βe_c + e_t) |
| E ← c | −L_EE⁻¹[L_Ec(R + CL_ctΣ⁻¹L_tcR) − L_EtΣ⁻¹L_tcR] | θ_E·ε·[f_c(1 + κ_ctgβ) + f_tgβ] |
| E ← t | 0 (column t of A_DL_D − I is 0, 75 §2) | **0** |
| E ← E | L_EE⁻¹L_EDA_DL_DE | **f_c[e_c(1 + κ_ctgβ) + κ_ctg e_t] + g f_t(βe_c + e_t)** (θ-free) |

For e_c with the λ_tc factor: L_tcCL_cE = L_tc(CL_cE), so β·e_c appears, not λ_tc·‖L_cE‖. This is the same R-on-the-right point as the 62 §4.1 correction.

The leading loop terms are:
- **g f_t e_t**: the T↔E loop. It replaces 59's ℓ_TE, with Σ⁻¹ (g) in place of 47's L_TT⁻¹.
- **f_c e_c**: the core↔E loop. It replaces 59's S_cE.
- κ_ctg f_c e_t and gβ f_t e_c: the cross terms that come from the Schur coupling.

The E ← c entry is O(ε). Gauss–Seidel removes the bare core→E coupling from Z₀ and moves it into the E rows of A (§1.3).

### 1.3 ‖A‖ rows and Z₂ row for E [PROVED given §1.2]
- A_{E←S} ≤ θ_E(f_c·a_SS + f_t·g·λ_tc)
- A_{E←T} ≤ θ_E(f_c·κ_ctg + f_t·g)
- A_{E←E} = θ_E
- A_{S←E} = A_{T←E} = 0
- Z₂^E = A_{E←S}Lip_S + A_{E←T}Lip_T + θ_E·Lip_E, where Lip_E is 59 §4.4's E×E row, re-expressed in the graph norm.

**The trade-off.**
- z_{t←E} ≤ z_b needs θ_E ≥ θ_T g e_t/z_b.
- Z₂^E ≲ Z₂^S needs θ_E·f_c ≲ 1, since Z₂^E ≈ θ_E f_c Z₂^S.

Both can hold only if **θ_T·g·e_t·f_c ≲ z_b**. This is the E(ii) closing condition for A13 and replaces 63 §3.4's "𝔅_w ≲ 0.45".

A Jacobi attachment (A_{E←D} = 0) instead puts θ_E f_c into Z₀ and yields the same product condition, so the condition is intrinsic, not an artefact of Gauss–Seidel.

### 1.4 Numbers [IND; `a13_eii.py`, sups ASSUMED as in 59]
Parameters: g = 73.1/0.85 = **86.0** (N71-3's ‖T‖ = 73.1 replaces 75's 69.8), κ_ct = 2, β = λ_tc = 1, ε = 1e-6, and 75's other plug-ins.

**T-side factor and the T↔E loop.**

| 59 row | e_t | f_t (Λ local, q₂=.3) | loop g f_t e_t | f_t (Λ_P = 6.025) | loop | kΩ route τ_T (hand-evaluated, not in the log) | loop τ_T e_t |
|---|---|---|---|---|---|---|---|
| G 5.5, C_U 1.75, C_osc .25 (K_E 193) | .19 | 4.8e-3 | **.078** | .059 | **.96** | .18 | **.035** |
| G 11.2, 1.75, .25 (287) | .16 | 3.7e-3 | .051 | .098 | 1.35 | .17 | .027 |
| G 5.5, 2.1, .5 (230) | .31 | 8.4e-3 | .22 | .079 | 2.1 | .29 | .089 |
| G 11.2, 2.1, .5 (336) | .25 | 6.2e-3 | .13 | .12 | 2.6 | .25 | .063 |

- The "Λ local" column is 59's reading, Λ = √(2G/(νq₂)): 59's ℓ_TE × g/46.4 reproduces it.
- The global-min Poincaré constant 6.025 (75, 54) makes the loop ≥ 1. **So f_t may not be bounded as ‖Δu_t‖/Λ_P globally.**
- The kΩ route instead bounds the band outputs of Σ⁻¹ with the time pairing, as in 59 §2.1 but on T at the band harmonics k_b = K_E − 25 ≥ 105 > 25, where the no-crossing condition holds:
  - τ_T := C⁺‖∇u‖ + G⁺‖u‖ per unit datum ≤ C⁺√(g/(k_bΩ)) + G⁺·1.4/(k_bΩ − c*), with c* = G + C_U√(G_s/ν).
  - This is Λ-free, but it needs Σ to be coercive in the H-pairing on the band. Σ = L_tt − L_tcCL_ct, and the core Schur term is not skew: **OPEN**.
  - The loop is then 0.03–0.09.

**Core factors.** e_c = κ′_c·z_E = (0.019–0.037)κ′_c; f_c = C⁺κ_∇ + G⁺κ₀ = 0.125–0.25·κ_∇ + 1.4–2.8·κ₀. κ′_c, κ_∇ and κ₀ are certinv band outputs (D1-c, OPEN).

**Effect on the closing** (θ_T and θ_E optimised jointly, `a13_eii.log`):

| scenario | θ_T* | θ_E* | Z₀ | loop | Z₂ | target |
|---|---|---|---|---|---|---|
| 75 baseline, no E coupling (z_gg = .5) | 30.4 | — | 0.616 | — | 2.56e6 | **7.08e-12** |
| f_c ≤ 1e-4 (Λ local) | 24.2 | 3.7e3 | 0.621 | 0.097 | 2.69e6 | 6.59e-12 |
| f_c = 1e-3 | 14.7 | 8.6e2 | 0.634 | 0.13 | 3.11e6 | 5.32e-12 |
| f_c = 1e-2 | 3.4 | 1.0e2 | 0.746 | 0.48 | 6.6e6 (row E) | 1.18e-12 |
| f_c = 0.1 | — | — | ≥ 1 | 4 | — | **no window** |
| f_c = 1e-4, Λ_P = 6.025 | — | — | ≥ 1 | 1.15 | — | **no window** |
| f_c = 1e-4, pessimistic 59 row | 21.5 | 3.4e3 | 0.623 | 0.26 | 2.77e6 | 6.32e-12 |
| f_c = 1e-4, κ′_c = 10 | 19.2 | 4.0e3 | 0.626 | 0.24 | 2.86e6 | 6.04e-12 |
| z_gg = .1, no E coupling | 12.1 | — | 0.243 | — | 3.33e6 | 2.12e-11 |
| z_gg = .1, f_c = 1e-3 | 6.6 | 8.6e2 | 0.281 | 0.13 | 4.41e6 | 1.45e-11 |
| z_gg = .1, f_c = 1e-2 | 2.5 | 1.0e2 | 0.541 | 0.48 | 8.27e6 | 3.1e-12 |

**Reading.** The E-ii replacement for A13 costs ≤ 7 % of the target at f_c ≤ 1e-4, ≤ 30 % at 1e-3, ×4.5–6 at 1e-2, and closes nothing at ≳ 0.05. It is benign **only if** both of the following hold:
- (a) f_c ≲ 1e-3, i.e. κ₀ ≲ 4e-4 and κ_∇ ≲ 8e-3 at the band harmonics per unit X_S;
- (b) the T-side factor is bounded per band harmonic (the kΩ route or local Λ), not through Λ_P.

Whether (a) holds is not known. X_S carries the ℓ¹ time weight ρ^{|k|}|k| ≥ K_E − 25 on the e slot, which helps. But a crude Biot–Savart bound from a sup-vorticity slot to ‖u‖_{L²(D)} on the r ≤ 100 disc is **not** small (O(1–100)). As with 𝔅_w, f_c must be computed sharply from certinv on the band. It is a finite-dimensional norm-equivalence constant: sup ‖u_c‖_{L²}, ‖∇u_c‖_{L²} over the X_S ball of J_k, via the dual/row-norm method of 63 §4.2 with the wall-trace functional replaced by the L² velocity functional, where the norm is exactly computable as a Gram eigenvalue on the Y-side variant.

### 1.5 E → interface/exterior (carried unchanged from 59)
- E → interface rows: Agmon on χv, with no c_E (59 §4.1). Per unit datum, ‖χv‖_∞ ≤ π^{−1/2}(z_Ex_E)^{1/2} ≈ 0.71, times the interface slot weight, divided by w_{K_E}: ≈ 0.05·W_I. **The weight W_I at [98, 100] is OPEN (A11).**
- Exterior overlap: e^{−β_Eδ} ≤ 4e-4 at δ = 1 (59 §4.3). IND.
- Both are Z₀ entries in row "interface" with column E. `a13_eii.py` carries them as `z_Eif` (default 0).

## 2. Defect targets redone in 75's Schur gluing (76-C)

**Y₀ rows** (75 §1, blockwise):
- row S: ‖CF_c‖ + A_SS0‖F_rest‖ + κ_ctg‖F̂_T‖;
- row T: θ_Tg‖F̂_T‖, with F̂_T := F_T − L_tcCF_c;
- row E: θ_E‖L_EDA_DF_D‖. There is no F_E, because F(x̄) has |k| ≤ 2K_x̄ = 50 < K_E (76 §3, exact).

**Target.** Y_tgt = (1 − Z₀)²/(2Z₂). This is the **Y₀ level**: 75's "target" equals Y_tgt/‖A‖ with ‖A‖ ≈ 4.05e3 (referee 76-C units point).

**Shares.**
- Row T: 0.9 to the tail, 0.1 to the enclosure.
- Row S: 0.45 core, 0.35 exterior + Γ, 0.05 to κ_ctg‖F̂_T‖, 0.05 to E_coef, 0.10 to the enclosure.
- The tail budget is min(0.9Y/(θ_Tg), 0.05Y/(κ_ctg)), maximised over θ_T.

| scenario | θ_T | Z₀ | Z₂ | **Y_tgt** | ‖F̂_T‖ from row T | **‖F̂_T‖ binding (row S cap)** | ‖CF_c‖ | ‖F_rest‖ | E_coef |
|---|---|---|---|---|---|---|---|---|---|
| z_gg = .5, g = 82.1 (75 as is) | 30.2 | 0.617 | 2.56e6 | 2.87e-8 | 1.04e-11 | **8.7e-12** | 1.29e-8 | 2.6e-12 | 3.6e-13 |
| **z_gg = .5, g = 86.0** | 30.2 | 0.617 | 2.57e6 | **2.86e-8** | 9.9e-12 | **8.3e-12** | 1.29e-8 | 2.6e-12 | 3.5e-13 |
| **z_gg = .1, g = 86.0** | 12 | 0.242 | 3.34e6 | **8.62e-8** | 7.5e-11 | **2.5e-11** | 3.88e-8 | 7.8e-12 | 1.1e-12 |
| z_gg = .1, bridge off | 12 | 0.242 | 2.06e6 | 1.40e-7 | 1.2e-10 | 4.1e-11 | 6.3e-8 | 1.3e-11 | 1.7e-12 |
| z_gg = .1, bridge at Λ = 4 (referee 75) | 12 | 0.242 | 3.99e6 | 7.21e-8 | 6.3e-11 | 2.1e-11 | 3.25e-8 | 6.5e-12 | 8.9e-13 |
| z_gg = .5, bridge at Λ = 4 | 30.2 | 0.617 | 2.82e6 | 2.60e-8 | 9.0e-12 | 7.6e-12 | 1.17e-8 | 2.35e-12 | 3.2e-13 |
| z_gg = .1, E attached, f_c = 1e-4 | 10 | 0.250 | 3.6e6 | 7.82e-8 | 8.2e-11 | 2.3e-11 | 3.5e-8 | 7.1e-12 | 9.7e-13 |
| z_gg = .1, E attached, f_c = 1e-2 | 2.75 | 0.484 | 9.73e6 | 1.37e-8 | 5.2e-11 | 4.0e-12 | 6.2e-9 | 1.2e-12 | 1.7e-13 |

Against 76 §3 (direct/parametrix gluing):
- The design Y_tgt rises from 7.2e-9 to 2.9–8.6e-8, because Schur removes κ_ct/θ_T from Z₀.
- The **tail slot is about the same**: 8.3e-12 – 2.5e-11 against 76's 9.9e-12. This matches the referee's 2e-12 – 2e-11 estimate.
- In the Schur gluing the tail slot is capped by **row S** through κ_ctg‖F̂_T‖, not by row T. Lowering κ_ct raises it linearly, up to the row-T value (7.5e-11 at z_gg = .1).
- The core slot ‖CF_c‖ is 1.3–3.9e-8, ×4–13 looser than 76's Y_S = 2.9e-9.
- The exterior slot is tighter per unit, 2.6–7.8e-12 against 76's 2.2e-9 total for Y_ext + Y_Γ. The reason: under Lemma M it enters multiplied by A_SS0 = 3.88e3, while 76 budgeted the X-side value.

**Precision (76 §2.3 map, re-evaluated).** Take the sandbox rate ‖(I−Q)Lδ‖ ≈ 8.2e4·ε, times the production factor 20, at half the tail budget. Then **ε ≤ 2.5e-18 (2^-62.5) at z_gg = .5, and 7.6e-18 (2^-60.9) at z_gg = .1**, relative to max|x̄| = 16. 76's verdict stands: double precision is out; dd storage plus Galerkin refinement is required.

The Y_ext budget of 2.6e-12 is a **new** tight item. It covers the exterior/closure rows (gal_bc rows A/B, the truncated W-DtN remainder O(m⁴/z³)). These rows are not Galerkin continuum rows, and the truncation remainder is an operator error, not an arithmetic one. It must be booked in the exterior certificate (66 / A1).

## 3. Defect-certification plan for the Galerkin core (scripts/gal, doc 77 pipeline)

### 3.1 Object
- x̄ = (c[k,m,j], Ω) in gal_core's layout (Fix(S)-packed), with K = K_x̄ ≤ 25, M ≤ 600, n ≈ 200 radial dofs of the C² basis.
- The residual rows are **R[k,m,j] = ⟨F(ψ), A y_{k,m,j}⟩**, the continuum Stokes pairing (72) with the pressure harmonics π_y of 72 P0, plus:
  - gal_bc's closure rows A/B (r = R);
  - the drag and phase border rows (70);
  - F in velocity (ζ×u) form, which is gradient-free because A y ∈ H.
- The certificate needs three things:
  - (i) ‖QF(x̄)‖, fed to ‖CF_c‖ and, through L_tcCF_c, to F̂_T;
  - (ii) the tail term ‖F̂_T‖;
  - (iii) the exterior and border rows.
- **76-D requirement.** The matrix that certinv certifies must be the Galerkin matrix of the same pairing (gal_jac's blocks), with its quadrature and rounding radius booked in Lrad (§3.3). The collocation `se_block` outputs of 38/56/74 are not usable.

### 3.2 Exact residual evaluation in double-double: which operations, which library
Where the cancellation lives: R is O(1e-9) after double Newton, while its terms are O(1)–O(1e3) (Ω∂_τ, ν∂³ and ζ×u, with derivative scale p²/h). What the refinement and the certificate need is R to absolute accuracy ≪ 1e-15.

| operation (gal_core line) | size at production (K=25, M=600, n=200, n_q ≈ 520) | dd method | library |
|---|---|---|---|
| fields ψ^{(d)}(r_q) = Σ_j c·φ_j^{(d)}(r_q), d = 0..3 | 4 GEMMs (51·1201) × 200 × 520 | **Ozaki split**: split dd c into s_c ≈ 5 slices of ≈ 22 bits (53 − log₂200)/2 against the float64 basis table (s_P = 3 slices). Each slice product is an exact BLAS GEMM, and the slices are summed in dd (the certinv2 Lemma S mechanism, 74) | numpy/BLAS + own dd |
| u_r, u_θ, ζ, ζ′ (1/r, m, m² factors) | pointwise | dd mul/add; 1/r to dd by one Newton correction (`dd_recip`) | own dd (numpy) |
| base flow (gal_bc f = r − 2 + 1/r) | pointwise | dd, exact rational in r | own dd |
| products ζ·U_r, ζ·U_θ (alias-free, truncated) | 2 products per radial point, grid 128 × 2048 (power of 2 ≥ 3/2 rule) | **dd FFT**: radix-2 DIF, dd butterflies, twiddles correctly rounded from mpmath at 140 bits (`fft_dd`) | own dd (numpy) |
| ikΩ, ν terms | pointwise | ν = 2/65 and Ω in dd | own dd |
| pairing Σ_q 2πw_qr_q F·conj(Ay) | per m: (51 × 520) × (520 × 200), for 2 components | Ozaki split, as for the fields (test fields are float64 inputs, exact by fiat; **their quadrature error is §3.3's item**) | numpy/BLAS + own dd |
| pressure-harmonic part of Ay (a_j(r/R)^{\|m\|} + b_j r^{−\|m\|}) | 2 functionals per (k,m) | **exact moments**, see §3.3 | arb (python-flint) |
| closure rows A/B, drag, phase | O(M) per k | dd; the transcendental symbols (√, K-Bessel ratios) from arb, correctly rounded | arb → dd |

**Why own dd in numpy and not mpmath/flint for the bulk.**
- mpmath costs ~1e4× double: out.
- python-flint `acb.dft` at 128 bits measures ≈ 23 ms per 2048-point transform, about 560× numpy. It is rigorous, but it is no faster than numpy-dd, and it cannot use BLAS for the contractions.
- numba is not installed.

So: **numpy dd for everything heavy, arb only for constants and moments**, and rigour from a priori bounds (§3.4).

**Performance estimate** (measured ratios: `defect_dd.py` timing, 2 cores).

| part | float64 today | dd factor | dd, 2 cores | dd, 32-core pod |
|---|---|---|---|---|
| products (gf.product 3.0 s per 200 radial pts, ×2.6 for n_q = 520, 2 products) | ≈ 16 s | ×350 (dd FFT vs scipy complex FFT, measured 320–430) | ≈ 1.6 h | ≈ 6–8 min (the radial chunks are independent) |
| fields + pairing GEMMs (≈ 4e10 complex MAC) | ≈ 25 s | ×15–20 (Ozaki slices, BLAS speed) | ≈ 8 min | ≈ 1 min |
| pointwise dd | ≈ 2 s | ×125 (measured) | ≈ 4 min | < 1 min |
| **one dd residual** | **≈ 45 s** | — | **≈ 1.8 h** | **≈ 8–12 min** |

- **Memory:** chunk of 16 radial points on a 128 × 2048 dd-complex grid ≈ 134 MB per array, about 25 live temporaries, so ≈ 3.4 GB per worker. With c in dd (0.4 GB) and test-field chunks, **8 workers fit in ≤ 30 GB**, inside the 55 GB cap.
- A compiled dd kernel (C/numba, qd-style) would cut the ×350 to ×10–20 and bring one residual under 5 min on 2 cores. That is optional.

### 3.3 Quadrature and the pressure harmonics (continuum = what is evaluated)
gal_core's quadrature has npts = 2p + 6 Gauss points per element: exact for the polynomial part (degree ≤ 4p + 11), and spectral for the Laurent factors r^{−a}. The certificate needs either exactness or a bound.

- **Laurent part.** On element [a_e, b_e] ⊂ [1, 100], the only singularity of r^{−a} is r = 0. With c_e = (a_e + b_e)/(b_e − a_e), the Bernstein ellipse parameter is ρ_e = c_e + √(c_e² − 1). Examples: [1, 1.2] gives ρ ≈ 22; [50, 100] gives ρ ≈ 5.8.
  - The Gauss remainder is ≤ (64/15)·M_ρ·ρ^{−2n}/(ρ² − 1) (Trefethen, ATAP Thm 19.3), with M_ρ = sup over the ellipse of |integrand|.
  - At n = 26 this is ≤ 1e-35 relative on every element. **Rigorous, and cheap**: M_ρ comes from the coefficient ℓ¹ norms times sup|r^{−a}| on the ellipse.
- **Pressure harmonics.** r^{±|m|} with |m| ≤ 600 have M_ρ ~ (1 + δ)^{600}, so Gauss is not usable. But π_y has only **two** radial shapes per m: π = a_j(r/R)^{|m|} + b_j r^{−|m|}. So the pressure part of row (k,m,j) is a_j·I₊(k,m) + b_j·I₋(k,m), with I_± = ⟨F_{k,m}, ∇(r^{±|m|}e^{imθ})⟩.
  - There are two scalars per (k,m), about 1e5 in total.
  - They are evaluated by **exact moments**: per element, F_{k,m}(r) is a Laurent polynomial (the fields are polynomials times r^{−a}; the base flow is Laurent), so ∫r^{s}dr is closed form in arb.
  - F_{k,m}'s monomial coefficients come from the same dd pipeline (a change of basis on each element), with an a priori bound.
- **gal_jac blocks (for certinv).** The same two devices applied to bilinear entries give the Galerkin matrix with an entrywise radius. That radius goes into Lrad (74 Lemma N). This settles the "certified core = Galerkin" requirement (76-D) **as a procedure**. The measurement ‖I − C L_cc^Gal‖ is still OPEN until gal_jac exists at production size.

### 3.4 Rigour of the dd evaluation (no intervals)
- dd primitives: TwoSum and Veltkamp–Dekker TwoProd are error-free (no FMA needed). AccurateDWPlusDW has relative error ≤ 3u², and DWTimesDW with the cross terms has ≤ 7u² (Joldes–Muller–Popescu 2017), u = 2^-53.
  - **The exact bound for the implemented variant of dd_mul must be checked against JMP's Algorithm 10 before it is used: OPEN, minor.**
- For each stage, use γ-type a priori bounds with u_dd := 7u² ≈ 3.9e-31:
  - FFT: |error| ≤ (log₂N + 1)·u_dd·(1 + ε_tw)·‖a‖₁ per output;
  - sums: γ_N^{dd}·Σ|terms|;
  - Ozaki GEMMs: exact slices, and the dd summation of s_c·s_P slice products.
- These are the same bookkeeping as 76 B3, in dd. At production the resulting absolute error on R is **≲ 1e-24**, against budgets of ≥ 2.6e-12. So the arithmetic contributes nothing measurable, and the certificate needs no interval arithmetic in the heavy part.
- Preconditions to assert: no overflow; no underflow into subnormals in lo parts (lo = 0 is fine; underflow gives absolute errors ≤ 2^-1074 per op, which are added to the bound).
- **Alternative route (fully exact).** Quantise x̄ to 2^-110 and run 76's exact-integer Stage 1 on the Galerkin rows. This costs 13–35 CPU-h at 65's floor, against ≈ 4 CPU-h for dd. Keep it as the cross-check at one small size.

### 3.5 Galerkin refinement steps
- **G0.** gal_newton (double; Galerkin rows; gal_pc) to its floor (‖R‖ ≈ 1e-9, as v16). Keep the PC factorisation.
- **G1.** Promote x̄ to dd (lo = 0), including Ω.
- **G2 (loop, i = 1, 2, 3):**
  - (a) r_i := R_dd(x̄), from the production defect_dd: all rows, including closure/border rows in dd.
  - (b) Solve J(x̄_hi) y = −fl(r_i) with gal_newton's right-preconditioned GMRES + gal_pc at relative tolerance **η = 1e-6** (no PC refresh).
  - (c) x̄ ← x̄ ⊕ y (dd add, Fix(S) preserved because y is packed).
  - (d) Stop when ‖r_i‖ (in the row-S weighting) ≤ **ρ_stop = 1e-16**, or when a step gains less than ×1e3. The stall is the dd/closure floor, which must then be reported.
  - Expected contraction per step: ‖r_{i+1}‖ ≲ (η + ‖J⁻¹‖‖B‖‖y‖)‖r_i‖. That gives about 1e-9 → 1e-15 → 1e-21: **2 steps, 3 at most**.
  - Why ρ_stop = 1e-16: ‖CF_c‖ ≤ ‖C‖·ρ with ‖C‖ ≈ 4e3, giving ≤ 4e-13 ≪ 1.3e-8, and it keeps the x̄ noise ≤ 2^-62 needed for the tail (§2).
- **G3.** Quantise x̄ to the dyadic grid 2^-110 (integers·2^-110). This is the certified centre.
- **G4.** Certified evaluation (§3.4) of:
  - (i) the Galerkin rows;
  - (ii) ‖CF_c‖ via certinv's C;
  - (iii) the tail term (§3.6);
  - (iv) the exterior/border rows.
- **Cost:** G2 is 3 × (one dd residual ≈ 10 min pod + one GMRES solve ≈ one Newton step), and G4 is ≈ 3 dd-residual equivalents. **The total is below one day on a 32-core pod.** Memory is ≤ 30 GB for dd plus gal_pc's 53.5 GB plan. **These two must not run concurrently**: 30 + 53.5 GB exceeds the 55 GB cap, so G2(a) and G2(b) must be sequential with the PC factors kept on disk or rebuilt.

### 3.6 The tail term
In 75's norms, Y_T is the tail-tested residual. With the Stokes pairing, its Riesz representative is (P − Q)F, where P is the Leray projector and Q the H-orthogonal projector onto A(J) ⊂ H. So QP = Q.

**Bound [PROVED].** For any scalar g ∈ H¹(D):

  ‖F̂_T‖ ≤ ‖(P − Q)F‖ + β‖CF_c‖ ≤ ‖F − ∇g‖_{L²(D)} + β‖CF_c‖,

since ‖(P − Q)F‖ ≤ ‖PF‖ = min_g‖F − ∇g‖. (The inequality ‖(P−Q)F‖ ≤ ‖PF‖ holds because P − Q is the orthogonal projector onto H ⊖ A(J).)

- This is a **variational upper bound**: any computed g gives a rigorous bound, and the quality of g only affects tightness.
- It needs **no ‖F‖² − ‖QF‖² subtraction** (76 §4.3). After G2, QF ≈ 1e-16, so nothing is lost by dropping Q.

**Procedure.**
1. **F in full band.** gal_core truncates products to (K, M). The discarded |m| ∈ (M, 2M] and |k| ∈ (K, 2K] content is tail and must be included. Use the untruncated product (Kout = 2K, Mout = 2M; grid 256 × 4096, ×2 cost). Then add the |k| > 2K_x̄ part, which is exactly 0.
2. **g.** Per (k,m), g is the Neumann pressure of F: a radial 1-D problem with Δg = div F and ∂_ng = F·n on r = 1 and on r = R. Solve it in dd in the same C² basis (or at higher p). Cost: 51 × 2401 small banded solves, negligible.
3. **‖F − ∇g‖².** Per element, (F − ∇g)_{k,m}(r) is a Laurent polynomial, so ∫|·|²r dr is evaluated by exact moments in arb from dd coefficients with a priori bounds (§3.3). No quadrature error.
4. **Size check.** The budget is 8.3e-12 – 2.5e-11. 76 §3's resolution rule says to plan for the ×1.33 step (ε_top ≈ 1e-14) and measure. Beyond what refinement removes, the tail is a **resolution** quantity: (I−Q) of a converged x̄ is set by basis truncation, not by precision.

**Cost:** ≈ 2 dd residuals plus the 1-D solves and the moments. Memory is as §3.2 with a 2× grid, so run 4 workers.

### 3.7 What the prototype shows (`scripts/gal/defect_dd.py`, selftest ≈ 10 s)
Test size: K = 2, M = 4, 2 elements, p = 6, n = 9, n_q = 36. It uses gal_core's own basis tables, test fields and quadrature as float64 inputs (exact by fiat), and gal_bc's base flow.

| check | result |
|---|---|
| dd FFT (N = 32) vs mpmath DFT | 2.3e-31 abs (Σ\|x\| = 41) |
| dd residual, direct convolution vs dd-FFT convolution | 3.1e-33 |
| **dd residual vs arb (300 bits; radius 6e-90)** | **4.2e-33 abs = 4.7e-32 relative to max\|R\| = 8.8e-2** (FFT path 3.0e-32) |
| gal_core float64 residual vs arb | 4.95e-17 abs = 5.6e-16 relative |
| refinement regime: R(c + δ) − R(c), δ ~ 2^-70 relative (in lo only), ‖ΔR‖ = 1.2e-22 | dd error 4.3e-33 (**3.5e-11 relative**); float64 sees 0 (δ lost below its 5e-17 noise) |
| timing: dd FFT / complex128 FFT | ×320–430; pointwise dd complex mult ×123 |

This confirms the kernel design: dd reproduces arb to u_dd·‖terms‖, and it resolves residual differences 15 orders below float64's noise floor. It does **not** test:
- the quadrature/moment rigour (§3.3);
- the closure rows;
- the Ozaki GEMM path (the prototype contracts with a dd loop);
- the a priori error-bound code (§3.4).

## 4. Self-referee (adversarial)

| # | objection | verdict |
|---|---|---|
| S1 | "The graph norm on E changes 59's X_E, so 59's Z₂ Lip rows no longer apply." | True. Lip_E and the E-input Lip rows must be re-expressed through ‖x‖_{X_E} ≤ (59 inverse constants)·‖x‖_graph, a factor ≤ 1–2 (59 §0 #5). `a13_eii` sets Lip_E = 0 by default; with Lip_E = Lip_T the target is unchanged at 3 digits. **Stated, not fully done.** |
| S2 | "Gauss–Seidel vs a full 3×3 Schur inverse: is GS the right choice?" | A full Schur on (c, t, E) would remove z_{c←E} and z_{t←E}, but Σ would then need E's band, i.e. more certinv work. GS is what 59 §4.2 assumed. The product condition θ_Tg e_t f_c ≲ z_b also appears under Jacobi (§1.3), so it is not a GS artefact. It would weaken under a full Schur (then only f_c e_c-type terms and ε remain). **This is a real option if f_c turns out ~1e-2.** |
| S3 | "The kΩ route τ_T assumes coercivity of Σ in the H-pairing on the band." | Correct, and it is marked OPEN. Σ = L_tt − L_tcCL_ct; the Schur term has no skew structure. What is safe is the element-local-Λ reading (loop 0.05–0.22), and that needs T's band functions to live where Λ_e is large. The global Λ_P = 6.025 fails. **Deciding.** |
| S4 | "f_c ≲ 1e-3 may be hopeless (crude Biot–Savart gives O(1–100))." | Possible. It is the direct analogue of E-i's 𝔅_w crude 19.8 vs the required 0.45. Remedies: (i) sharp f_c from certinv; (ii) a full Schur on E (S2); (iii) a larger K_E, which widens the core band gap. **Flagged as the top E-ii risk for A13.** |
| S5 | "Row S's κ_ctg‖F̂_T‖ cap is set by a 0.05 share, which is arbitrary." | The share is a choice. The physics cap is row T: 9.9e-12 (z_gg .5) / 7.5e-11 (z_gg .1). Changing the shares moves the binding value between those caps. The precision conclusion (2^-61…2^-63) holds either way. |
| S6 | "The ×20 production factor and the 8.2e4 map are 76's sandbox heuristics." | Yes (IND). The dd + refinement plan does not depend on them. It aims at ρ_stop = 1e-16, which is ≥ 100× inside every scenario. |
| S7 | "Numpy dd ×350 is too slow." | 8–12 min per residual on the pod is acceptable for ≤ 10 evaluations. The risk is memory, not time. The GMRES/PC and the dd evaluation must not coexist (§3.5 G4 note). |
| S8 | "dd_mul's 7u² bound is quoted, not checked for the implemented variant." | Correct: §3.4, OPEN (minor). The measured error (4.7e-32 relative after ~1e3 ops) is consistent with it. |
| S9 | "Test fields are 'exact by fiat' in the prototype, but in the proof A y is the continuum test function." | Right. The float64 test-field tables carry a representation error ~u·‖Ay‖. In the certificate the test fields are built in dd from the basis's exact rational/Jacobi data, or their error is bounded (≤ u‖Ay‖·‖F‖₁, which is harmless only because ‖F‖ is tiny after refinement: u·1e3·1e-9 ≈ 1e-22). **Must be carried as a term.** |
| S10 | "Y_ext ≤ 2.6e-12 is tight, and gal_bc row B is a truncated DtN." | Yes. It is a new tight item for 66/A1. It is not an arithmetic item. |

## 5. Proposed ledger lines (for 02; NOT edited)
- **A13 under E(ii) (82 §1, algebra PROVED; numbers IND).** The replacement is core↔GP-E band coupling in 75's Schur gluing with E attached by Gauss–Seidel. Z₀ entries: z_{c←E}, z_{t←E}, z_{E←c} = O(ε), z_{E←t} = 0, and the loop f_c[e_c(1+κ_ctgβ)+κ_ctg e_t] + g f_t(βe_c+e_t). No wall trace and no level 3.
  - **Deciding:** f_c = C⁺κ_∇ + G⁺κ₀ ≲ 1e-3 (the 𝔅_w analogue), and the T-side factor bounded per band harmonic (the kΩ route, loop 0.03–0.09). The global Λ_P bound fails (loop ≥ 1).
  - Target loss ≤ 7 % at f_c ≤ 1e-4; no window at ≳ 0.05. 63 rows A6′/A13 updated.
- **Defect targets, Schur gluing (82 §2):** Y_tgt 2.9e-8 (z_gg .5) / 8.6e-8 (z_gg .1). Tail ‖F̂_T‖ ≤ 8.3e-12 / 2.5e-11 (row-S capped); core ‖CF_c‖ ≤ 1.3e-8 / 3.9e-8; exterior ‖F_rest‖ ≤ 2.6e-12 / 7.8e-12 (**new tight item**). x̄ noise ≤ 2^-61…2^-63: 76's dd + refinement verdict stands. Replaces 76 §3.
- **Galerkin defect plan (82 §3):**
  - Own dd in numpy (dd FFT, Ozaki-split BLAS, dd pointwise), with arb for constants and exact moments. Rigour by a priori dd bounds.
  - Refinement G0–G3: 2–3 steps at η = 1e-6 down to ρ_stop = 1e-16, then quantise to 2^-110.
  - Tail term: ‖F̂_T‖ ≤ ‖F − ∇g‖ + β‖CF_c‖, with any g (the Neumann pressure) and exact Laurent moments.
  - Cost ≈ 10 min per dd residual on the pod, ≤ 30 GB, not concurrent with gal_pc.
  - Prototype `scripts/gal/defect_dd.py`: dd vs arb 4.7e-32 relative (C-R, small test).
- **OPEN (new):**
  - f_c and κ′_c on the band (certinv);
  - τ_T via coercivity of Σ in the H-pairing;
  - the graph-norm Lip_E;
  - the dd_mul bound check;
  - the test-field representation error term;
  - Y_ext ≤ 2.6e-12 on the gal_bc closure rows;
  - the production defect_dd (Ozaki GEMMs, moments, closure rows).
