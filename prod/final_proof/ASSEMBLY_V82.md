# ASSEMBLY v82: full Theorem-105 NK table at Re 65, R₀ 300 (2026-10-02)

Script: `assemble82.py` → `assemble82.log` (python float, < 1 s). Every input in the script carries its source and status, and the script recomputes every number below.
Labels: arb, float-on-arb, IND (float/POD/stand-in), MODEL, ALLOC (an allocation, not a measurement), MISSING.
**No other file was edited.** This is a planning assembly. Every number derived from the street, the trace or N_A is IND.

## 0. Verdict
- **NK is NOT closed, and at IND level it FAILS.** The budget is Z₁_max = 1 − √(thr·K_tr/(1−η)):
  - thr = 4·b·Z₂^A·Y_int = 0.7522, so Z₁_max = **0.1327** (341, K_tr 1, η 0).
  - Over Z₂^A ∈ [1817, 2092] the budget ranges over 0.160–0.099.
  - Without the street, the allocated or required terms already use 0.066.
  - The street↔A Schur term z_AS = Lip₀S·L_S0/(1−r_S) is **0.13–2.3** at the exact-phase c_N (0.544). Only the MODEL c_N (0.146) with a folded interface fits (0.035–0.10).
- **Top 3 binding terms:**
  1. **The street↔A loop (O16×O17)**, through c_N and L_S0.
  2. **The street's internal Perron r_S**: ≥ 0.70 in the plain split, and Z_𝒦 = 1.93 is unconverged, so 1/(1−r_S) ≥ 3.35 and possibly ∞.
  3. **The core transparency loop**: Π_c ≤ c_S₂·N_A·‖ρ_h‖_N with amplification 1.38e4, so ‖ρ_h,0‖_N ≤ 3.6e-6 is needed. The production orbit has not provided it.
- The Y/Z₂ side has a thin margin: K_tr ≤ 1.33 at Z₁ = η = 0.

## 1. Structure
E = DF(x̄)A − I has blocks over {core c, group A (k = 0 wake, x ≥ R₀), street S (1 ≤ |k| ≤ K_c), exterior X/X_A (tail k), Ω}.
- Diagonal: z_cc ≡ 0 and z_ee^comm ≡ 0 (105-E). w_ee is **inverted by group A**, not perturbed.
- A effective Z₁ on the A block comes from eliminating S (Schur): Z₁^eff = Z₁^A + Σ(couplings) + Lip₀S·L_S0/(1−r_S).
- The high-k blocks are separate gates.

## 2. Full table
| # | block / coupling | formula | value | status | source |
|---|---|---|---|---|---|
| **Y₀** | | | | | |
| Y1 | Y₀^c (core defect) | ‖χ̃₁F(x̄)‖_{Y_c} (dd defect on D₂) | — | MISSING (dd tables lack X₀/X_k: defect_dd refuses `arb` rows) | 105 §5.1, 313/326 |
| Y2 | Y₀^e (EXT-XBAR, Ω-class n_Ω) | y0e315 full script; ring coefficients 2A₁ = 14.011, A₂ = 133.05 | — | REDUCED to S_l, δ̄_ext (orbit) | 315, 302 |
| Y3 | Y₀^blend | x̄_G − x̄_ext mismatch on 𝒪 | — | MISSING | 105 §5.1 |
| Y4 | group-A Y_A = K_tr·Y_int | Y_int ≈ 3.3e-7 | 3.3e-7·K_tr | stand-in; K_tr POD | 291 |
| Y5 | street Y_ω (k ≤ 3) | pipeline TRUE residual | 5.9e-10, against a threshold of 1/(4B̂²Z₂) = **7.0e-5** (×1.2e5) | IND; k = 4–8 POD | 343 |
| **Z₂** | | | | | |
| Q1 | Z₂^A (group A, b = 294) | Z2_par + Z2_00 + Z2_def + tail + core | **1938.25** (341, Λ_w); 1881.2 (342 band); 1846.9 (r280, Λ not recomputed) | float-on-arb; b IND | 341, 342 |
| Q2 | street Z₂_ω, B̂_ω | weighted (a₀, q) = (0.1, 0.3) | 43.1, 9.10 (fac 3.35) | IND, MODEL couplings | 343 |
| Q3 | L_Ω | 2λ_Ωθ·max(G_c, G_e/θ_X) | θ·max(242.06, 442.92/θ_X) | arb | 302 |
| Q4 | L_𝒪, L_c, 4.5θ/θ_X² | 105 §5.5 | — | formula; orbit sups MISSING | 105 |
| Q5 | ln B (C_g row) | < 64.0754 vs 64.0 | margin 0.075 | arb, conditional on a_U | 291 |
| Q6 | item 5, a_U + sup\|w_A\| | T vs 0.0633 | **0.0026 (exact) / 0.0237 (modulus): PASS** | arb constants, IND c_N | v81, 315/318 |
| **Z₀ (structural)** | | | | | |
| S1 | z_cc, z_ee^comm | support | 0 | PROVED | 105-E |
| S2 | w_ee (k = 0) | inverted by group A | loop **0.889** (planning, 11 % margin) | float-on-arb (Λ̄_w ≤ 3.614 arb) | 341 |
| S3 | z_ec·z_ce at k = 0 (ring loop) | 117-T: XY = E·X̂·ρ_h ⇒ Π_c ≤ c_S₂·N_A·(‖G_h‖ + Φ_F\|F_h\|) | amplification c_S₂N_A = 12 × 1154 = **1.38e4**. Requirement ‖ρ_h,0‖_N ≤ 3.6e-6 (at ε 0.05); edge share 9e-7 | formula PROVED; N_A IND (coarse); c_S₂ arb owed; ρ_h MISSING | 306, 313, 326 |
| S4 | z_ec·z_ce at 1 ≤ k ≤ K_d | same, per k | symbol rows give ~7 per unit ‖ω‖ (FAIL). Exact X_k tables are built (arb, 2.3e-12); production tables are a pod item | MISSING (pod) | 326 |
| S5 | Ω column | rank-one into C's border; remainder χ₂B_wζ → A | — | REDUCED; ζ per k MISSING | 105 §5.2 |
| **Z₁ (group A internal)** | | | | | |
| G1 | O1 η-core↔tail | reading (B), folded | 0 | REDUCED | 255/265 |
| G2 | O3 (b′) | C_ag/C_mv (enters ln B) | 0.0066 | arb, structural | 327 |
| G3 | O4 row mismatch | certified closed-form rows | 0. Float residue: c_dat sups, s = 0 bin RF (chain tolerates ≤ 0.1) | arb rows, float c_dat | 342 |
| G4 | O2 drift commutator | → B_tail | Δln B 0.011 | float | 255 |
| **Z₁ (core)** | | | | | |
| C1 | Z₁^c (certinv2 defect) | ε(1+κ) | requirement ≲ 3e-3 | MISSING (b8_orbit pod, 6–12 h k = 1) | 75, 326 |
| C2 | r_trunc,k band edge | √π·νR·S_k/(M+1) | S₀ ≤ 6.8e-6 needed | MISSING (orbit) | 326 |
| **street↔A** | | | | | |
| T1 | O16 Lip₀S | 2c_N Σ a_l D_w(l)/D_w2 v_l ∝ A₁c_N | **0.044 / 0.163 / 1.63** (c_N model 0.146 / exact 0.544 / modulus 5.43; A₁ 0.113) | IND (rescaled from 305) | 305 §4.1, v81 |
| T2 | O17 L_S0 | ‖𝕃_𝒦⁻¹(0, g)‖ per ‖h₀‖ ∝ A₁ | **0.70** (diagonal) / **2.01** (×Ĝ_core 2.86) / **4.22** (305's ×6) | IND (rescaled) | 305 §4.2, 343 |
| T3 | r_S (street internal Perron) | ρ(Z_𝒦, z_𝒦r, z_r𝒦, q_r) | ≥ **0.70** (z_𝒦r 0.433, z_r𝒦 1.10); Z_𝒦 1.93 unconverged ⇒ ≥ 1 possible | IND | 343 |
| T4 | z_AS = T1·T2/(1−T3) | Schur | see §3 | IND | this doc |
| **street↔core** | | | | | |
| T5 | S↔c ring at k ≠ 0 | covered by S4 (117-T per k) | — | MISSING | 306/326 |
| **high-k / exterior (separate gates)** | | | | | |
| H1 | band D x·y(120) | ≤ 2.0 | **1.6802**, PASS | arb m = 0 DTN inputs, 286 cells | 344 |
| H2 | ext K* (x·y ≤ 2.5) | sweep | 1.5175e6 / 2.3658e6 | REDUCED | 309/316 |
| H3 | Δw_ee^tail (O11–O13) | e_z 3.7645, c_ee 12.0415, flux slot | 0.1476 / 0.1296 | REDUCED; Λ₀, Λ_W1 POD | 294 O15 |
| H4 | z_K c-row | c_z‖z_K‖, c_z = 12.8852, c₁ = 1.412598 | in the x·y gate | arb constants | 249/295/309 |

## 3. Assembly of Z₁ against the budget
| Z₂^A | thr | Z₁_max (K_tr 1, η 0) | η 0.05 | K_tr 1.1 | K_tr max |
|---|---|---|---|---|---|
| 1938.25 (341) | 0.7522 | **0.1327** | 0.110 | 0.090 | 1.33 |
| 1817 | 0.7051 | 0.160 | 0.139 | 0.119 | 1.42 |
| 2092 | 0.8119 | 0.099 | 0.076 | 0.055 | 1.23 |

Z₁ without the street: C1 (3e-3) + S3 allocation (0.05) + S4 allocation (0.0125) = **0.066**. That leaves 0.067 for z_AS.

| z_AS | diagonal L_S0 | ×Ĝ_core | ×6 (305) |
|---|---|---|---|
| plain split (r_S 0.70), c_N exact | 0.383 | 1.10 | 2.30 |
| interface folded (r_S = q_r + Z_𝒦 hyp 0.10), c_N exact | **0.131** | 0.374 | 0.784 |
| interface folded, c_N model | 0.035 | 0.100 | 0.210 |
| c_N modulus | 1.3–23 | | |

The best realistic case (folded interface, exact c_N, diagonal L_S0) gives Z₁ 0.196 > 0.133, so the condition **FAILS by ×1.5**: (1−Z₁)² = 0.646 against 0.752. Only the MODEL c_N passes.

## 4. What the final orbit and pods must provide
1. **Production orbit with exact k ≠ 0 DtN tables** (core72 / `GAL_DTN_KNZ=arb`, re-polished) that passes the resid340 boundary check. This replaces the contaminated r = 300 trace.
2. From that orbit:
   - **ρ_h** (edge326: S_k, ‖ρ_h,k‖_N);
   - **N_A on Fix(S)** at production size (na326);
   - **Z₁^c** (b8_orbit/certinv2 at k = 0 and k = 1);
   - the Y₀^c dd defect (defect_dd must accept the exact rows).
3. Trace inputs:
   - c_N in arb, which decides O16 (×10 spread);
   - A₁, A₂ measured, with A₃ and A₄ no longer slaved;
   - **L_S0 with the true core inverse** at the current closure;
   - K_c = 8 pipeline residuals at k = 4–8;
   - **Z_𝒦 converged** (n_c ≥ 480);
   - the interface BS folded into the core rows (343 recommendation).
4. Group A:
   - K_tr (POD) and b at Re 65 (d3cert65);
   - Λ in arb (the main debt), and Λ_w recomputed for the clean-radius c_tr;
   - the s = 0 residual bin in a pointwise or H³ norm;
   - the replacement of Y_int (stand-in) by the true Y_A.
5. Exterior and Ω:
   - Y₀^e inputs S_l and δ̄_ext; Y₀^blend;
   - ζ per k; Λ₀, Λ₀′, Λ_W1 sups; orbit sups for L_𝒪 and L_c.
6. **Architecture lever (305 iii):** put k = 0 on x ≥ 300 into the global street solve. The A↔S loop is then inverted rather than small-gained, which removes T4 from Z₁. Its cost moves into N_A/Z₂. On the present numbers this is the only route that does not need c_N ≲ 0.2.
