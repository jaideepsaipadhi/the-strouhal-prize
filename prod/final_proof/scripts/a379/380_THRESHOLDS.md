# 380 — Assembly threshold sheet (all orbit-side inputs and their pass lines), after 364–379

## Fixed inputs (orbit-free, status)
| item | value | status |
| NK closing | (1−Z₁)²(1−η) > 2·b·Z₂^A·Y_A·K_tr, b 294, Z₂^A 1938.25 | 364 PROVED |
| G (street↔A coupling, 356/359) | **≤ 5.38 rigorous (379 v2)** (v1: 35.19) (379: arb cell sups, Schur, η ≤ 400; tail > 400 ≤ ~1e-7 analytic) ⇒ street↔A Z₁ ≤ 0.320 | 379 RIGOROUS; float optimum 14.0 ⇒ 0.174 |
| C_U^W(R₀=300) | ≤ 90 (T=90 run pending); enters a_U (item 5 / Q6): T scales ≤ ×1.43 ⇒ 0.0026→0.0037 (exact) / 0.0237→0.034 (modulus) vs 0.0633 | PASS (ratio) |
| K_tr sup rows | factor 1 (367) | PROVED |

## Budget as a function of the total Z₁ (Y_int = 3.3e-7 reference)
| Z₁ total | K_tr,η | Y_A max | K_tr max (at Y_int 3.3e-7) |
|---|---|---|---|
| 0.174 | 1.0,0.0 | 5.99e-07 | 1.81 |
| 0.174 | 1.1,0.05 | 5.17e-07 | 1.72 |
| 0.250 | 1.0,0.0 | 4.94e-07 | 1.50 |
| 0.250 | 1.1,0.05 | 4.26e-07 | 1.42 |
| 0.320 | 1.0,0.0 | 4.06e-07 | 1.23 |
| 0.320 | 1.1,0.05 | 3.50e-07 | 1.17 |
| 0.385 | 1.0,0.0 | 3.32e-07 | 1.01 |
| 0.385 | 1.1,0.05 | 2.87e-07 | 0.96 |

**Binding observation:** with the rigorous G (Z₁ street part 0.320) the other Z₁ items (S3 ring loop, S4 k≠0 loop, C1 core
defect, interface 1e-4) have only ≈ 0.02 left at the realistic 0.340 limit, and K_tr must be ≤ 1.17. With the float-optimal G (0.174) the
same items have 0.166 and K_tr ≤ 1.72. ⇒ **Tightening the rigorous G from 35 toward 14 is worth ~0.15 of Z₁** (379's majorants are
separable cell sups; the loss is mostly ε₀‖X‖ 0.69 vs 0.57). Target for a re-tightened bound: G ≤ 20 ⇒ street Z₁ ≈ 0.20.

## Orbit-side pass lines (fill in from the production orbit)
| quantity | pass line (realistic K_tr 1.1, η 0.05) | source |
|---|---|---|
| Y1 per region (def350 strong residual through A-gains) | Y_A ≤ 3.5e-7 (Z₁ 0.32) … 5.2e-7 (Z₁ 0.174); per-region F targets ≈ 1e-9–1e-8 | 351, 364 |
| out-of-band harmonics | |c_{K+1}|·4 below the Y1 share; tail ratio ≈ 0.28 measured ⇒ K ≈ 18 | v99 |
| ρ_h,0 (S3 ring loop) | ≤ (allocation)/1.38e4; allocation ≤ remaining Z₁ room (see binding observation) | 306/366 |
| Ĝ_core (k≠0 interface) | < 138 (Schur), target ≤ 70 | 368 |
| Z₁^c (core certinv2 defect) | ≤ remaining room (≤ 1e-2 planned) | 366 |
| N_A (production, Fix(S)) | consistent with the S3 amplification 1.38e4 (or re-derive S3) | 351 |
| K_tr total (incl. L¹ rows, interior) | ≤ 1.17 (Z₁ 0.32) … 1.72 (Z₁ 0.174) | 367/380 |
| street k = 4–8 residual | ≪ 7e-5 threshold (343: 5.9e-10 at k ≤ 3) | 343 |
| c_N | exact 0.544 keeps z_AS in the folded-interface route ≤ 0.131 | V82 §3 |
| orbit sups C₀, G₀, C_osc^W, ‖τ‖, C_U, C₀₁, N(v̄), L_Ω, L_𝒪 | arb on the orbit; feed b0_A/Z₂ (re-derive Z₂^A if they move) | 105/258 |
| Ω column ζ_k | finite; enters S5 | 105 §5.2 |
