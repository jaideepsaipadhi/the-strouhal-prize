# 219. Group A: Z2_par levers. (a) short-time / two-phase weight switch, (b) core-trace C_T̃^w, (c) R₀ ∈ {200, 250, 300, 400}; combined Y requirement

Parameters as 212: Re 65, ν = 2/65, D = 1.3635, A = D/√(4πν); ε₀ = A/√R₀ (0.155052 at R₀ = 200). Env always PPL_NU=0.03076923076923077 PPL_D=1.3635.
Scripts (scratchpad `a219/`, arb/python-flint):
- `r8c_trace.py`: a copy of `re65/agrp_r8c.py` with one change, the v(R) trace bound of §2 (lines 201–213). Everything else is byte-identical.
- `z2_219.py` / `z2_219c.py`: Z2_par by exact Grönwall (212's `z2poly.py` logic). Adds a multi-phase driver for lever (a) and an R₀ loop.
- `b0_R0.py <module> R0…`: the r8c C3 chain (λ₀ 0.95, R 6 FINAL config) at other R₀. It gives b0_A.
Run:
```
cd a219
python3 z2_219.py 200                            # full λ₀×R grid, ~6 min
LAMS="0.12 0.15 0.20" RS=7 python3 z2_219c.py 250 300 400
LAMS="0.12 0.15 0.20" RS="6.5 6.75" python3 z2_219c.py 200
python3 b0_R0.py agrp_r8c 200 250 300 400
python3 b0_R0.py r8c_trace 200 250 300 400
```
Outputs: `out200.txt`, `out200b.txt`, `outR0.txt`, `outb0.txt`.

## 1. Lever (b) first (it changes the landscape for (a)): C_T̃^w with the core trace constant. Status: **CLOSED (arb)** as constants (same class conditions as 212 §3)

### 1.1 Where the loss was
r8c's DtN-extension transfer gives C_T̃^w = √(C̄²·N_fac + errA) + B. At λ₀ = 0.15, R = 7 (212's inputs):
- N_fac = 1 + d₁ = 4.327;
- d₁ ≈ dQ = (DtN_H − √λ₀)·v(R)²/E, with DtN_H = R/4 − 1/R = 1.607 and v(R)² ≤ vR2·E;
- the old vR2 = (1 + ε_N/k_E)/√λ₀ = 2.640 uses **only the tail energy** (Q_out ≥ √λ₀ v(R)²) and throws the core energy away.

### 1.2 Lemma (core trace)
Setup:
- Q_w = Q_core + Q_out, with Q_core(v) = ∫₀^R v′² + (η²/16 − ¾)v² (odd v).
- Let μ_N be the lowest free-end core eigenvalue (r8c: μ_N = −0.0025, so ε_N = 0.0025). Fix δ > ε_N (used: δ = 2ε_N + 1e-6).
- Let u be the odd solution of −u″ + (η²/16 − ¾)u = −δu, i.e. `uu(η, ¾ − δ)`.

Claim: u > 0 on (0, R], and for every odd v on [0, R]
  Q_core(v) + δ‖v‖²_core ≥ d_c v(R)², with d_c = u′(R)/u(R).
Proof:
- Positivity. A zero x₀ ∈ (0, R] of u would give a Dirichlet eigenvalue ≤ −δ on [0, x₀]. That is ≥ the Dirichlet eigenvalue on [0, R], which is ≥ μ_N > −δ. Contradiction. (This is Sturm plus domain monotonicity. The 400-point sign scan in the script is only a consistency check.)
- Inequality. Write v = u·(v/u) and integrate by parts. This is the standard ground-state (Jacobi) identity; the minimiser of the left side at fixed v(R) is v = (v(R)/u(R))·u.

Consequence. The tail still gives Q_out ≥ √λ₀ v(R)², and Q_w ≤ E and ‖v‖² ≤ E/k_E. So
  **v(R)² ≤ (1 + δ/k_E)·E/(√λ₀ + d_c)**.
- This is used in dQ and in the θ bound (th ∝ v(R)).
- ‖φ_out‖ (po) keeps the old bound. That is conservative.
- d_c depends only on R: 0.530 (R 6), 0.863 (6.5), 1.299 (7), 1.715 (8). All are enclosed in arb.

### 1.3 Numbers (arb, `r8c_trace.py`; ‖T̃‖_w and g are unchanged from r8c)

| λ₀ | R | g (cert.) | vR2 old → new | d₁ old → new | C_T̃^w 212 → **219** | ε₀C_T̃ (R₀ 200) |
|---|---|---|---|---|---|---|
| 0.10 | 7 | 0.08643 | 3.260 → 0.657 | — → 1.008 | 5.348 (R6) → **2.871** | 0.445 |
| 0.15 | 6 | 0.14001 | 2.709 → 1.197 | 3.038 → 1.596 | 4.648 → **3.904** | 0.605 ✗ |
| 0.15 | 6.5 | 0.13916 | 2.642 → 0.837 | — → 1.130 | 4.196 → **3.125** | 0.485 |
| 0.15 | 7 | 0.13643 | 2.640 → 0.620 | 3.327 → 0.860 | 4.104 → **2.735** | 0.424 |
| 0.15 | 8 | 0.12784 | 2.639 → 0.497 | — → 0.758 | 4.263 → **2.548** | 0.395 |
| 0.20 | 7 | 0.18643 | 2.277 → 0.593 | — → 0.766 | 3.796 → **2.648** | 0.411 |
| 0.37 | 7 | 0.35642 | 1.664 → 0.537 | 1.706 → 0.578 | 3.222 → **2.477** | 0.384 |
| 0.95 (FINAL k₁ weight, R 6) | 6 | 0.92162 | — | — | 2.6816 → **2.5723** | 0.399 |

- The capped→poly transfer loss drops from ×2.15 to ×1.43 over the H-constant 1.908. The threshold ε₀C_T̃ < ½ now holds for **every λ₀ ≥ 0.05 at R ≥ 7**.
- The remaining loss is the √N_fac factor, with d₁ ≈ 0.86 at (0.15, 7). What is left is structural (DtN_H − √λ₀ against √λ₀ + d_c). Removing it needs the rank-one boundary-penalised agrp_phi Gram rerun (A_ROUND4 l.1199), which remains OPEN and optional.

### 1.4 Z2_par with (b) at R₀ = 200 (arb, exact Grönwall, source norm on [6, 57], M 4000)

| λ₀ | R | Γ | source norm | **Z2_par** |
|---|---|---|---|---|
| 0.05 | 7 | 37.08 | 532.7 | 2793 |
| 0.08 | 7 | 20.34 | 648.0 | 1864 |
| 0.10 | 7 | 15.63 | 739.3 | 1634 |
| 0.12 | 7 | 12.69 | 844.2 | 1515 |
| 0.15 | 7 | 9.902 | 1031.9 | 1445 |
| **0.15** | **6.5** | **9.708** | **1031.9** | **1417** |
| 0.15 | 6.75 | 9.792 | 1031.9 | 1429 |
| 0.20 | 7 | 7.246 | 1447.9 | 1484 |
| 0.25 | 7 | 5.714 | 2041.5 | 1650 |
| 0.30 | 7 | 4.744 | 2891.2 | 1940 |

- **Z2_par: 2656 → 1417** (λ₀ 0.15, R 6.5, ε₀C_T̃ 0.485). This reaches the ≈1.4e3 target without lever (a).
- Floor of this route: at ε₀C_T̃ → 0, Γ → 1.35/g, which gives 1314 (205's number). So at R₀ = 200 at most 7% remains in the C_T̃ direction.

## 2. Lever (a): separate short-time estimate. Status: **CLOSED (proof); gain after (b) = 0**

### 2.1 Lemma (two-phase weight switch)
Setup:
- Let w_a = w(λ_a, R) and w_b = w(λ_b, R) be r8c weights with the **same core R** and λ_b < λ_a.
- Define t₁ by ε₀e^{−t₁/2}C_T̃(λ_b) ≤ ½.
- Let y_a be the k-variable energy norm in w_a on [0, t₁] (admissible because ε₀C_T̃(λ_a) < ½), and y_b the one in w_b on [t₁, ∞).

Then
  y_b(t) ≤ e^{∫_{t₁}^t μ_b}·y_a(t₁) + ∫_{t₁}^t e^{∫_s^t μ_b}·‖S‖_{w_b} ds,  and sup_τ y_b ≤ max(sup_{[0,t₁]} y_a, the right side).
Proof:
- On |η| ≤ R both weights equal e^{η²/4}. Beyond R, m′ = η/4 − √(η²/16 − c) is increasing in c = λ + ¾. So w_b ≤ w_a pointwise and ‖·‖_{w_b} ≤ ‖·‖_{w_a}.
- The k-variable k = (I − εT̃)φ does not depend on the weight.
- Each phase is the 212 energy inequality in its own weight, valid because k ≤ 1 on that phase.
- Left-endpoint freezing gives the same comparison argument as 205 §1.2.
- The output is in the w_b norm, the weight used by 205/212.

### 2.2 Numbers
- Implemented as the multi-phase driver in `z2_219.py`.
- After (b), every λ₀ ≥ 0.05 is single-phase admissible at R ≥ 7, and the optimum (0.15, R 6.5) is admissible. So (a) is only exercised at R 6.5, λ₀ 0.12 (C_T̃ 3.257, ε₀C 0.505 ✗). There, with t₁ = 0.040, Z2_par = 1477, independent of λ_a ∈ {0.15, …, 0.37}, because the phase-1 window is 2 steps.
- **(a) gives no improvement over (b)'s optimum.** It would matter only if something forced R ≤ 6.5 with λ₀ ≤ 0.12.
- Against 212 as it stood (without (b)): (a) with λ_b = 0.15, R 7 (C 4.104) needs t₁ = 2 ln(2·0.155·4.104) = 0.482. The phase-1 source in w_{0.37} is 4.6× larger, but only for 0.48 time units. That estimate would give ≈1.5e3. It is superseded by (b) and not tabulated.

## 3. Lever (c): larger R₀. Status: **CLOSED (arb) for the group-A constants; interior cost OPEN (POD estimate only)**

### 3.1 How Z2_par depends on R₀
- The source norm scales as √R₀ and Z2_par = 2Γ·norm/√R₀, so R₀ enters Z2_par **only** through ε₀ = A/√R₀ in Γ (and through the ν/2R₀ commutator in g).
- The gain is therefore weak: Γ → 1.35/g is the floor.

### 3.2 Table (Z2_par with (b), best λ₀ = 0.15 in every case; R₀ = 200 uses R 6.5, the others R 7. b0_A from the r8c C3 chain at λ₀ 0.95, R 6)

| R₀ | ε₀ | g(0.15, R7) | Γ | **Z2_par (b)** | b0_A (orig r8c / with (b)) | Γ_g | Z2_00 | Y_max DtN b 260 | Y_max Neumann b 69 |
|---|---|---|---|---|---|---|---|---|---|
| 200 | 0.15505 | 0.13916 (R6.5) | 9.708 | **1417** | 18.642 / 18.543 | 3.970 | 2.470 | **6.68e-7** | 2.52e-6 |
| 250 | 0.13868 | 0.13911 | 9.364 | 1366 | 14.472 / 14.407 | 3.532 | 1.716 | 6.92e-7 | 2.61e-6 |
| 300 | 0.12660 | 0.14090 | 9.007 | 1314 | 12.416 / 12.368 | 3.207 | 1.345 | 7.19e-7 | 2.71e-6 |
| 400 | 0.10964 | 0.14314 | 8.558 | **1249** | 10.354 / 10.321 | 2.738 | 0.972 | **7.56e-7** | 2.85e-6 |

Y_max = 1/(4(Z2_par + 23)·b), times (1−Z1)²(1−η) under DtN and (1−Z1)² under Neumann. **b is held at 212's 260 / 69 (conservative).** b0_A falls 18.6 → 10.3 at R₀ = 400. If the NK b scales with b0_A, the requirement improves by up to 1.8× more; this is not claimed until the assembly reruns b.

### 3.3 Interior cost of R₀ > 200 (orbit on r ≤ R₀). Estimates only, **POD**
- Radial grid: log-radial (h = 0.0299 in ξ = ln r). N_r ∝ ln R₀, i.e. +4% (250), +8% (300), +13% (400).
- Angular grid: the wake half-width is √(νr), so N_θ ∝ √R₀. The factor is ×1.12 / 1.22 / 1.41, assuming the |m| cutoff is set by wake resolution.
- Newton cost is O(N_r N_θ log N_θ) per matvec. Per solve: ≈ ×1.2 (250), ×1.35 (300), ×1.6 (400).
- **Risk item (not a cost estimate):** the 24,14 residual is already dominated by the angular tail |m| > 48 (0.111) at R = 200. That tail grows with R₀ at fixed m-cut. So Y_int, K_tr and the ring→line factor (205: 14.16 ring) must all be recomputed. A gain of 13% in the Y requirement (200 → 400) is **smaller than** the plausible growth of Y_int at fixed resolution.
- Also, the R = 100 → 200 orbits moved St/Cd by 3–5%. R₀ = 400 needs a new orbit and cannot reuse the R = 200 one.
- POD command (pattern of the R = 200 run; grid points scaled as above):
  `OMP_NUM_THREADS=1 python3 scripts/gal/<orbit_driver> --R 400 --h 0.0299 --Ntheta <1.41×N_200> ...`
  The exact driver name and flags follow the R = 200 pod job. They are not available locally, so this is not executed.

## 4. Combined
| combination | Z2_par | Y requirement (DtN, b 260) | Y (Neumann, b 69) | status |
|---|---|---|---|---|
| 212 baseline | 2656 | 3.59e-7(1−Z1)²(1−η) | 1.35e-6(1−Z1)² | superseded |
| (b) | 1445 (R 7) / **1417** (R 6.5) | **6.68e-7**(1−Z1)²(1−η) | 2.52e-6(1−Z1)² | **CLOSED (arb)**, class-conditional as 212 |
| (a)+(b) | 1417 (no gain) | same | same | CLOSED (proof), inert |
| (b)+(c) R₀ 300 | 1314 | 7.19e-7 | 2.71e-6 | group-A arb CLOSED; interior POD |
| (b)+(c) R₀ 400 | 1249 | 7.56e-7 | 2.85e-6 | group-A arb CLOSED; interior POD |

**Final Y requirement (recommended: keep R₀ = 200, adopt (b)): Y_A = K_tr·Y_int ≤ 6.68e-7·(1−Z1)²(1−η)** under DtN (Z2 = 1440).
- Against C3's Y_int ≈ 3.3e-7, it passes iff (1−Z1)²(1−η)/K_tr ≥ 0.494, i.e. K_tr ≤ 2.02 at Z1 = η = 0.
- 212 needed ≥ 0.92 (K_tr ≤ 1.09). Status moves from **marginal-to-failing → passing with a 2× margin, conditional on K_tr ≲ 2**.
- With R₀ = 400 the threshold becomes 0.437 (K_tr ≤ 2.29). That is a small gain against a real interior cost and an unknown Y_int growth, so it is **not recommended**.
- Y_A itself (K_tr, Y_int on R = 200) remains **POD**.

Open items carried: the class condition (f₂ class = r8c odd/flux-free, 212 §3); the ∫S̃ routing (212 §2.1); the optional boundary-penalised agrp_phi rerun (last ~7%); the NK b rerun with the new C_T̃^w (b0_A 18.64 → 18.54: negligible); Y_A (POD).

## Summary
| item | status | key numbers |
|---|---|---|
| (b) core-trace C_T̃^w | **CLOSED (arb)** + lemma proved (Sturm + ground-state identity) | v(R)² ≤ (1+δ/k_E)E/(√λ₀ + d_c), d_c(R 7) = 1.299. C_T̃^w(0.15, R7) 4.104 → 2.735; (0.37) 3.222 → 2.477; FINAL k₁ weight 2.682 → 2.572. Z2_par 2656 → **1417** |
| (a) two-phase switch | **CLOSED (proof)**; gain 0 after (b) | same-R weights are monotone in λ; only needed at R ≤ 6.5, λ₀ ≤ 0.12 (1477) |
| (c) R₀ 250/300/400 | group-A constants **CLOSED (arb)**; interior **POD** | Z2_par 1366/1314/1249; b0_A 14.47/12.42/10.35 (200: 18.64); interior ≈ ×1.2/1.35/1.6 per solve plus unknown Y_int growth (angular tail) |
| Final | Y **POD** | Y ≤ **6.68e-7**(1−Z1)²(1−η) (DtN), 2.52e-6(1−Z1)² (Neumann); C3 passes iff K_tr ≲ 2.0 |

## Referee 218/219/220/221 (item 219)
- Trace lemma (§1.2): ground-state identity ∫v′² + (V+δ)v² = ∫u²((v/u)′)² + [v²u′/u]₀^R, boundary at 0 vanishes (u, v odd, v²/u → 0) CHECKED. Positivity: a zero x₀ makes u an odd Dirichlet eigenfunction on [0,x₀] with eigenvalue −δ ≥ λ_D(0,R) ≥ μ_N > −δ, contradiction CHECKED. Consequence (√λ₀ + d_c)v(R)² ≤ E + δ‖v‖² ≤ (1+δ/k_E)E CHECKED (uses only Q_core+Q_out ≤ E, the tail bound and ‖v‖² ≤ E/k_E, all from r8c). μ_N in code is the grid point below the first sign change of u′(R;s) (arb), hence a rigorous lower bound; hv[0] > 0 excludes eigenvalues below the grid start by Sturm oscillation. Independent float d_c at δ = 0.005: 0.863 (6.5), 1.299 (7), 1.715 (8) MATCH; R 6 gives 0.176 at δ = 0.005 vs doc 0.530 — consistent only because ε_N is recomputed per R (R 6 has a different μ_N); doc text "μ_N = −0.0025" should say "at R ≥ 6.5". Verdict: **ACCEPTED (proof + arb)**.
- C_T̃ 2.735, Z2_par 1417: not rerun (6 min); formula chain unchanged from 212 except vR2. Y: 1/(4·1440·260) = 6.68e-7, 1/(4·1440·69) = 2.52e-6 CHECKED. **ACCEPTED (arb, class-conditional as 212).**
- Short-time lemma: w_b ≤ w_a (m′ increasing in c) CHECKED; gluing correct. **ACCEPTED, inert.**
- R₀ table: group-A arithmetic consistent (Z2_par ∝ Γ only). Interior-cost argument is heuristic; recommendation to stay at R₀ = 200 is sound. Note b held at 212's 260 — if 218's ×4.7 on b0_A materialises, Y_max shrinks accordingly and the "2× margin" is gone. **Flag: 219's headline is not independent of 218.**
