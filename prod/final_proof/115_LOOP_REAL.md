# 115 — The core-side loop Π_c recomputed with a core inverse that carries the base flow

2026-09-28, round v22/v23. Answers REFEREE "108–112", must-fix (2): "rerun Π_c with a Ū-carrying core proxy; apply K_Y".
Inputs: ROUND_V22_CONTEXT; 112 (Lemmas 112-C/Ψ/P/W/Y/L, `rc_ring.py`); 108 (Thm 1-D₂, Dirichlet at R₂ legitimate); 111 (ū₁-transport exterior reference, marcher); 105; `scripts/R2_choice.json` (agent X9 / 121: **R₁ = 20, R₂ = 10⁴**).
Owned: this file and `scripts/lr_*.py` with their logs/json. **Nothing else edited; 02 not edited.**
Labels: PROVED / IND (float, indicative) / OPEN. Every number below is IND.

## 0. Verdict

1. **At the chosen layout (R₁, R₂) = (20, 10⁴), Π_c is no longer < 1 at low k.**

   | k | 112 (proxy C, no K_Y) | + K_Y (Lemma 112-Y) | + base flow (this doc, route B) | w\* |
   |---|---|---|---|---|
   | 1 | 0.153 | 1.27 | **4.1** | none |
   | 2 | 0.115 | 0.95 | **1.10** | none |
   | 4 | 0.096 | 0.80 | **0.88** | 0.0024 |
   | 16 | 0.082 | 0.68 | **0.69** | 0.017 |

   At R₂ = 10³, every k fails, at both R₁ = 20 and R₁ = 30 (Π_c from 7 to 1.4e5). R₁ = 30 is worse than R₁ = 20 everywhere.
2. **K_Y alone breaks k = 1.** This is the proxy result, before any base flow. 112's tables left out two things that must be applied together: the extension constant K_Y = 4.4, and the shift of the data radius ρ_b → ρ_b e^{ℓ′}, which doubles a (0.74 → 1.38). With both, k = 1 fails and k = 2 is marginal.
3. **The base flow matters only through the near core, but there it is large at k = 1.**
   - On 1 ≤ r ≤ 40, the linearisation about the steady Re = 65 flow has an eigenvalue at distance 0.036–0.054 from iΩ̄. This is the shedding pair.
   - As a result ‖C_true‖/‖C_prox‖ = 17.8, and the effective-source amplification is M_near = 110 at R_D = 40 (85 at R_D = 20).
   - At k ≥ 2 the base flow costs only M_near = 6.6 (k=2), 4.5 (k=4) and 2.6 (k=16). The wake channel is neutral: κ_T = 0.996–1.027.
4. **The binding term is not transport.** At R₂ = 10⁴ every k is set by the Leray-potential ψ-term plus pressure, times K_Y. The base flow enters as the near-core source (M_near + 1)·a(r ≤ R_D).
5. **Deflating the shedding mode does not help (coarse grid).** The Riesz projector of the near-resonant mode is ill-conditioned, so the 1-mode deflated norms are 30–4000× larger (§2.3). The k = 1 core therefore cannot be treated per harmonic by removing the mode. It has to go through the bordered (Ω, phase) inverse about the true periodic orbit, which couples k = 0, 1, 2.
6. **Minimal missing inputs:**
   - (i) the k = 1 core inverse as the bordered Floquet inverse, measured in the loop norm;
   - (ii) a sharper K_Y, which is now the dominant factor at k ≥ 2 and is crude (triangle inequality plus sup-Poincaré);
   - (iii) a reduction of the ψ/pressure floor: the multipole gap on the ψ-term, 112 R4.
   - Without (ii) or (iii), k = 2 fails (1.10) and k = 4, 16 close only with w < 0.0024 and w < 0.017.

## 1. What is computed, and why this decomposition

Notation is as in 112: X = E_{e→c}, Y = E_{c→e}, Π_c = ‖XY‖_{Y_c→Y_c} ≤ a·[(b_S1 + cw_S1) + t(b_loc + cw_loc)], with t = w/(1−w) (Lemma 112-L). The layout is 112's "equal" layout: rings, gaps and the middle band are each L/5, with L = ln(R₂/R₁).

**Why not one FD solve on 1 ≤ r ≤ R₂.** A resolved per-harmonic FD solve on 1 ≤ r ≤ 10⁴ needs Δr ≲ 1.4/k along the wake and an angular step ≲ √(ν/r). That is ≳ 10⁷ unknowns at k = 1 and more at higher k, far beyond the 5-minute budget. So the core inverse is split exactly:

  C_true f = C_prox(f − B u),  u = C_true f,  B := L(Ū) − L(e₁) = ((Ū−e₁)·∇) + (·∇)Ū,

where C_prox is 112's whole-plane Oseen inverse about e₁. B has two regions of support, handled by two separate computations:

- **Near core, 1 ≤ r ≤ R_D (the body, recirculation, shear layers).** B is O(1)–O(7) here. `lr_near.py` solves the per-harmonic linearisation about the **steady Re = 65 proxy base flow** (`ke_base65.npz`, the same ψ–ω log-polar FD as `ke_resolvent.py`/`ke2_rho1.py`). It uses Thom closures, ψ = ψ_r = 0 at r = 1, and Dirichlet ψ = ψ_r = 0 at r = R_D, which is legitimate by 108 Thm 1-D₂ and §2.2. It returns
  - M_near := ‖f ↦ P_D(f − Bu)‖_{L²_σ(D)→L²(D)}, via Lanczos on the composed operator;
  - ‖C_true‖, ‖C_prox‖ on the same grid, and the nearest pencil singularity.
- **Far wake, R_D < r (deficit d = A x^{−1/2}).** Here B is dominated by (ū₁−1)∂₁, and 111 showed that it is non-perturbative about e₁. `lr_wake.py` uses 111's marcher with the **ū₁-transport reference plus the full remaining B** (ū₂∂₂ + (·∇)Ū, included explicitly). It measures κ_T, the ratio of the transfer-matrix norms (true/proxy) from x₀ = ρ_b to x ∈ S₁. This multiplies the transported (G) part a_G of a.
- **Exterior side.** This uses 111's reference L_ref = ikΩ̄ + ū₁∂₁ − νΔ, so the wake remnant is B_w = ū₂∂₂ + (·∇)Ū. `lr_ring.py` recomputes cw_S1 with c_g = |ū₂| in place of |Ū−e₁|.
  - b_S1 (S₁ → S₂) is unchanged. Its transport channel runs **upstream of the body**, where ū₁ − 1 = O(F/(2πr)) ≤ 0.011 for r ≥ 20, so the ū₁ reference changes it by < 2%. The downstream half of S₁ does not return except by pressure and diffusion.

### 1.1 Assembly (Lemma 115-A) [PROVED as algebra; inputs IND]
**Statement.** Let a_Y(ρ) be 112's core→S₁ constant for data supported in r ≤ ρ, with the Lemma 112-Y shift ρ_b → ρ_b e^{ℓ′}. Split it as a_Y = a_G + a_P, where a_G is the transported Oseen part of the kernel and a_P is the Leray-potential part plus pressure. Let a(r ≤ R_D) be the same constant for data in the disk r ≤ R_D. Then

  a_true ≤ K_Y·[κ_T a_G + a_P + (M_near + 1)·a(r ≤ R_D)]   (route B),

and the cruder route A is a_true ≤ K_Y·M_near·(κ_T a_G + a_P).

*Proof.*
1. By the splitting, u₁ = C_prox f − C_prox(Bu).
2. The near part of Bu is supported in r ≤ R_D, and ‖P_D Bu‖ ≤ ‖P_D(f − Bu)‖ + ‖f‖ ≤ (M_near + 1)‖f‖.
3. The commutator on S₁ is linear, and the Lemma 112-C/Ψ/P bounds apply to each piece.
4. For the far-wake part of B, C_prox is replaced on the transported channel by the ū₁ reference with B included; its effect on a_G is the factor κ_T.
5. K_Y multiplies everything by Lemma 112-Y. ∎

The caveats (data in R_D < r ≤ ρ_b feeding the near core; the wall single layer) are in the self-referee.

a(r ≤ R_D) is a Hilbert–Schmidt bound in the source variable, taken on a fine ring grid (48 × 4096) that resolves the wake:

  a(r ≤ R_D) ≤ |D|^{1/2} sup_{y∈D}‖c_u|E| + c_g|∇E|‖_{L²(S₁)} + sup(rc_ψ)P_ℓ|D|^{1/2} sup_y‖E‖_{L²(S₁)} + (1.5/ℓ)P_ℓ(R_D/ρ_c′).

The pressure term is Lemma 112-P(iii) with ρ_b replaced by R_D. rc_ring's Schur quadrature returns 0 for a disk this small (the angular cells are larger than the disk), which is why a separate routine is used.

## 2. Near core: the base-flow inverse (`lr_near.py`)

### 2.1 Results
Ω̄ = 0.436271, ν = 2/65. The input norm is L²_σ, with f = ∇^⊥χ and ‖f‖ = ‖Dχ‖.

| R_D, grid (h_ξ, N_θ) | k | ‖C_true‖ | ‖C_prox‖ | κ_C | **M_near** | nearest pencil singularity μ (growth = −Re μ) | dist to ikΩ̄ |
|---|---|---|---|---|---|---|---|
| 40, (.06, 96) | 1 | 517 | 104 | 4.96 | 94 | −0.036 + 0.403i | 0.049 |
| 40, (.03, 192) | 1 | 973 | 54.8 | **17.8** | **110** | −0.0095 + 0.402i (also −0.050 + 0.476i) | 0.036 |
| 20, (.02, 256) | 1 | 205 | 25.2 | 8.1 | **85** | +0.030 + 0.392i, −0.076 + 0.468i | 0.054 |
| 40, (.03, 192) | 2 | 32.7 | 31.9 | 1.02 | **6.6** | (−0.105 + 0.814i) | 0.12 |
| 20, (.02, 256) | 2 | 19.2 | 18.8 | 1.02 | 6.0 | (−0.246 + 0.846i) | 0.25 |
| 40, (.03, 192) | 4 | 9.45 | 9.15 | 1.03 | **4.5** | — | — |
| 10, (.02, 384) | 16 | 0.81 | 0.69 | 1.19 | **2.6** | — | — |

### 2.2 Reading
- **k = 1 is near-resonant.** The shedding pair of the steady Re = 65 flow sits at |μ − iΩ̄| ≈ 0.04–0.05 (108's `ke2_mode.log`: 0.0064 + 0.410i on R = 30). ‖C_true‖ is 8–18× the proxy, and the effective source is amplified 85–110×.
  - This is not a proxy artefact in the direction that matters. The true time-mean flow is **more** resonant: its eigenvalue is ≈ iω_shed, marginal (the mean-flow-stability picture). In the periodic problem this is the phase/time-translation direction, removed only by the Ω-bordering.
- **k ≥ 2 is benign for the inverse (κ_C ≈ 1.0–1.2) but not for the source.** M_near = 2.6–6.6 comes from u·∇ω̄ (sup|ω̄_wall| = 7.6) and (Ū−e₁)·∇ω near the body. The effective whole-plane source is larger than f even when ‖C‖ is not.
- **The second "unstable" singularity** (−0.05…−0.25 + 0.47…0.98i) moves with R_D and grid. It is most likely an outer-boundary artefact: Dirichlet at R_D with a potential-slip base flow, and a cell Péclet number of 13–39 at r = R_D. The shedding pair (Im ≈ 0.39–0.40) is stable under refinement. M_near(k = 1) is 94 / 110 / 85 across three grids, so its order is robust. Its exact value is not.

### 2.3 Deflation (coarse grid, `lr_near_R40_coarse_defl.log`)
Removing the nearest mode by its Riesz projector P = x wᴴ/(wᴴx) gives:

| k | ‖C(I−P)‖ | M_near | versus raw |
|---|---|---|---|
| 1 | 3.4e4 | 6.5e3 | raw 517, 94 |
| 2 | 2.1e4 | 1.1e3 | — |
| 4 | 1.8e5 | 3.5e4 | — |

The projector's norm is ~10²–10⁴ (wᴴx ≈ 0), the familiar non-normality of global wake modes. **A per-harmonic "remove the mode" core is therefore worse, not better.** The k = 1 block has to be the bordered inverse of the periodic linearisation, measured in the loop norm. That is (i) of §0.

## 3. Far wake: transport factor κ_T (`lr_wake.py`, `lr_wake_20_1000.log`)
Set-up: R₁ = 20, R₂ = 10³, x₀ = ρ_b = 209, S₁ = [457, 10³], ny = 161, exact transfer-matrix 2-norms, 30 samples in S₁.

| k | proxy transmission sup_{S₁} | true (ū₁ ref + B) | κ_T (range over x) |
|---|---|---|---|
| 1 | 0.228 | 0.234 | 1.026 (0.96–1.03) |
| 2 | 2.78e-3 | 2.77e-3 | 0.996 (0.96–1.00) |
| 4 | 6.24e-11 | 6.41e-11 | 1.027 (1.01–1.03) |

- **κ_T ≈ 1.** The operator norm picks data profiles outside the thin base wake, where ū₁ ≈ 1. Inside the wake, the phase shear and the deficit neither help nor hurt at the norm level.
- At R₂ = 10⁴ the transported part is irrelevant anyway: a_G ≤ 1e-2 at k = 1 and ≤ 1e-14 at k ≥ 2, against a_P = 1.38 (`lr_ring.log`). There κ_T = 1 is used; the k = 16 marcher run was stopped for the same reason.
- **The referee's worry is justified, but only for the near core.** Oseen-about-e₁ is unfaithful in the far wake as an *operator splitting* (111, ρ_A ≈ 3.5). Once the wake transport is in the reference, it does not change a. What changes a is the near-core source.

## 4. Ring constants re-split (`lr_ring.py`, `lr_ring.log/json`)
Equal layout.
- a is 112's constant. a_Y (with its split a_G / a_P) is the same constant with data out to ρ_b e^{ℓ′}.
- K_Y = 2 + (1.5/ℓ′)P_{ℓ′}, with ℓ′ = g₁/2.
- cw_S1 is given with the old reference and with 111's.

| k | (R₁, R₂) | a | a_Y (a_G / a_P) | K_Y | a(r≤40) | a(r≤10) | b_S1 | cw_S1 old → 111 |
|---|---|---|---|---|---|---|---|---|
| 1 | (20, 1e3) | 30.1 | 53.9 (51 / 2.7) | 5.83 | 11.2 | 2.32 | 15.2 | 7.04 → 3.45 |
| 1 | (20, 1e4) | 0.736 | 1.38 (0.009 / 1.38) | 4.41 | 0.028 | 0.0070 | 0.161 | 0.047 → 0.046 |
| 2 | (20, 1e4) | 0.736 | 1.38 | 4.41 | 0.028 | 0.0070 | 0.133 | 0.023 |
| 4 | (20, 1e4) | 0.736 | 1.38 | 4.41 | 0.028 | 0.0070 | 0.119 | 0.012 |
| 16 | (20, 1e4) | 0.736 | 1.38 | 4.41 | 0.028 | 0.0070 | 0.109 | 0.003 |
| 1–16 | (30, 1e4) | 0.83 | 1.54 | 4.58 | 0.028 | 0.0069 | 0.12–0.16 | ≤ 0.04 |

- **a_Y ≈ 1.9·a at R₂ = 10⁴.** The shift moves the data edge closer to S₁: the pressure gap ratio goes from ρ_b/ρ_c′ = 0.29 to 0.53, and the ψ-term grows with it.
- 111's reference halves cw_S1 at R₂ = 10³, k ≤ 2. It changes nothing at 10⁴.
- a(r ≤ 40) = 0.028 at R₂ = 10⁴ is k-independent: 0.017 is pressure (40/ρ_c′) and the rest is the ψ-term. So the near-core source costs (M_near + 1)·0.028: 3.1 at k = 1 and 0.21 at k = 2.

## 5. The loop (`lr_loop.py` → `lr_loop.log/json`)

| k | R₁ | R₂ | Π_112 | K_Y | Π_KY (proxy + K_Y) | M_near | κ_T | Π_A (crude) | a_B | **Π_B** | w\* (Π_B(w) < 1) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 20 | 1e3 | 671 | 5.83 | 5.9e3 | 110 | 1.026 | 6.6e5 | 7.6e3 | **1.4e5** | — |
| 1 | 20 | 1e4 | 0.153 | 4.41 | 1.27 | 110 | 1 | 140 | 19.9 | **4.13** | — |
| 1 | 30 | 1e4 | 0.164 | 4.58 | 1.39 | 110 | 1 | 154 | 21.1 | **4.18** | — |
| 2 | 20 | 1e3 | 1.03 | 5.83 | 12.5 | 6.6 | 0.996 | 83 | 35 | **19.3** | — |
| 2 | 20 | 1e4 | 0.115 | 4.41 | 0.95 | 6.6 | 1 | 6.3 | 7.03 | **1.10** | — |
| 2 | 30 | 1e4 | 0.132 | 4.58 | 1.12 | 6.6 | 1 | 7.4 | 8.0 | **1.27** | — |
| 4 | 20 | 1e3 | 0.745 | 5.83 | 7.2 | 4.5 | 1.027 | 32 | 24.4 | **11.3** | — |
| 4 | 20 | 1e4 | 0.096 | 4.41 | 0.80 | 4.5 | 1 | 3.6 | 6.76 | **0.884** | 0.0024 |
| 4 | 30 | 1e4 | 0.116 | 4.58 | 0.98 | 4.5 | 1 | 4.4 | 7.73 | **1.08** | — |
| 16 | 20 | 1e3 | 0.653 | 5.83 | 6.3 | 2.6 | 1 | 16 | 17 | **6.9** | — |
| 16 | 20 | 1e4 | 0.082 | 4.41 | 0.68 | 2.6 | 1 | 1.75 | 6.19 | **0.691** | 0.017 |
| 16 | 30 | 1e4 | 0.104 | 4.58 | 0.88 | 2.6 | 1 | 2.3 | 7.16 | **0.894** | 0.0050 |

(R₁ = 30, R₂ = 10³ rows: all > 10; see the log.)

**Where the budget goes at (20, 10⁴):** Π_B = a_B·S, with S = b_S1 + cw_S1 = 0.21 (k = 1) to 0.11 (k = 16), and a_B = K_Y(a_Y + (M+1)a(r≤40)).

| k | a_Y | (M+1)·a(≤40) | a_B = K_Y × (a_Y + near-core term) | Π_B | reading |
|---|---|---|---|---|---|
| 1 | 1.38 | 3.1 | 4.41 × 4.5 = 19.9 | 4.1 | fails ×4 because of the near-resonance |
| 2 | 1.38 | 0.21 | 4.41 × 1.59 = 7.0 | 1.10 | fails by 10%; K_Y × floor is the culprit |
| 4 | 1.38 | 0.15 | — | 0.88 | closes only if w < 0.0024 |
| 16 | 1.38 | 0.04 (a(≤10)) | — | 0.69 | closes if w < 0.017 |

For k = 4 and 16, the w* are 60× smaller than 112's w* (0.15 / 0.30), because b_loc + cw_loc ≈ 7 / 2.9 multiplies t.

**Higher-order parametrix.** A_m (Lemma 112-L) needs Π_c < 1. It cannot rescue k = 1 or k = 2 at any order m.

## 6. Status table

| item | status | evidence |
|---|---|---|
| Exact splitting C_true = C_prox(I − BC_true), near/far decomposition; assembly bound (route B) | **CLOSED (PROVED as algebra)** | Lemma 115-A |
| K_Y and data-radius shift applied to Π_c (112 R3 debt) | **CLOSED (IND values)**: Π_KY = 1.27 / 0.95 / 0.80 / 0.68 at (20, 1e4) | §4, `lr_ring.log` |
| Near-core inverse with the Re = 65 steady base flow, Dirichlet at R_D | **DONE (IND)**: M_near = 110 / 6.6 / 4.5 / 2.6; k = 1 near-resonant (dist 0.04–0.05) | §2, `lr_near_*.log` |
| Far-wake transport with 111's ū₁ reference and full B | **DONE (IND)**: κ_T = 0.996–1.027; irrelevant at R₂ = 1e4 | §3, `lr_wake_20_1000.log` |
| Exterior remnant cw_S1 with the 111 reference | **DONE (IND)**: halved at 1e3, unchanged at 1e4 | §4 |
| Π_c < 1, k = 1 | **FAILS (IND)**: 4.1 at (20, 1e4), 1.4e5 at 1e3 | §5 |
| Π_c < 1, k = 2 | **FAILS, marginally (IND)**: 1.10 | §5 |
| Π_c < 1, k = 4, 16 at (20, 1e4) | **REDUCED (IND)**: 0.88 / 0.69; needs w < 0.0024 / 0.017 | §5 |
| R₂ = 1e3 (any R₁ ∈ {20, 30}, any k) | **FAILS** | §5 |
| Per-harmonic removal of the shedding mode | **REJECTED**: projector ill-conditioned (×30–4000, coarse) | §2.3 |
| k = 1 core as a bordered Floquet inverse in the loop norm | **OPEN — minimal missing input (i)** | §0 |
| Sharper K_Y; multipole gap on the ψ-term (112 R4) | **OPEN — needed for k = 2 and to make w\* usable at k = 4, 16** | §5 |

## 7. Self-referee

- **R1 (base flow = steady proxy, not the orbit's mean).**
  - The steady Re = 65 flow has a longer recirculation (≈ 8.3) than the mean flow, and an unstable shedding pair.
  - The time-mean flow is marginal at ≈ iω_shed, so at k = 1 it would be more resonant, not less.
  - The actual linearisation (about the periodic orbit, with harmonic coupling) was not computed. §0 (i) is exactly that.
  - At k ≥ 2 the steady-vs-mean difference enters M_near through ω̄ near the wall. I expect O(1) changes, not ×10.
- **R2 (M_near is an upper-bound route).**
  - Route B bounds ‖P_D Bu‖ by (M_near + 1)‖f‖ and then applies the worst-case disk constant a(r ≤ R_D). Cancellations between f and Bu are discarded, but f − Bu is exactly what route A measures, and route A is worse.
  - The dominant piece of a(r ≤ 40) is the pressure first-multipole ratio R_D/ρ_c′. The true far-field of Bu at k = 1 is a dipole-type field of the shedding mode; its amplitude is what M_near measures.
- **R3 (data in R_D < r ≤ ρ_b).** M_near was computed for data supported in r ≤ R_D. Data in 40 < r ≤ 830 upstream of the body is advected into the near core and is amplified there as well. Not included, so this bias is unfavourable to closure and the k = 1 conclusion only strengthens.
- **R4 (wall).** The splitting uses whole-plane C_prox. The wall single layer (the traction source) is not part of Bu, and it was not added. Its far field is a force dipole of size |drag response|; at k = 1 it is again resonant. Unfavourable bias for closure; not quantified.
- **R5 (FD resolution).**
  - The cell Péclet number at r = R_D is 13–39. The outer region is under-resolved, and the secondary "unstable" singularity is likely spurious.
  - M_near(k=1) varies 94 / 110 / 85 over three grids and two R_D. M_near(k=2) varies 6.9 / 6.6 / 6.0.
  - k = 16 uses R_D = 10: the wake decays in O(1) at νk²Ω̄² ≈ 1.5, and h_ξ = 0.02 gives ≈ 4.5 points per wavelength at r = 10, which is marginal. ‖C‖ is within 19% of the proxy.
- **R6 (κ_T).**
  - The marcher is one-way, without pressure (111 R2/R3), and uses the Oseen wake, not x̄.
  - κ_T is a ratio of norms, not the norm of a composition. It multiplies only a_G, and a_G is negligible at R₂ = 10⁴. So no conclusion at 10⁴ depends on it.
- **R7 (unchanged from 112, not rechecked).** 106's damped-Leray kernel proxy; the drag/lift plug-ins; Schur-test looseness (112 R1). The ψ-term floor (112 R4) is the obvious lever: a multipole gap factor on λψ∇^⊥χ would cut a_Y by up to e^{−ℓ_gap} ≈ 0.3, which would make k = 2 and k = 4 comfortable. It would not rescue k = 1 (M_near).
- **R8 (coordination).** `R2_choice.json` (121/X9) fixes R₁ = 20, R₂ = 10⁴. It cites "112: Π_c < 1 at k = 1, 2 only for R₂ = 1e4" as its reason. **That justification no longer holds at k = 1, 2** (this doc). R₂ = 10⁴ remains the best of the grid, but it does not close the loop by itself.
- **R9 (reproducibility).** Runs on 2 shared cores:
  - `python3 lr_ring.py` (≈ 9 min loaded, ≈ 2 min idle);
  - `python3 lr_near.py 40 0.03 192 1 2` (≈ 5 min per k);
  - `LR_NOEIG=1 python3 lr_near.py 40 0.03 192 4`;
  - `LR_NOEIG=1 python3 lr_near.py 10 0.02 384 16`;
  - `python3 lr_near.py 20 0.02 256 1 2`;
  - `python3 lr_wake.py 20 1000 161 1 2 4` (≈ 3–4 min per k);
  - `python3 lr_loop.py` (< 1 s; it parses the lr_near logs);
  - the coarse deflation run: `LR_DEFL=1 python3 lr_near.py 40 0.06 96 1 2 4`.
