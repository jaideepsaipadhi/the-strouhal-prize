# 235. Group A: the quadratic Z-effect of the f_σ column (𝒩(f_σ,·), 𝒩(f_σ,f_σ), the μ_quad column) → Z2, Y

Parameters as 212/219/227: Re 65, ν = 2/65, D = 1.3635, R₀ = 200, ε₀ = 0.1550518, c_φ = √(R₀ν) = 2.48069, a(η) = (1+νη²/2)^{−1/2}, f₂ weight η^{3+4λ₀} with λ₀ = 0.15, R = 6.5 (219 optimum), Z2_par = 1417, Z2 = Z2_par + 23 = 1440, b = 260 (DtN).
Script: scratchpad `a235/z2sig.py` (mpmath, 30 digits, adaptive quad, ~3 s; OMP_NUM_THREADS=1). Run: `cd a235; python3 z2sig.py`.
Rigour level: I₂ is closed form (exact); J_a and all tail norms are mpmath quadrature of smooth integrands on [6, 57] → **IND** (not arb). The check "source norm 1031.83" reproduces 205/219's arb upper Riemann sum 1031.9 to 1e-4.
t := D_τ-type ratio sup|f_τ|/a per unit X-ball (a τ-derivative row on the solution; not in X). Same t as 227 §4 in spirit, not in the same norm.

## 0. What is being bounded (and in which units)
- Z2_par (200 §1, 205, 219) = 2Γ·R₀^{−1/2}·‖S‖_{w,[6,57]}, where S = 2c_φa² bounds |M[f_c]f_c| over the **unit X-ball** (rows sup W|u|, sup W|ω| ⇒ |f| ≤ a, |φ| = |f′| ≤ c_φa, lateral |g| := √x|v| ≤ a). The core |η| < 6 is in the "+23" (Z2_00 + Z2_def).
- Every number below is **per unit X-ball** (‖v‖ = 1), obtained from the X envelopes directly. So 227's normalisation problem (sups per ‖q‖_e vs k₁ per D̂; referee 227) **does not arise here**: no ‖q‖_e or D̂ appears.
- f_σ = μG + r_σ (227 §1.1), with 2√πμ = 𝓑(τ) − 𝓑(τ₀), 𝓑 = 2ε∫G(f₁+f₂) + 𝒩. So f_σ depends on the unknown linearly (μ_lin) and quadratically (μ_quad = Δ𝒩/2√π).

## 1. Accounting: two conventions. Status: **CLOSED (structure)**
- **(T) total-field rows** (what 200 §1 / A_ROUND4 R12 actually use: the X rows are norms of the *total* k = 0 exterior perturbation). Then f_σ is an **output of A**, not a separate input of D²F. The bilinear pieces f_σ×f_σ, f_σ×f₀, f_σ×k₁, f_σ×f₂ are already inside Z2_par's envelope S, **provided** the total field (f_σ included) lies in X. The only new Z2 item is A's action on the *mass part* of the source: the μ_quad column (§3) and its k₁ image. Its cost moves elsewhere: the inverse must deliver the X rows for the f_σ column (b0, not Z2; §4).
- **(C) componentwise** (robust version; what the task lists): f_σ[v] is bounded by its own column constants in terms of ‖v‖ and added to a rest-ball f₀ + k₁ + f₂ with the X envelope. This is an upper bound for (T) as well, and is what a referee can check without settling (T)'s membership question.
- In both envelopes f₀, k₁, f₂ share **one** X ball, so "f_σ×f₀", "f_σ×k₁", "f_σ×f₂" are **not separable** in the envelope bound. They are reported as one cross term f_σ×rest. Splitting them would need component envelopes that the chain does not have.

## 2. The f_σ column in X-envelope units. Status: constants **CLOSED (IND)**; lateral part **new finding**; X-row membership **OPEN**

| quantity | bound (per ‖v‖) | value |
|---|---|---|
| J_a = ∫G a dη | quad | 3.49374 (vs 2√π = 3.54491) |
| m := sup_τ\|μ_lin\| | ≤ 2ε₀J_a/√π (f₁(τ₀) = 0 not used; envelope constant 1 for f₁+f₂) | **0.61125** |
| m′ := sup\|μ′_lin\| | ≤ ε₀J_a(2t+1)/2√π (𝓑′ = 2ε∫Gf_τ − ε∫Gf) | 0.4584 (t 1), 0.9169 (2.5), 2.751 (8.5), 9.658 (31.1) |
| sup\|G′\|/a | at η ≈ 1.41 | 0.43553 |
| streamwise \|f_σ\|/a | ≤ m·G/a ≤ m | 0.611 |
| vorticity \|φ_σ\|/(c_φa) | ≤ m·0.43553/c_φ | 0.107 |
| **lateral** ℓ := √x\|v_σ\| | ≤ √x·½\|Ψ′(x)\| = √(πν)x^{−1/2}\|μ′\| ≤ **0.021985 m′** | 1.008e-2·(2t+1)/3 |

- Lateral velocity (new, not in 227). Continuity gives v_σ = −∂ₓ∫₀^y u_σ, and Ψ′ = F′ exactly (Ψ − F = c_σ is constant). F = 2√(πν)μ(τ(x)) ⇒ F′ = 2√(πν)μ′/x. For |y| ≫ √(νx), v_σ → −F′/2: it is **constant in η, not Gaussian**. It is the only piece of f_σ that reaches the tail η ∈ [6, 57], and it dominates everything below.
- Within the wake the bound |v_σ| ≤ ½|Ψ′(x)|(1 + δ_v) assumes no overshoot of the partial mass ∂ₓ∫₀^yΦ; δ_v is **OPEN** (expected O(ν/x)).
- **X-row membership of f_σ: OPEN (sharpened).** As defined in 227 (u_σ = ∫σΦ with scalar Φ, v_σ from continuity), v_σ does **not** decay as |y| → ∞ at fixed x, so sup W|v_σ| = ∞ (W ~ |y|). The column needs a potential (line-source) completion ∇ϕ, Δϕ = −Ψ′δ_axis, which restores the ~1/r decay. With it, W|v| ≲ √(πν)|μ′|·O(1) (scale-invariant line-source integral; constant not computed). This is 227's "off-sector W|u_σ| OPEN" row, but it is **not negligible**, contrary to 227's expectation: the lateral part is O(√ν|μ′|) in W-units at every angle.

## 3. Quadratic Z-effect. Status: tail cross terms **CLOSED (IND)** given t; μ_quad column **REDUCED** (pressure-transport piece OPEN, t-row); core **REDUCED (scaling)**

### 3.1 Bilinear pieces (convention C), tail η ∈ [6, 57], mapped exactly like Z2_par
Source pieces (both slot orders, same bookkeeping as S = 2c_φa² for rest×rest):
- f_σ×rest: 2[|φ_r||g_σ| + |f_σ||φ_r| + |φ_σ||g_r| + |f_r||φ_σ|] ≤ 2[c_φa·ℓ + m G c_φa + 2m|G′|a]
- f_σ×f_σ: 2[m G·m|G′| + m|G′|·ℓ]
ΔZ2 = Z2_par·‖piece‖_{w,[6,57]}/1031.83.

| t | m′ | ℓ | ‖σ×rest‖ | **ΔZ2 σ×rest** (f_σ×f₀ + f_σ×k₁ + f_σ×f₂) | ‖σ×σ‖ | **ΔZ2 σ×σ** |
|---|---|---|---|---|---|---|
| 1 | 0.4584 | 1.008e-2 | 46.55 | **63.9** | 5.0e-5 | 6.9e-5 |
| 2.5 | 0.9169 | 2.016e-2 | 93.10 | 127.8 | 1.0e-4 | 1.4e-4 |
| 8.5 | 2.751 | 6.047e-2 | 279.3 | 383.5 | 3.0e-4 | 4.1e-4 |
| 31.1 | 9.658 | 0.2123 | 980.6 | 1346.7 | 1.1e-3 | 1.4e-3 |

Split at t = 1: lateral φ_r·g_σ **63.92**; f_σ·φ_r 4.3e-3; φ_σ·(g_r, f_r) 1.1e-2.
- The Gaussian parts of f_σ (μG, μG′) contribute ≤ 0.02 in total: G(6) = 1.2e-4 kills them on the tail.
- **Everything is the lateral advection v_σ∂_y u_rest**, and it is linear in t through m′ = ε₀J_a(2t+1)/2√π. Formula: **ΔZ2_σ×rest = 63.92·(2t+1)/3**.
- f_σ×f_σ is negligible (≤ 1.5e-3 at every t).

### 3.2 Core |η| < 6 (convention C)
- f_σ ≤ κ·(envelope) with κ = max(m, 0.107, ℓ/a) = 0.611 for t ≤ 8.5 (1.516 at t = 31.1).
- Scaling the core bilinear constant 23 (Z2_00 + Z2_def, A_ROUND4 l.1493) by the enlarged ball gives ΔZ2_core ≤ ((1+κ)² − 1)·23 = **36.7** (122.6 at t = 31.1).
- **REDUCED**: this is a ball-scaling bound, not a recomputation of Z2_00 with f_σ. That rerun is `lipk0_consts`-type, cheap, but not done.

### 3.3 The μ_quad column (both conventions: A's mass routing of D²F)
𝒩 from the integrated x-momentum: ∫u + ∫(u² + p_q) − ν∂ₓ∫u = const, with ∫p_q dy = −∫v² dy + ∂ₓ∫yuv dy (y-momentum, Lamb form, u even / v odd). In η-units ν^{−1/2}∫u²dy = e^{−τ/2}∫f²dη.
- u²+v² part: |𝒩| ≤ R₀^{−1/2}·2I₂, with I₂ = ∫a² = π√(2/ν) = 25.3283 (exact) ⇒ **|𝒩| ≤ 3.582**, |μ_quad| ≤ 2|𝒩|_∞/2√π = **2.021**.
- Pressure transport √ν e^{−τ}∂_τ∫ηfg: under the envelope ∫|η|a² diverges logarithmically. With the cut |η| ≤ 57 it gives ≈ 0.45t (planning). **OPEN** (needs off-wake decay better than the X envelope, or the potential completion of §2).
- μ′_quad ≤ 2R₀^{−1/2}I₂(1+4t)/2√π: 5.05 / 11.1 / 35.4 / 126.7 at t = 1 / 2.5 / 8.5 / 31.1.

| t | column in X rows: stream \|μ_q\| / vort / lateral ℓ_q/a(57) | k₁ forcing ε₀(‖T₀G‖μ′_q + ‖G²‖μ_q) (H) | k₁ image ×Γ_win/(1−defect) (227 §4 defects) | **ΔZ2_μq** (col + k₁, C_{H→X} = 1) |
|---|---|---|---|---|
| 1 | 2.021 / 0.355 / 0.793 | 2.663 | 6.94 (defect 0.295) | **9.0** |
| 2.5 | 2.021 / 0.355 / 1.745 | 5.322 | 15.1 (0.353) | 17.1 |
| 8.5 | 2.021 / 0.355 / 5.552 | 15.95 | 106.5 (0.725) | 112.1 |
| 31.1 | 2.021 / 0.355 / 19.89 | 56.0 | — (Neumann fails, 227) | undefined |

- Column norm = max of the three rows.
- The k₁ image uses Γ_win 1.8364 (IND), 227's defects (γ 2, δ_p 2.51, ‖q‖_e = 1: **optimistic per referee 227**), and an H → X-row conversion C_{H→X} = 1 (**planning; OPEN**).
- Status **REDUCED**: I₂ exact, the rest IND/planning.

## 4. Resulting Z2 and Y requirement (Y ≤ (1−Z1)²(1−η)/(4·Z2·260); 219: 6.68e-7 at Z2 1440)

| t | convention | ΔZ2 | Z2 | **Y_max (DtN)** | factor vs 6.68e-7 | K_tr bound (C3 Y_int 3.3e-7, Z1 = η = 0) |
|---|---|---|---|---|---|---|
| 1 | T (μ_q only) | 9.0 | 1449 | **6.64e-7**·(1−Z1)²(1−η) | 0.994 | 2.01 |
| 1 | C (all) | 109.6 | 1550 | **6.21e-7** | 0.929 | 1.88 |
| 2.5 | T | 17.1 | 1457 | 6.60e-7 | 0.988 | 2.00 |
| 2.5 | C | 181.7 | 1622 | 5.93e-7 | 0.888 | 1.79 |
| 8.5 | T | 112.1 | 1552 | 6.20e-7 | 0.928 | 1.87 |
| 8.5 | C | 532.3 | 1972 | 4.88e-7 | 0.730 | 1.47 |
| 31.1 | C | ≥ 1489 (tail + core + col, no k₁) | ≥ 2929 | ≤ 3.28e-7 | ≤ 0.49 | ≤ 0.99; and Neumann already fails (227) |

- Neumann glue (b 69) scales by the same factors: 2.52e-6 → 2.50e-6 (T, t 1) / 2.34e-6 (C, t 1).
- **Reading.**
  - At the planning t ≲ 2.5 the f_σ quadratic effect costs **1–11%** of the Y budget. C3's 3.3e-7 still passes with K_tr ≲ 1.8–2.0.
  - It scales linearly in t (lateral velocity ∝ μ′ ∝ f_τ). At the IND t ≈ 31 it would halve the budget, but that regime is already dead through 227's Neumann failure.
  - So f_σ does **not** become the binding item.
- (T) vs (C): if the X rows are the total-field rows (as 200 §1 states), the σ×rest cost 63.9(2t+1)/3 is **not** a Z2 addition. It reappears as the requirement that f_σ's column be in X (§2 membership, OPEN), i.e. in b0. (C) is the safe number to carry until that is settled.

## Summary
| item | status | key numbers |
|---|---|---|
| structure (T vs C) | CLOSED | under (T) only the μ_quad column is new in Z2; the σ×(f₀,k₁,f₂) terms share one X ball and are not separable |
| f_σ column constants (per unit X ball) | CLOSED (IND) | m = sup\|μ_lin\| ≤ 0.611; m′ ≤ ε₀J_a(2t+1)/2√π = 0.1528(2t+1); lateral √x\|v_σ\| ≤ 0.021985 m′ (**non-Gaussian, dominant**) |
| X-row membership of f_σ | **OPEN (sharpened)** | v_σ → −F′/2 at large \|y\|: sup W\|v_σ\| = ∞ without a potential completion; 227's "negligible off-sector" is withdrawn |
| σ×rest (f₀, k₁, f₂), tail | CLOSED (IND) given t | ΔZ2 = 63.92(2t+1)/3: 63.9 / 127.8 / 383.5 at t = 1 / 2.5 / 8.5 |
| σ×σ | CLOSED (IND) | ≤ 1.5e-3 (negligible) |
| core (C) | REDUCED (ball scaling) | ≤ 36.7 (t ≤ 8.5) |
| μ_quad column + k₁ image | REDUCED (pressure transport OPEN; C_{H→X}, defects planning) | \|𝒩\| ≤ 3.582, \|μ_q\| ≤ 2.021 (exact I₂ = π√(2/ν)); ΔZ2 9.0 / 17.1 / 112 at t = 1 / 2.5 / 8.5 |
| Z2, Y (DtN) | REDUCED | t = 1: Z2 1449 (T) / 1550 (C); Y ≤ **6.64e-7 / 6.21e-7**·(1−Z1)²(1−η) (was 6.68e-7). t = 2.5: 6.60e-7 / 5.93e-7. K_tr ≲ 1.8–2.0 |
Remaining: the row t (τ-derivative of the solution envelope; POD, same family as δ_p/D_τ); δ_v; the potential completion and its W-constant; the pressure-transport piece of 𝒩; C_{H→X}; arb re-enclosure of J_a and the tail norms (smooth integrands; `z2sig.py` → flint is mechanical).

## Referee 234/235/236/237 (on 235)
Rerun `z2sig.py`: every number reproduces (lateral 63.924 at t = 1; |𝒩| ≤ 3.5820; |μ_q| ≤ 2.0209; core 36.71).
- **(T) vs (C): ACCEPTED.** Under (T), f_σ is an output of A. The σ×rest cost moves to b0/X-membership and is not added to Z2. (C) is the correct number to carry until membership is proved. Do not quote the (T) Y-budget (6.64e-7) as the operative one.
- **Lateral velocity: CONFIRMED.** ∫₀^y u_σ → F/2 for |y| ≫ √(νx), so v_σ → −F′/2. It is constant in y, and W|v_σ| = ∞ without completion. √(πν)/√R₀ = 0.021985 ✓. The potential completion is **necessary, not optional**. Note that its near-axis field is still ≈ F′/2 for |y| ≲ x. So the W-constant is O(1)·√ν|μ′| and scale-invariant, as claimed; it is not small. It must be computed before the (C) tail row can be called a bound. ΔZ2 σ×rest is therefore **REDUCED**, not CLOSED (IND): it uses ℓ/a on [6, 57] only, and the tail beyond 57 and the completion constant are missing.
- **ΔZ2 values:** correct arithmetic. They are linear in t, and "not binding" holds only for t ≲ 8.5. Here t = sup|f_τ|/a is a different norm from 237's δ_τ^q. No IND value of this t is given; 234's F₀τ = 0.74 suggests t = O(1). Please state which row supplies t.
- μ_quad: the pressure-transport piece is still OPEN, and it is log-divergent under the envelope. The planning 0.45t is not a bound.
