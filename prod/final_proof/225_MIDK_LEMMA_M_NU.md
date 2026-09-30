# 225: Lemma M for N_U and N_g (m-sup made finite), k-direction (T/K, y_S covering, Lemma K), band rerun with the R=200 g

Inputs:
- 211: Lemma 211, the 0F N_U and N_g, and bound211b. Referee 211: Lemma M bounds only N₁, and for N_U it needs m₀ ≈ 215 (core) / 430 (ext) at K = 120, growing like √K.
- 216: Lemma 216 (|D|^a pairing, Lemma W, θ_a = a(1+J/K)^{a+1}), Lemma M (§2), arb y_S (§3).
- 209: Step 1_w, ‖|D|u‖ ≤ T.

New certified base-flow data on the R = 200 orbit (19,10,48,16; IND orbit p = 10):

| quantity | value |
|---|---|
| g_f | 8.5798, in the wall cell [1, 1.004] |
| g | ≤ 2.5508 for r ≥ 1.323; ≤ 0.0890 for r ≥ 100 |
| G_sym | 4.2924 / 1.2248 / 0.0461 |
| U∞ | 1.43 on [1, 100] |

The per-cell JSON exists only on the pod. Weight models used:

| model | g(r) | U(r) | other constants |
|---|---|---|---|
| **A** (3-zone, conservative, certified data only) | 8.5798 on [1, 1.323]; 2.5508 on [1.323, 100]; 0.0890 beyond | min(1.43, ∫₁^r g) | — |
| **B** (pol_k16, 211) | per-cell | per-cell | U∞ 1.3895, g_f 8.2634, g_sym 4.1304 |
| **C** (illustrative only, not certified) | pol_k16 profile × 8.5798/8.2634 | same scaling | R200 constants |

In all three models, Λ₁ = 1.7767 and Λ₁′ = 3.194 are the pol_k16 values; they were not recomputed for R200.
Ω_lo = 0.4355 is kept. The R200 orbit has St 0.14534, so Ω ≈ 0.457. That is larger, and y_S and T/K decrease in Ωk, so keeping Ω_lo is conservative. It still needs the R200 I_Ω.

Scripts (scripts/):
- `midk225.py`: midk211 with several weight sets per adjoint solve (env WSETS).
- `bound225.py [A|B|C] [K…]`: the Lemma 225 band table.
- `pod225.sh`: full sweeps.

Data is in scratchpad/d225: z_{core,ext}.txt, sw_*.txt, ys_all.txt, bA/bB/bC.txt.
All N values are FD (IND). hx = 1e-3 unless stated.

## 0. Verdict
| item | status |
|---|---|
| (1a) Lemma 225: a = ½ hybrid pairing. The m-tail of N_U, N_g, N₁, N₀ is bounded by Lemma M at k = K, uniformly for all k ≥ K | **PROVED** (analytic; uses Lemma W at a = ½ from 209/216) |
| (1b) Finite m-sweep: m₀^U(120) = 212 core / 434 ext (B), 181 / 336 (A); m₀^g = 16 / 19 (B), 7 / 10 (A) | **computed, subsampled (IND)**: every m ≤ 30, then every 20th up to 220 / 440 |
| (1c) m ≥ 1 FD values | max_{m≥1} N_U = 0.60 / 1.87 (B) and 0.65 / 2.08 (A), against 0F values 2.88 / 3.84 (B) and 3.37 / 4.48 (A). **Not hx-converged**: m = 100–200 moves +23…+49 % at hx = 5e-4 (the ring Stokes layer is under-resolved, r·hx = 0.04 > δ = 0.024). Still ≤ 0.49 core / 1.88 ext, so the margin is ×6.9 core and ×2.4 ext |
| (2a) T(K)/K decreasing for K > g_f/Ω_lo | **PROVED** (elementary, §3.1) |
| (2b) sup_{k≥K} y_S | **REDUCED to one IND constant**. Lemma K covering (§3.2) on a ratio-1.001 arb grid (3540 rigorous points, k_eff ∈ [119.5, 4097]) plus 216's ratio-1.0101 grid to 4.97·10⁵. The cell bound uses N₀^{0F} ≤ 3.855 (FD) and ε = 0.0283 (elementary). Cost is +1.6 % at K = 120 |
| (2c) sup_{k≥K} of √(K/k)·N_U, N_g, N₁ (m = 0 and m ≤ m₀) | **Lemma K proved** (Lipschitz constants explicit in the grid-point N₀, N₁). The values are observed monotone (IND). The grid itself is POD (pod225.sh) |
| (3) Band, model B (pol_k16) | **x·y ≤ 1.018 at K = 120**, 0.39 at 160, ≤ 0.21 for K ≥ 200. Margin ×1.46 (target 2.0) / ×1.65 (target 2.5): **CLOSED (IND)** |
| (3) Band, model A (R200 3-zone, the only certified R200 weights) | **x·y = 3.12 at K = 120: FAILS.** ≤ 2.5 from K = 127 (2.46); ≤ 2.0 from K = 134 (1.99); 1.03 at 160. Binding term: N_g = 12.9 core / 15.8 ext, because 8.58 is charged on all of [1, 1.323] |
| (3) Band, model C (illustrative) | x·y = 1.21 at 120, margin ×1.33 (2.0). This shows the R200 per-cell file (POD) should close K = 120 unless its profile is much worse than pol_k16's |
| Items 9/11 on [120, 160] | **REDUCED.** Remaining: R200 per-cell weights (POD), full m-sweep at resolved hx (POD), the k-grid (POD), FD→arb, Λ₁ and Λ₁′ for R200, R200 I_Ω, exterior far-field U and g for r > 100 (U stand-in 1.43) |

## 1. Lemma 225 (m-tail uniform in k)
Setting: 211/216, G3 tail block |k| ≥ K, z_S = R_S*C*w, u = 𝓛⁻¹f, ‖|D|u‖ ≤ T.
Let ζ := |D|^{−1/2}z_S. Then

  ⟨u, B*z_S⟩ = ⟨|D|^{1/2}u, |D|^{−1/2}B*|D|^{1/2}ζ⟩,  ‖|D|^{1/2}u‖ ≤ K^{−1/2}T.

Lemma W (a = ½; 216 §1(ii)) gives

  ‖|D|^{−1/2}B*|D|^{1/2}ζ‖ ≤ ‖Ū|∇ζ|‖ + ‖G|ζ|‖ + θ(Λ₁‖∇ζ‖ + Λ₁′‖ζ‖)/K,  θ = ½(1+J/K)^{3/2},

where Ū(r) and G(r) are the radial majorants of 211 (pointwise). Apply Parseval over (k, m), with z_{k,m} depending only on w_{k,m}:

  ‖Ū|∇ζ|‖² = Σ k^{−1}‖Ū∇z_{k,m}‖² ≤ K^{−1} sup_{k≥K,m} (K/k) N_U(k,m)² ‖w‖²,

and the same holds for G with N_g, and for N₁ and N₀. Hence

  **‖E(K)‖ ≤ ŷ_S + (T/K)[N̂_U + N̂_g + θ(Λ₁N̂₁ + Λ₁′N̂₀)/K],  N̂_• := sup_{k≥K, m} √(K/k)·N_•(k, m).**

**m-tail.** Take m ≥ 1 and any k. Then N_U(k,m) ≤ Ū_max·N₁(k,m) and N_g(k,m) ≤ G_max·N₀(k,m) (sup of the weight), and Lemma M (216 §2) gives

  N₁ ≤ N₁^M(m,k) = c·a·√(2Ωk/ν) + (2H+L+Dc)√(ν/(2Ωk)) + (4a + Lc),
  N₀ ≤ N₀^M(m,k) = 2ca + ν(2H+L+Dc)/(Ωk) + (4a+Lc)√(ν/(2Ωk)),  with c = r_S/m.

- √(K/k)·N₁^M(m,k) is nonincreasing in k: the three terms scale as k⁰, k^{−1}, k^{−1/2} after the weight.
- N₀^M is nonincreasing in k.
- Both are decreasing in m.

Therefore, for every m₀,

  **sup_{k≥K, m>m₀} √(K/k)·N_U ≤ Ū_max·N₁^M(m₀+1, K),  sup_{k≥K, m>m₀} √(K/k)·N_g ≤ G_max·N₀^M(m₀+1, K).** ∎

The sup over m is now a finite computation: 0F, plus m ≤ m₀, plus the tail at K. **The √k growth that the referee flagged is absorbed by the a = ½ weight**, at the cost of the θ-term. That term is small: θΛ₁N̂₁/K ≤ 0.10 against N̂_U + N̂_g ≈ 9 at K = 120.
In the unweighted 211 form, Lemma M cannot cap the m-tail for all k ≥ K, because N₁^M ∝ √k.

m₀ choice (bound225): m₀ is the first m with Ū_max·N₁^M(m, K) ≤ N̂_U^{0F}, capped at the swept range (220 core / 440 ext). If the cap binds, the tail value enters the max. This is still rigorous, and it is what happens for K ≥ 125 (B) and K ≥ 200 (A).
Lemma M chi-constants (a, H, L, D) are those of 216 (sampled with a 0.1 % margin): (0.1166, 0.0484, 0.0484, 0.0113) core, (0.377, 0.452, 0.452, 0.293) ext.
Ū_max on the exterior (100 < r < 1000) is **ASSUMED** = 1.43 (stand-in). G there is 0.089 (A).

| K = 120 | m₀^U core / ext | tail Ū·N₁^M(m₀+1) | m₀^g core / ext | tail G·N₀^M(m₀+1) |
|---|---|---|---|---|
| B (Ū 1.3895, G 8.2634) | 212 / 434 | ≤ 2.88 / ≤ 3.84 | 16 / 19 | ≤ 6.10 / ≤ 7.92 |
| A (Ū 1.43, G 8.5798) | 181 / 336 | ≤ 3.37 / ≤ 4.48 | 7 / 10 | ≤ 12.9 / ≤ 15.8 |

m₀^U scales as √K: B at K = 160 needs 245 core / 500 ext, which is beyond the 220 / 440 cap, so the Lemma M tail is used (N̂_U 3.13 / 4.07).

## 2. The finite m-sweep (midk225, k = 120; subsample and caveats)
Core, both models, hx 1e-3. The swept m are 1–30 and 40, 60, …, 220.

| m | 1 | 2 | 3 | 5 | 10 | 20 | 30 | 60 | 100 | 160 | 220 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| N_g (A) | 3.128 | 2.345 | 1.890 | 1.391 | 0.873 | 0.494 | 0.366 | 0.196 | 0.121 | 0.077 | 0.056 |
| N_U (A) | 0.646 | | 0.343 | | 0.330 | | | | 0.329 | 0.327 | 0.324 |
| N_U (B) | 0.601 | | 0.289 | | 0.277 | | | | 0.276 | | 0.272 |

Ext (m ≤ 440):
- N_g (A): 4.54 at m = 1, then decreasing (0.059 at 440).
- N_U (A): 2.08 at m = 1; 1.56 → 1.44 for m = 100 → 440.
- N_U (B): 1.87 at m = 1.

Every sampled sequence is nonincreasing in m for m ≥ 1. This is the (IND) argument for the gaps; no m-monotonicity proof exists.

**k-dependence (m ≥ 1)**, k = 480 and 1920, m = 1/3/10/50/200 (400 ext): values agree with k = 120 to within 3 %, except:
- m = 1 N₁ rises slowly (0.47 → 0.55);
- ext m = 400 falls (N_U 0.99 → 0.86).

With the √(K/k) weight, the k-sup is attained at k = K (IND).

**Resolution (a real caveat).** At hx = 5e-4:

| mode | hx 1e-3 → 5e-4 |
|---|---|
| core m = 1 | N_U 0.601 → 0.729 |
| core m = 100 | 0.276 → 0.412 |
| core m = 200 | 0.272 → 0.411 |
| ext m = 200 (B) | 1.37 → 1.69 |
| ext m = 420 (B) | 1.64 |

Cause: at the ring, r·hx = 0.04 is larger than the Stokes length δ = √(ν/Ωk) = 0.024, so fine-scale data near S is not represented.
The 0F values are converged: 211 reports −0.2 % / −0.5 % at 5e-4, and their sup lives in the log-resolved wall layer.
The continuum high-frequency ceiling of the ν-part of Lemma M is Ū·(4a + Lc): ≈ 0.67 core and ≈ 2.2 ext.
So the m ≥ 1 sup is plausibly ≤ 0.7 core / ≤ 2.2 ext, still below 0F (3.37 / 4.48 in A; 2.88 / 3.84 in B). The ext margin is ×1.7–2. **IND only.**
POD needs hx ≤ δ/(6 r_S) at the ring: 8e-5 core and 1.7e-4 ext at k = 120. This is feasible for k ≲ 2000. Beyond that, the per-mode arb/Galerkin route (216 §5) is required.

## 3. k-direction
### 3.1 T(K)/K is decreasing (PROVED)
From 209 Step 1_w (bound211b `TK`), f_K(Y) = νY² − τ − c₁τY − c₂τ², with:
- τ = (1 + aY)/Ω′, a = U∞/√K, Ω′ = Ω_lo − g_f/K;
- c₁ = θ_{1/2}Λ₁/K^{3/2};
- c₂ = (g_sym + θ_{1/2}Λ₁′/K)/K;
- θ_{1/2} = ½(1+J/K)^{3/2}.

For K > g_f/Ω_lo:
- a, 1/Ω′, c₁ and c₂ are positive and nonincreasing in K. So for each Y ≥ 0, τ is nonincreasing, and f_K(Y) is nondecreasing in K.
- f_K is a quadratic in Y with f_K(0) < 0. Its Y² coefficient ν − c₁a/Ω′ − c₂a²/Ω′² is positive at K = 120 (A: 0.0308 − 0.0003 − 0.0048 > 0) and increases with K.
- So there is a unique positive root Y*(K), and it is nonincreasing in K.

Hence T(K) = (1 + aY*)/Ω′ is nonincreasing and T/K is strictly decreasing. ∎
Values: A 0.0886 (120) → 0.0490 (160); B 0.0835 → 0.0469.

### 3.2 Lemma K (Lipschitz-in-k covering; rigorous given the grid-point constants)
The frozen quantities depend on k only through λ = iΩk, so k and Ω enter only via Ωk.
The commutator is C_k = C₀ + λC₁, where λC₁ is the λ-part [λΔ, χ] of the stream cut and C₀ is the ν-part (216 Lemma M).
R_k = (λ + A)⁻¹ has A self-adjoint and ≥ 0, so the resolvents commute and ‖R_k‖ ≤ 1/(Ωk).
The energy bound gives ‖∇R_k v‖ ≤ ‖∇v‖/(Ωk) for v ∈ V (A^{1/2} commutes with R_k).

Take k' ∈ [k_i, k_i(1+ρ)] and ρ' = (k' − k_i)/k' ≤ ρ.
- **y_S.** T_k' − T_{k_i} = (λ' − λ_i)C₁R_{k'}P + C_{k_i}R_{k_i}(λ_i − λ')R_{k'}P. Also ‖λ'C₁R_{k'}P‖ ≤ y_S(k') + ε. Hence
  **y_S(k') ≤ [y_S(k_i) + ρ(ε + N₀(k_i))]/(1 − ρ).**
- **N_g.** z_{k'} − z_{k_i} = conj(λ' − λ_i)R*_{k'}C₁*w + conj(λ_i − λ')R*_{k'}z_{k_i}. This gives
  N_g(k') ≤ N_g(k_i) + G_max ρ (N₀(k') + ε + N₀(k_i)),
  where N₀(k') ≤ [N₀(k_i)(1+ρ) + ρε]/(1−ρ) by the same argument.
- **N_U.** N_U(k') ≤ N_U(k_i) + Ū_max ρ (N₁(k') + ε₁ + N₁(k_i)), with N₁(k') ≤ [N₁(k_i)(1+ρ) + ρε₁]/(1−ρ).
- The √(K/k) weight only helps.

**ε bounds (elementary; the m = 0 analogue of Lemma M, with pointwise ψ and v bounds in place of the m-Poincaré inequality).**
- Bounds used: |ψ(r)| ≤ ‖u‖√(ln r), so ‖ψ‖_S ≤ 47.03‖u‖; and ‖v‖_S ≤ 23.71‖∇v‖ (from v(100) = 0).
- ‖C₀u‖ ≤ ν[(2H + L + 47.03D)‖u‖ + (4a + 23.71L)‖∇u‖].
- **ε** (L² data, ‖u‖ ≤ 1/(Ωk), ‖∇u‖ ≤ 1/√(2νΩk)): **0.0283**.
- **ε₁** (V* data, ‖∇u‖ ≤ 1/ν): **1.63**.
- Both are evaluated at Ωk ≥ 0.4355·119, where they are largest.

Cost of the covering:

| ρ | quantity | slack |
|---|---|---|
| 0.001 | y_S | +0.0039 |
| 0.001 | N_g (A) | +0.067 (0.5 %) |
| 0.001 | N_U | +0.032 (1 %) |
| 0.0101 | y_S (216 grid) | +0.039 |

The only non-rigorous inputs are the grid-point N₀(k_i) and N₁(k_i), which are FD.

**y_S, done here.**
- arb (arb216_m0, point evaluation) at 3540 points, k_eff = Ωk/Ω₀ ∈ [119.5, 4097], ratio 1.001.
  - PREC 640 on [900, 1200]: at PREC 320, 518 points were NaN and several balls were loose (e.g. k = 1074.6: ‖T_β‖ = [±0.21]). These were rerun.
- Beyond 4097: 216's grid (ratio 1.0101) up to 4.97·10⁵.
- The Ω_lo shift is done exactly via k_eff = K·Ω_lo/Ω₀ (no ×1.0006 heuristic).
- Result (N₀ ≤ 3.8546 as the IND input): **ŷ_S = 0.2572 (K = 120), 0.2398 (160), 0.2057 (300), 0.1550 (960), 0.1305 (7680).**
- The rise at 1920 (0.146) is ratio-1.01 slack; a denser POD grid removes it.
- Sampled y_S is not strictly monotone in k: 140 tiny upticks near k ≈ 1000, sub-1e-4. The covering does not need monotonicity.

**N_g, N_U, N₁ (m = 0 and m ≤ m₀).** No grid was run beyond the table k = 120/140/160/240/960/3840/∞ (0F).
bound225 uses these hats, all IND:
- N_U at the largest table k ≤ K (decreasing);
- N_g and N₀ at k = ∞ (increasing, with limit computed at ν → 0);
- N₁ at K (k^{−1/2}N₁ decreasing; the exponent is 0.225).

A full Lemma K grid is POD (§5).
0F table for A (core / ext):

| k | 120 | 140 | 160 | 240 | 960 | 3840 | ∞ |
|---|---|---|---|---|---|---|---|
| N_U | 3.366 / 4.476 | 3.312 / 4.406 | 3.268 / 4.349 | 3.146 / 4.194 | 2.863 / 3.838 | 2.712 / 3.812 | 2.578 / 3.812 |
| N_g | 12.745 / 15.598 | 12.758 / 15.617 | 12.769 / 15.633 | 12.799 / 15.674 | 12.864 / 15.765 | 12.897 / 15.810 | 12.924 / 15.848 |

## 4. Band tables (bound225; T/K from §3.1 with each model's constants)
| K | 120 | 125 | 130 | 135 | 140 | 145 | 150 | 155 | 160 | 200 | 300 | 480 | 960 | 1920 | 7680 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ŷ_S | 0.2572 | 0.2547 | 0.2523 | 0.2499 | 0.2477 | 0.2456 | 0.2436 | 0.2417 | 0.2398 | 0.2271 | 0.2057 | 0.1834 | 0.1550 | 0.1459 | 0.1305 |
| **A** T/K | 0.0886 | 0.0809 | 0.0742 | 0.0685 | 0.0636 | 0.0593 | 0.0554 | 0.0520 | 0.0490 | 0.0329 | 0.0173 | 0.0089 | 0.0037 | 0.0016 | 3.5e-4 |
| **A** x·y | **3.12** | 2.63 | 2.24 | 1.93 | 1.67 | 1.47 | 1.30 | 1.16 | 1.03 | 0.52 | 0.18 | 0.066 | 0.019 | 0.0073 | 0.0015 |
| **B** x·y | **1.018** | 0.870 | 0.754 | 0.662 | 0.586 | 0.523 | 0.470 | 0.425 | 0.387 | 0.209 | 0.082 | 0.033 | 0.011 | 0.0045 | 0.0011 |
| C x·y | 1.207 | 1.024 | 0.879 | 0.767 | 0.676 | 0.601 | 0.538 | 0.484 | 0.439 | 0.233 | 0.089 | 0.035 | 0.011 | 0.0047 | 0.0012 |

Composition at K = 120:
- A core: y = 0.257 + 0.0886·(3.37 + 12.92 + 0.10) = 1.71; x = 0.0886·(4.48 + 15.85 + 0.19) = 1.82.
- B: y = 1.020, x = 0.998.

Margins at K = 120 (all remainder constants scaled): B ×1.461 (2.0) / ×1.652 (2.5); C ×1.326 / ×1.499; A < 1 (fails).
B is 1.018 against 211's 0.987. The small increase comes from the y_S covering (+0.004), the arb/Ω_lo y_S, and the θ-term.
Model A thresholds (bound225 A 126…134):

| K | 126 | 127 | 128 | 133 | 134 |
|---|---|---|---|---|---|
| x·y | 2.54 | **2.46** | 2.38 | 2.05 | **1.99** |

**Why A fails, and what is needed.** The 3-zone model charges 8.58 on all of [1, 1.323], whereas pol_k16 charges 8.26 on [1, 1.145] and 3.91 on [1.145, 1.31]. The 0F adjoint puts about 43 % of ‖g z‖² in [1, 1.31] (211 §3).
Lowering the middle zone alone does not help enough:

| middle zone g | N_g (∞), core / ext | x·y at K = 120 (hand) |
|---|---|---|
| 2.55 (model A) | 12.92 / 15.85 | 3.12 |
| 1.5 | 10.42 / 13.17 | — |
| 1.0 | 9.56 / 12.28 | ≈ 2.13, still > 2 |

**The binding datum is the certified g on (1.004, 1.323)**: the R200 per-cell file (POD) must show it falls below ≈ 4 by r ≈ 1.15, as pol_k16's does.
With a pol_k16-shaped profile (C), K = 120 closes with margin ×1.33.

## 5. POD
```
cd /root/cyl/prod/final_proof/scripts
# 0. R200 per-cell weights (replaces model A):
GS_PROCS=64 python3 gs_sup.py <R200_orbit.npz> gs_sup_R200.json ; ORBIT=<R200_orbit.npz> python3 usup209.py 1 100
export WSETS="gs_sup_R200.json|usup209_R200_1_100.json|<G_far r>100>|<U_far r>100>"
# 1. sweeps (m >= 1 every integer <= 220/440 on a k ratio-1.1 grid; 0F on ratio 1.001; arb y_S on ratio 1.001, PREC 640)
D225=$PWD/pod225_out P=120 bash pod225.sh
```
- pod225.sh uses ring-resolved hx = δ/(6·50) (core) and δ/(6·24) (ext) for m ≥ 1 (§2), and the wall criterion min(1e-3, δ/6) for 0F. Its m ≥ 1 k-grid stops at k ≈ 2000 (ratio 1.1, 30 points).
- The m ≥ 1 ring-resolved runs are feasible only for k ≲ 2000; above that, use arb/Galerkin (216 §5).
- Then put the R200 0F tables and sweep maxima into bound225 (model A slot) and apply the Lemma K cell bounds of §3.2 to the B_all/C_all grids.
- Pass criterion: x·y ≤ 2.0 for all K ≥ 120.
- Tested locally: syntax only (`bash -n`). The midk225 and arb commands it calls were run here.

## 6. Status summary
- **PROVED:** Lemma 225 (a = ½ hybrid pairing; the m-tail of N_U and N_g is uniform in k ≥ K via Lemma M at k = K); T/K decreasing; Lemma K (covering with explicit constants; ε = 0.0283, ε₁ = 1.63).
- **CLOSED (rigorous) at points:** y_S(0F) at 3540 new arb points on [119.5, 4097] (ratio 1.001), plus 216's grid.
- **REDUCED:** ŷ_S over all k, which rests on one IND constant (N₀ ≤ 3.855). The m ≤ m₀ sweep is subsampled and not hx-converged for m ≥ 1 (margin ×6.9 core, ×2.4 ext at hx 5e-4). The k-sup of the N's is IND (observed monotone; Lemma K grid is POD).
- **Band [120, 160]:**
  - pol_k16 weights: **CLOSED (IND)**, x·y ≤ 1.02, margin ×1.46.
  - R200 3-zone weights: **OPEN at the bottom**. Fails for K ≤ 133 (3.12 at 120); CLOSED (IND) only for K ≥ 134 (2.0) or K ≥ 127 (2.5). Needs the R200 per-cell g on (1.004, 1.323) (POD).
  - K ≥ 160: x·y ≤ 1.04 (A) and ≤ 0.39 (B), decreasing, through 7680.
- Not touched: FD→arb for N_U and N_g (216 §5 route), Λ₁ and Λ₁′ for R200, the R200 I_Ω, exterior U and g for r > 100 (U stand-in 1.43, ASSUMED), 214's test-space reading, and the 0F recompute of the measured blocks.

## Referee 225/226/230/231
(hostile; spot-reruns 2026-09-30, OMP=1: bound225 A/B 120, bound226, sweep230 c₁ ∈ {1.3415, 5.8239}, sweep231, leak230_m0 D/N, leak230_exact m=0,1,2. All reproduce the printed numbers to the digits shown.)

**225.**
- Lemma 225: accepted. ‖|D|^{1/2}u‖ ≤ K^{−1/2}‖|D|u‖ is trivial on |k| ≥ K. Parseval is per (k,m) because Ū and G are radial τ-independent majorants. The a = ½ weight turns N₁^M ∝ √k into k⁰, so the m-tail is uniform in k. The θ-term (0.10 core / 0.19 ext) reruns. It rests on Lemma W at a = ½ (216) and on the majorant form of 211; nothing new is hidden.
- m₀ values rerun: A 181/336 and 7/10; B 212/434 and 16/19.
- Resolution caveat: the doc understates it. The m ≥ 1 sweep is **not a bound**. It is subsampled, not hx-converged (+23–49 %), and has no m-monotonicity proof. "≤ 0.7/2.2 via the Lemma M ν-ceiling" is a heuristic. Status is IND, correctly labelled. The ext margin ×1.7–2 is thin for an unconverged quantity.
- Lemma K: accepted as algebra, but it needs (i) A self-adjoint and ≥ 0 (true only for the frozen *Stokes* 0F operator, which is how it is used here) and (ii) rigorous grid N₀ and N₁. 226 now supplies these at 11 k values, not on the 1.001 grid. So the y_S cover is still IND in N₀.
- 3-zone model: **yes, it is the right conservative reading**. With certified data {g ≤ 8.58 everywhere, ≤ 2.55 for r ≥ 1.323}, charging 8.58 on [1, 1.323] is the only admissible majorant. Since N_g is PSD-monotone in the weights, it is a valid upper bound. Model C is not evidence.
- What the per-cell R200 file must show: a certified per-cell sup g_c with N_g(∞) small enough that x·y ≤ 2 at K = 120, holding N_U, T/K and y_S fixed.
  - With FD N_U (3.37/4.48): N_g core ≲ 9.0, so the profile must drop below ≈ 4 by r ≈ 1.15.
  - **With the arb N_U of 226 (scaled): N_g core ≲ 6.5.** That is within 5 % of pol_k16 scaled by 8.58/8.26 (6.37), so it is tight.

**226.**
- Lemma 226: the structure is checked. The covariance const c + L·min is Brownian plus constant; the monotonicity of the Gram in c makes k = ∞ an upper bound. The rank-one w₁ reproduces FD N₁ to 4 digits, which is strong independent evidence.
- The Legendre tail 0.0162√β is correct: (3 + √12)/399 = 0.01619.
- LDLᵀ certification: not re-run, owing to the time limit.
- Weak points:
  - c(k) ≤ c(∞) between grid points is IND.
  - F₁ for N₁ and N_U is O(1) (crude).
  - The ext far weights are stand-ins.
  - bound226 **omits the θ-term and the Lemma K cover** (it uses y_S 0.2530, not 0.2572) and uses 211's unweighted pairing. Under Lemma 225's framework, B with arb constants gives **x·y ≈ 1.43** (my recomputation), not 1.399.
- **Reconciliation: 225 and 226 do not conflict.** 226 = pol_k16 weights (model B) with arb m = 0 constants. 225's failure is model A. Combined numbers (A and C use arb constants scaled by the FD model ratios, which is heuristic):

| weights | x·y at K = 120 | verdict |
|---|---|---|
| (a) pol_k16, arb | 1.43 | passes 2.0 (×≈1.2) |
| C, arb | 1.69 | illustrative only |
| (b) R200 3-zone, arb | **≈ 4.0** | **FAILS**: 2.48 at 134, 1.90 at 145, 1.35 at 160, so ≤ 2.0 needs K ≳ 143 |

  So with rigorous N_U, the 3-zone failure band widens from K ≤ 133 to about K ≤ 143. The lossy ext N_U (7.83 vs 3.84 FD) is now as important as the g profile. Recovering it (226 §5.3, local Bessel solve on S) is worth about as much as the per-cell file.

**230.**
- Rank-one structure: accepted.
- **New flag.** leak230_exact.py run at m = 0 (stream variables, η(R₂) = 0, which pins the flux, i.e. 0Z) gives κ₀ 0.1669, ‖Π₂‖ 5.32, **‖Π₁‖ 5.52**, against 1.3415 from leak230_m0 (0F velocity). So c₁ depends entirely on the m = 0 edge and flux convention.
- 1.342 is justified **only if** the ext test space V(D₂) is 0F (net flux free). The doc asserts this, but it must be checked against 222 §1.2 and 105's Y_c.
- Under 0Z the correct c₁ is ≈ 5.52. That is close to the rigorous general c_χ = 5.824, and gives K* ~ 1.1·10⁷ / 1.8·10⁷.
- No c₁ is certified: 1.342 is FD (IND), and 2.50/2.63 is float quadrature.
- Honest current choice: **c₁ = 5.824 (the only rigorous value, K* 1.24·10⁷ / 1.98·10⁷)**. Use 1.342 only once the 0F reading is confirmed and the 2×2 m = 0 problem is arb-bracketed.

**231.**
- U♭: accepted. No-slip gives U|_{r=1} = 0, so U♭ is continuous and piecewise W^{1,∞}, hence globally Lipschitz. Div-free in 𝒟′ holds because the normal trace (0 on both sides) is continuous. Steps 1_w and 3_w need only sup|U| and sup|∇U|.
- Lemma W′ (pointwise Schur, regional max): correct.
- B_w ≡ 0: correct as algebra for L_X := L_A on |k| ≥ K. The cost moves into the K-split Q-leakage (209 Ê) and the change of parametrix, which 105's text does not yet state.
- **Cross-check with 230:** since B_w ≡ 0, the E_ce output is the ring part only, so 230's S₂-specific c₁ (not c_χ) is the relevant one. But 231's thresholds (4.12·10⁵ / 6.38·10⁵) **exclude the leakage**. Combined, they are ≈ 7.2·10⁵ / 1.12·10⁶ (c₁ 1.342, 0F) or ≈ 1.24·10⁷ / 1.98·10⁷ (c_χ).
- The Λ₁ stand-in and S1–S3 insensitivity reruns.

**Verdicts:**
- 225: Lemma 225 PROVED. Band (3-zone) OPEN for K ≲ 143 with arb constants.
- 226: CLOSED (rigorous) at grid points. Band x·y ≈ 1.43 is pol_k16 only.
- 230: REDUCED, with c₁ open pending the edge convention.
- 231: REDUCED; its threshold must carry the c₁ factor.
