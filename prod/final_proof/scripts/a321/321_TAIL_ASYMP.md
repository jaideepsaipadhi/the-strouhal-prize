# 321: Far-field asymptotics of the street harmonics (PIECE 1 of 5)

**Inputs.** 312 (the solver and its model equations, quoted verbatim), 319, 305 §1.3, and the ledger rows v69/v70. Trace values are A₁(300) = 0.2228, A₂ = 1.445e-3, A₃ = 3.05e-5, A₄ = 3.8e-7, γ₁ = 3.962e-3, Ω = 0.4392314457.

**Scripts** (`scripts/a321/`). All use numpy/scipy float, so **every number is IND** unless marked arb.
- `tail321.py`: the expansion together with the remainder budget at the given x. Usage: `python3 tail321.py X1 X2 …`. Environment: `TRACE_JSON` or `A1..A4 G1 OMEGA`, `KC CN KAP0 MU0 NR NH S_REF XIGRID=cont|code ARB OUT`. Output for the run below is in `tail321_true.{log,json}`.
- `val321.py`: validation V2. It solves the 312 single-harmonic operator (BS on, Q off) on a uniform fine mesh using street312's own `nl_rows` (verbatim) and CN rows. Logs: `val321_k1_1500.log` (HS 1) and `val321_k1_h05.log` (HS 0.5). Data: `val321_k1_h05.npz`. Note that `val321_k1.npz` is a copy of the HS 0.5 run, because the HS 1 data were overwritten.
- `ana321.py`: splits the V2 solution into the E sector and the memory wave, and runs the global 2-constant matching fit.
- `cheb321.py`: explains why Y_K plateaus (interpolation of each sector on the 312 Chebyshev map).

No other doc or script was edited.

## 0. Verdict
| item | status |
|---|---|
| Cause of the far-tail algebraic convergence (v70: Y_K 1.5e-3, k = 1, s ≈ 748) | **IDENTIFIED (IND, validated).** The truncated Biot–Savart kernel ("BS memory") carries the sources near x′ ≈ R₀ forward as a **non-decaying-carrier wave** e^{−iθ_k s}·x^{½}/s. In the gauged envelope this wave has period 2π/\|θ₁\| = 14.3. The mapped-Chebyshev grid cannot resolve it: the error peaks where the node spacing is about 8.5 (§5), which for the 2n = 640 grid is at **s = 752**. The error falls only like ~n^{−0.7}. The Oseen-wave sector interpolates to 1e-16 at n = 128 |
| Expansion y_k = y_k^E + e^{−iθ_k s}h_k (+ cross waves), all orders in the E sector, wave to the order needed | **DERIVED (§1–§3).** It rests on an exact splitting lemma with closed forms in complex erfcx |
| Validation against a resolved solve (V2) | **PASSES at the V2 accuracy.** Wave amplitude matches to 0.0–1.5 % (the HS 1 → 0.5 change is O(h²)). The log-phase drift is −0.026/ln s measured vs −0.022 predicted. The E-sector correction stays constant to 2e-5 once ρ\* is made self-consistent. A 2-constant matching fit leaves 7.8e-7 at s ≥ 600 (V2 floor) |
| Remainder budget (residual of the truncated expansion, k = 1) | **2.9e-8 at s = 748** and 1.2e-8 at s = 1700. It reaches about 6e-9 only for s ≳ 5000. It is dominated by the **self-interaction (Hilbert) remainder** after log resummation (heuristic, §4 R_SI) and by the ρ(μ) linearisation (6e-9, which is fixable). k ≥ 2 is below 4e-9 for s ≥ 1000 |
| arb | Only the leading Watson memory amplitude is certified, given float inputs (`ARB=1`, python-flint acb erfc, ±1e-57). **Everything else is IND** |
| Overall | **PIECE 1: REDUCED.** The tail is now known in closed form up to **two free complex matching constants per odd k**, 𝒜_k (E amplitude) and 𝔅_k (wave amplitude). V2 puts these 1.4 % and 2.9 % off the trace prediction, so they must be solved for, not taken from the trace. The expansion **by itself does not reach 6e-9 at s ≈ 750.** The solver must carry h_k as a non-oscillatory unknown, or match at s_m ≳ 5000. |

## 1. Model and notation (street312 verbatim)
- **Variables.** s = x − R₀, b(x)² = νx, λ_k = (1 − √(1 + 4iνkΩ))/(2ν), θ_k = Im λ_k ≈ −kΩ + 2ν²k³Ω³. The gauge carrier is θ₁ = −0.43907. γ₁ is the trace value and γ_k = −Re λ_k for k ≥ 2.
- **Equations** in y units (y = ỹ/W):

  (E_k)  y_k′ + γ_k y_k + C_k(x)[S_k y_k − ℓ_k y_k] = Q_k(y),  C_k = M_k/|ℓ_k|,  M_k = M₁|λ₁|/|λ_k|·(200/x)^{½}

  (E_0)  x y₀′ + μ₀ y₀ = (R₀x)^{½} Q₀(y),  Q_k = Σ_{j+l=k} β_{jl} y_j y_l e^{i(θ_j+θ_l−θ_k)s}  (312 MODEL β, including the O16/O17 rows)
- **BS operator.** (S_k y)(x) = x ∫₀^∞dξ Q_k(x,ξ) ∫_{R₀}^∞ ½sgn(x′−x)e^{−ξ|x−x′|}e^{iθ_k(x′−x)} π_k(x′,ξ) y(x′)dx′, with π_k = P_k/x′. The local value is ℓ_k(x) = ∫dξ Q_kP_k · iθ_k/(θ_k²+ξ²).
- **Profiles.** For odd k: Q = √(2πb²)e^{−b²ξ²/2}(½ + b²ξ²/2), P = 2√(πb′²)e^{−b′²ξ²}, ϖ := 2√(πν), so π = ϖx′^{−½}e^{−νξ²x′}. For even k both are multiplied by ξb, giving π = 2√π νξ e^{−νξ²x′}.
- **Physical meaning.** In the 242 representation ω_k = e^{λ_k x}(x√ν)^{−1}φ_k(η), η = y/√(νx). At n_η = 1 the similarity profile is the fixed Gaussian/H₁ shape built into Q and P (width b² = νx). All x-dependence sits in the envelope y_k. With n_η > 1 (319), mode m picks up the extra OU decay (m − m₀)/(2x), i.e. a factor x^{−(m−m₀)/2} on each sector below. That variant was not run here.

## 2. The exact splitting lemma (closed form)
**Lemma 321-S.** For a source y(s′) = e^{μs′} on s′ ≥ 0 with Im(θ_k + μ) ≠ 0 (always true here, since \|θ_k\| ≥ 0.439),

  S_k[e^{μ·}](x) = λ_k^{loc}(x; μ) e^{μs} + 𝓜_k(x; μ).

- **Local part (odd k):**
  λ^{loc} = ½x∫dξ Qϖ e^{−νξ²x}√(πx)[erfcx(u)/u + erfcx(u₂)/u₂],
  where a = ξ + iθ + μ − νξ², a₂ = −ξ + iθ + μ − νξ², u = √(−ax), u₂ = √(−a₂x) (principal roots).
- **Memory part (odd k):**
  𝓜 = −½x e^{−iθs}∫dξ Q(x,ξ)ϖ e^{−ξs} e^{−νξ²R₀}√(πR₀) erfcx(u₀)/u₀,  u₀ = √(−aR₀).
- **Even k:** replace √(πy)ϖe^{−νξ²y}erfcx(√(−ay))/√(−ay) by π(y,ξ)·(−1/a). This form is exact because π has no x′^{−½} factor.

*Proof.* Substitute t = R₀ + s′. Then ∫_{R₀}^{x} e^{at}t^{−½}dt = J(a;R₀) − J(a;x), where J(a;y) = ∫_y^∞ = e^{ay}√(πy)·erfcx(√(−ay))/√(−ay). This is the incomplete Γ(½) identity, continued analytically in a off [0, ∞). The downstream half is J(a₂;x) with Re a₂ < 0. ∎

- **Checks** (IND).
  - λ^{loc} − (IBP order 1) = 4e-10 (real) at x = 1048.
  - The leading IBP term reproduces ℓ_k exactly at μ = 0.
- **Watson asymptotics** (the integrand carries e^{−ξs}, and the singularities sit at distance about \|θ\| from 0).
  - Odd k:
    𝓜_k(x;μ) = −½x Q(x,0)ϖ√(πR₀)·[erfcx(u*)/u*]·e^{−iθ_k s}/s·(1 + O(1/\|θ_k\|s) + O(b²/s²)),  u* = √(−(iθ_k+μ)R₀).
    Since \|u*\| ≈ 11.5, this is ≈ **(πν/√2)·x^{3/2}R₀^{−½}·e^{−iθ_k s}/((iθ_k+μ)s)**.
    The deviation from the exact form is 3e-3 at s = 748 and 1e-4 at s = 2e4 (log column "Watson rel.dev").
  - Even k: Q·π ∝ ξ², so **𝓜 = O(x^{5/2}/s³)** (dipole-like). This is why the k = 1 tail dominates and even k is negligible.

## 3. The expansion
### 3.1 Oseen-wave sector y^E (all Reynolds orders, k = 0 inside)
The local part of Lemma S turns (E_k) into a **local ODE system**. This is exact up to the ρ(μ) interpolation:

  y_k′(1 + ρ₁,k) = −γ_k y_k − ρ₀,k y_k + Σ_{j+l=k} β_{jl}y_jy_l e^{i(θ_j+θ_l−θ_k)s},   x y₀′ = −μ₀y₀ + (R₀x)^{½}Σ_l β_{l,−l}|y_l|²,

with y_k(0) = 𝒜_k (the trace a_k is the default; see §4.2).
- ρ_k(x,μ) = C_k(λ^{loc}(x;μ) − ℓ_k) ≈ ρ₀ + ρ₁μ, interpolated between μ = 0 and μ = −γ_k.
- The (1 + ρ₁) form makes ρ **self-consistent**: it is evaluated at the true local log-derivative.
- ρ\* ≈ 6.8e-5 at x = 1048 and scales ~x^{−½}. The ρ²/γ self-consistency term (1.2e-6) was found by V2 (§4.1).
- `tail321.ode_E` solves the system with DOP853, rtol 1e-12; the 1e-10 rerun differs by ≤ 3e-10.

Closed-form asymptotics (s → ∞):
- y₀ ~ 𝔐₀/x with **𝔐₀ = lim x y₀ = −12.45** (KAP0 = 0.01511, CN 0.146: **MODEL**).
- y_k^E ~ 𝒜_k exp(−γ_k s − ∫ρ\*)·(x/R₀)^{σ_k\|𝔐₀\|}. This is an **algebraic prefactor of exponent 0.85 for k = 1** (σ₁ = 0.0680). It comes from the O17 row −σ_k y₀ y_k with y₀ < 0. It is large and model-dependent: it scales as KAP0·CN.
- k ≥ 2 are Reynolds-slaved: y_k^E ~ Π-products of y₁ with the rates kγ₁ − i(kθ₁ − θ_k). Since 2θ₁ − θ₂ = −9.6e-4, there is no resonance.
- `esector()` gives the same sector as Picard exponential sums. This is used **only** for the memory data, which needs the Taylor data at s = 0. Exponential sums are **not** used for values at large s: at A₁ = 0.2228 the Picard series is far from converged (it differs from the ODE by 50 % at s = 748), which is consistent with the model fold being close.

### 3.2 Memory wave (the far tail)
Put y_k = y_k^E + e^{−iθ_k s}h_k (+ cross waves, §3.3). Then

  h_k′ + D̃_k h_k + C_k𝒮⁰_k[π h_k] = g_k := −C_k e^{iθ_k s}Σ_m c_m 𝓜_k(x;μ_m),   D̃_k = γ_k − iθ_k − C_kℓ_k + σ_k y₀,

where c_m, μ_m are the E-sector exponential data. 𝒮⁰ is the θ-free kernel, because the carrier cancels against e^{iθ(x′−x)}.
- **Quasi-static series.** h_(0) = g/D̃ and h_(n) = −h_(n−1)′/D̃. The residual of the N-term series is exactly h_(N−1)′, and at N = 3 it is ≤ 1.2e-12.
- **Self-interaction.** For |s′ − s| ≫ b, C𝒮⁰[πh] = κ_H·p.v.∫(x/x′)^{½}h(s′)/(s′ − s)ds′, with **κ_H = C_kQ(x,0)P(x,0)/2 ≈ 9.8e-3 (k = 1)**. κ_H is essentially x-independent, because M_k·b is.
- **Mellin argument.** H[s^{−p}] = π cot(πp)s^{−p}, and g has a simple pole at p = 1. So the operator pole p* = 1 − κ_H/D̃ governs the wave:

  **h_k(s) = 𝔅_k·(g_k/D̃_k + …)·(s/b₀)^{κ_H/D̃_k}**,  κ_H/D̃₁ = 1.6e-4 − 0.0220i  (b₀ = √(νR₀); 𝔅_k = matching constant)

  This is a slow log-phase drift with no amplitude change.
- **Leading explicit form (k = 1):**
  y₁^T ≈ 𝔅₁·C₁(x)·(πν/√2)x^{3/2}R₀^{−½}·𝒜₁/((γ₁ − iθ₁)·D̃₁·s)·e^{−iθ₁s}(s/b₀)^{κ_H/D̃₁}
  The size is ≈ κ_H𝒜₁(x/R₀)^{½}/(\|D\|²s). Numerically: **2.8e-5 at s = 748, 1.7e-5 at 1700, 4.4e-6 at 2e4**. It overtakes y₁^E at s ≈ 2000–2500.
- **Odd k ≥ 3** have their own wave (3e-10 at s = 748). **Even k** have none at this order.

### 3.3 Cross memory waves (E × T, first order)
Q_k contains 2β_{jl}y_j^E·e^{−iθ_l s}h_l·e^{i(θ_j+θ_l−θ_k)s}. Its quasi-static response is

  y_k^{×} = Σ_{j+l=k} 2β_{jl}y_j^E h_l e^{iω s}/(γ_k + iω + C_k(ℓ_k(θ_k+ω) − ℓ_k) + σ_ky₀),  ω = θ_j − θ_k.

These are the waves of harmonic l seen in frame k. **For k = 2 they dominate the tail** (1.9e-7 at s = 748, against an own wave of 8e-12).

### 3.4 Even-k and k = 0 tails
- Even k: only cross waves plus the O(x^{5/2}/s³) memory.
- k = 0: y₀ = 𝔐₀/x + (exponentially decaying E part) + an O(β_{l,−l}(R₀/x)^{½}|y^E||h|/θ) wave. The wave term is ≤ 4e-9 at s = 748 (log column "0T").

## 4. Validation (V2: resolved solve of the 312 operator, k = 1, linear)
### 4.1 Single-harmonic results
The E sector is fitted locally (α), and the wave fit (β) is compared with the predicted h.

| s | β/h_pred (HS 1) | β/h_pred (HS 0.5) | phase(β/h) HS 0.5 | α (HS 0.5, ρ\* self-consistent) |
|---|---|---|---|---|
| 150 | — | 0.985 | −0.108 | 1.116e-2 − 7.90e-3i |
| 300 | — | 0.991 | −0.126 | 1.116e-2 − 7.90e-3i |
| 500 | — | 0.992 | −0.141 | 1.117e-2 − 7.90e-3i |
| 748 | 0.974 | **1.000** | −0.150 | 1.118e-2 − 7.90e-3i |

Readings:
- **Amplitude.** HS 1 gives a uniform 0.974. HS 0.5 gives 0.99–1.00. The mismatch is O(h²) P1/CN discretisation of a period-14 wave, not the formula.
- **Phase.** It drifts as −0.026/ln s, against the predicted Im(κ_H/D̃) = −0.022, i.e. within about 15 %. At HS 1 the drift was −0.039 (contaminated by discretisation).
- **α.** Before the self-consistent ρ\* fix, Re α drifted by −1e-3/x. That was the ρ²/γ term, now included. After the fix, α is constant to 2e-5. The constant |α| = 1.4 % is the near-field (s ≲ b) matching shift of 𝒜₁.

### 4.2 Global fit
On [150, 850], fitting d = α y^E + β·(predicted wave) gives:
- without the log factor: max residual 2.2e-6;
- with (s/b₀)^{κ_H/D̃}: **1.4e-6, and 7.8e-7 at s ≥ 600**, with **𝔅 = 0.987 − 0.025i** (|𝔅 − 1| = 2.9 %).

The remaining residual is the V2 floor: its h² error (~1 % of the wave) and the downstream source cut at SMAXV = 1000.

## 5. Why Y_K plateaus (`cheb321.py`)
The table shows the interpolation error of W·y^T, from n CGL nodes to the 2n grid (L = 300). Because Ld⁻¹J = I − T, Y_K is at least of the order of this error.

| n | max error | at s | node spacing there | \|W y^T\| there |
|---|---|---|---|---|
| 64 | 4.7e-4 | 81 | 9.7 | 1.8e-4 |
| 128 | 2.3e-4 | 178 | 9.0 | 9.4e-5 |
| 320 | 1.25e-4 | 424 | 8.4 | 5.2e-5 |
| 640 | **9.2e-5** | **752** | 8.2 | 3.8e-5 |

- **The E sector** gives ≤ 7e-12 for every n ≥ 64.
- **The front** sits where the spacing is ≈ 0.6 × the carrier period. It moves out like n², and the error decays only like n^{−0.7}. Reaching 6e-9 this way would need n ~ 10⁹.
- **Match with v70.** v70's argmax s = 748 is this front on the 2n = 640 grid. Its Y_K is ~15× the bare interpolation error, which is collocation aliasing.
- **Connection to 312 §3 / 319.** The same wave probably also explains the "unidentified" s < 5 plateau of 319 §1.2. With n ≤ 128 the front lies at s ≲ 180, and the Chebyshev aliasing is global. This is **plausible, not checked**.

## 6. Remainder budget (residual in (E_k) of the truncated expansion; `tail321_true.log`)
| term | definition | k = 1, s = 748 | k = 1, s = 1700 | status |
|---|---|---|---|---|
| R_hser | \|h_(N−1)′\|, N = 3 | 1.2e-12 | 5e-14 | exact identity; derivatives by FD (IND) |
| R_SI | κ_H\|h\|[(π²/3)κ_H/\|D̃\| + b/s]: non-log Mellin remainder after resummation, plus finite-b | **2.2e-8** | 1.2e-8 | **HEURISTIC** (cot expansion; the finite-x, x^{½} vs s corrections are only estimated). Unresummed it would be 1.6e-6 |
| R_ExT2 | second-order cross wave: Σ\|F\|(γ_j + 1/s)/\|D_ω\| | 3.7e-10 | 3e-13 | IND |
| R_TxT | Σ\|β\|\|h_j\|\|h_l\| | 1e-17 | 1e-18 | IND |
| R_ode | ODE tolerance × \|D̃\| | 2e-10 | 1e-11 | IND |
| R_rho | ρ linear-in-μ error × \|y^E\| | 6.2e-9 | 2.4e-10 | IND; **fixable** by a quadratic fit in μ |
| 0T | wave fed into y₀ | 3.8e-9 | 6e-11 | IND (residual in E_0) |
| **total** | | **2.9e-8** (\|δy\| ≲ 6.5e-8) | **1.2e-8** | |

- **k = 2**: 3.4e-9 at 748, from ρ and the cross waves. **k = 3**: 8e-10. **k ≥ 4** is negligible.
- **Not in the budget.** The matching constants 𝒜_k and 𝔅_k are free parameters, not remainders. Taken from the trace they carry 1.4 % and 2.9 % errors (V2), i.e. 7e-4 and 8e-7 absolute in y₁ at s = 748.
- **Inputs not controlled here.** KAP0, the solver's internal O16 calibration, was not available for the true-trace run. It sets the exponent 0.85 and therefore y^E at large s.

## 7. Honest status and the handoff
1. **Done.** The far-field structure, the closed forms, the order of every term, a numerical validation of the operator-level claims (V2), and the identification of the v70 failure mode. `tail321.py` evaluates every sector and the remainder table at any x for given trace amplitudes.
2. **Not done.**
   - (a) A *proved* bound on the self-interaction remainder. This needs the Mellin/Wiener–Hopf solution of h′ + D̃h + κ_H H[h] = g on [s_m, ∞). It is the binding term.
   - (b) arb beyond the leading Watson constant.
   - (c) The n_η > 1 version (factors x^{−(m−m₀)/2}).
   - (d) The k = 0 calibration KAP0 for the true trace.
3. **Implication for the solver (pieces 2 onward).** Even a perfect asymptotic patch leaves about 3e-8 at s = 750, against the 6e-9 needed. So either:
   - (i) match at s_m ≳ 5000, where R_SI ≈ 6e-9 (k = 1) and the E sector is below 1e-7; or
   - (ii) **change the unknown for s ≥ s_m to the non-oscillatory h_k** (plus the two constants 𝒜_k, 𝔅_k), discretised in a log-adapted map with the leading x^{½}s^{−1+κ_H/D̃} factored out, and keep y_k on [0, s_m] with an ordinary grid that resolves the period-14/k carrier.

   Route (ii) is the one that converges spectrally. The splitting lemma supplies the exact coupling of the interior sources into the exterior memory.

## Referee (v74, 2026-10-01) — ACCEPTED_WITH_NOTES
- The mechanism (BS memory wave e^{-iθ_k s}, from the R₀ source cut, period 2π/|θ₁| = 14.31) is the same one 322 §1 and 323 §0 found independently. The three docs agree on cause, carrier and grid-spacing argmax (s ≈ 748 at 2n = 640). Accepted.
- Envelope: 321 gives x^{½}/s and 322/323 give ~1/s. These agree once the W/x^{½} normalisation is accounted for, but 323 must say which units it means.
- Everything beyond the leading Watson amplitude is IND. The R_SI (Hilbert) remainder is heuristic. 2.9e-8 at s = 748 is a planning number.
- The 2 free matching constants 𝒜_k, 𝔅_k (1.4 %/2.9 % off the trace) are NOT used by 323's leading-order tail closure. That gap is what blocks consistency (see 323 Referee).
