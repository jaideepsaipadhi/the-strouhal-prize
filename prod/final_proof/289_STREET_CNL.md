# 289 — Street far field: an absolute nonlocal-BS constant c_nl, the N1 fix of 271's C_{j,l}, and street constants with c_J,eff, c_N 7.47, W = (x/R₀)^{¼}

Inputs: 283 (+Referee v62: NL refuted, NL′, U′, U′-NK, W¼, N1), 284 (+Referee: c_J,eff 0.33–0.43 on j = ±1 blocks), 271 §2, 274 §1, 242 §1–§3 (generator, Lemma E, Lemma S), 221 (‖M‖ = 1.625e-2, ε = 0.155).
Provisional R200 trace (task input, not re-derived here): A₁ = 0.80, a₂ = 8.1e-3, a₃ = 2.1e-3, all γ_k > 0. The "L0p 0.80" input is **not used**: no block of this majorant takes it.
ν = 2/65, β = ⅛, R₀ = 200, orbit end Ω = 0.45660, D = 1.4557, γ₁ = 4.75e-3.
Scripts (new, `scripts/a289/`, numpy float, so every number is **IND**; logs next to them):
- `cnl289.py` (20 s): the c_nl blocks n′_k, by Route 1 and by the plain cap;
- `diag289.py`: which term sets n′₁;
- `perron289.py` (25 s): the majorant with the N1 fix, the per-block c_J,eff, the trace amplitudes, c_N 7.47 and W¼, plus A₁* and U′ at K_c = 1–4;
- `kc289.py`: U′ at K_c = 5–15.
No other doc or script was edited. perron289 imports `a283/perron283.py` unchanged.

## 0. Verdict
| # | item | status | key numbers |
|---|---|---|---|
| 1a | Absolute c_nl. Lemma C: Route 1 (right-preconditioned, zero trace) **plus** a plain cap that needs no x-regularity. Valid on the ball (no envelope class) and finite as ξ → 0 | **CLOSED as a lemma** (§1.2). Constants IND (Oseen ∇Ω̄, Gaussian profile, C_OU) | — |
| 1b | Size of c_nl, as the S → S block n′_k = ‖𝔈^{nl}_k𝔇_k⁻¹‖ | **IND; NOT SMALL at k = 1** | n′₁ = **6.2**, n′₂ = 0.31, n′₃ = 0.48, n′₄ = 0.084, n′₆ = 0.041, n′₁₀ = 0.018. The plain cap alone gives n′₁ = 29 |
| 1c | Cause at k = 1 | **finding** (§1.3) | 96 % comes from ‖𝒜₁^{nd}φ‖·G_W: the deficit phase λεG/c (0.088), M/c (0.019) and 1/R₀, times G_W(γ₁, 0) = 220. With 𝒜^{nd} = 0, n′₁ would be 0.29; with the deficit phase removed, 1.7 |
| 2 | N1: 271's C_{j,l} restated (∂ₓh_l taken from the equation, not set to λ_l h_l) | **CLOSED as a lemma (structure)**; C_OU = 1 is IND | \|λ_l\| → Λ_l = \|λ_l\|(1 + ε/\|c_l\|) + ‖M_l‖/\|c_l\| + (1 + C_OU)/G_W(γ_l, 0). Λ₁ = 0.568 vs 0.457, so C₁ goes from 0.0831 to 0.0957 (+15 %) |
| 3 | A₁* with N1, c_J,eff, c_N 7.47, W¼, trace amplitudes | **IND** | **A₁* = 0.090** (c_J .43/.15), 0.094 (.33/.15), 0.099 (.15). Was 0.098 in 283. q(0.80) = 8.1–8.9 |
| 4 | U′ at A₁ = 0.80, K_c = 1 or 2 | **FAILS** (IND) | with c_J,eff (.33 or .43): q_T = 1.39–2.47 > 1 at K_c ≤ 2, so no Ĝ_core can pass. With the old model c_J 0.15: K_c = 1 gives Ĝ* = 0.08 and K_c = 2 gives 0.77 (both < 1, unreachable), and n_𝒯 = 0.48 makes both fail |
| 5 | Smallest workable K_c at A₁ = 0.80 (+c_nl tail) | **IND** | c_J .43/.15: K_c = 10 → Ĝ* = 1.27; K_c = 15 → 3.2. c_J .33/.15: K_c = 8 → 2.0; K_c = 10 → 3.5. c_J .15: K_c = 3 → 1.8; K_c = 5 → 6.7 |
| Overall | street far field (Θ) | **REDUCED → partially BLOCKED** | k = 1 (and marginally k = 2, 3) nonlocal BS cannot be a perturbation block. It must go **inside** the core solve (non-causal core, §4). The tail is fine for K_c ≥ 3 (n_𝒯 ≤ 0.084) |

## 1. c_nl
### 1.1 Setting
- Route 1 of 283 §1.4. U′'s fixed-point map is used in right-preconditioned form: the nonlocal block acts on h = 𝔇⁻¹g, with g ∈ S and zero trace. In the 2×2 small-gain matrix this is a similarity transform, so the spectral condition is unchanged.
- For such h, write φ = φ_k. Then ∂ₓφ = 𝒜_kφ + g, ‖φ‖_X ≤ G_k‖g‖_S with G_k := G_W(γ_k, 0), and φ(R₀) = 0. So the trace term u^B of Lemma NL′ is **0**, and exactly u^{nl} = u^{ex} − u^{loc} = u^E.
- Split 𝒜_k = 𝒜_k^{nd} + 𝒜_k^{d}. The non-dissipative part is 𝒜_k^{nd} = λεG/c − c⁻¹M_k − 1/x (the last from F = φ/(x√ν)), with ‖𝒜^{nd}‖ ≤ a_nd := |λ|ε/|c| + ‖M_k‖/|c| + 1/R₀. The dissipative part 𝒜_k^{d} = ν∂_y² + drift has y-symbol ≤ νξ² (the drift is under C_OU, IND).

### 1.2 Lemma C (absolute bound; CLOSED as a lemma, constants IND)
For x ≥ R₀ and ξ ≠ 0, with ball amplitude |e^{λx′}F(x′)| ≤ ‖·‖W(s′)⁻¹/(x′√ν) per profile:
- I₋(x, ξ) := ∫_{R₀}^x e^{−|ξ|(x−x′)}·W(s)x/(W(s′)x′) dx′;
- I₊(x, ξ) := ∫_x^∞ (same integrand), which is **finite at ξ = 0** because the integrand ~ x′^{−5/4}. This replaces 283's 1/(|ξ| ± γ), which diverged at ξ → 0;
- **(R1)** |û^{nl}(x, ξ)| ≤ ½(a_nd G_k + 1 + νξ²G_k)·[I₋/|λ + |ξ|| + I₊/|λ − |ξ||]·P(ξ)·‖g‖_S. This is NL′'s envelope term with |∂ₓF̂| ≤ (a_nd + νξ²)|φ̂| + |ĝ| and ‖φ‖ ≤ G_k‖g‖;
- **(Cap)** |û^{nl}| ≤ G_k[½(I₋ + I₊) + |ξ|/|λ² − ξ²|]·P(ξ)·‖g‖_S. This is the exact kernel plus the local model, absolutely, with **no x-regularity**;
- y-sup through (1/2π)∫min(R1, Cap)dξ, times x√ν‖∂_yΩ̄‖_{H_β} = D·1.70/(4√π ν x^{½}) (Oseen wake, IND), times W(s). The result is an S → S bound n′_k, sup over x.

Proof. (R1) is NL′ (283 §1.3) with γ = 0, the weighted x′-integrals kept exactly, and |λ ± |ξ|| kept rather than replaced by |Im λ|. (Cap) is |ψ̂^{ex}| ≤ (2|ξ|)⁻¹∫e^{−|ξ||x−x′|}|ω̂| with û = iξψ̂, plus |û^{loc}| = |ξ||ω̂|/|λ² − ξ²|. Both bounds are pointwise in ξ, so the min is valid. ∎

Remarks:
- (Cap) is the bound that survives on the whole ball, with no right-preconditioning. It gives n′₁ = 29.
- The ξ → 0 problem of 283 is removed by the exact x′-weights: amplitude × 1/x′ is integrable downstream. So no new norm is needed near ξ = 0. The low band |ξ| < 0.05 carries 60 % of n′₁ but is finite.
- Cross-check of the crude method: the same y-sup bound applied to the **local** M₁ gives 9.5e-3, against 221's 1.625e-2. So the crude method is within ×2 of 221's convention, and n′ may be **under**-estimated by up to ~1.7.

### 1.3 Numbers (`cnl289.log`, `diag289.log`; ‖M_k‖ = ‖M₁‖|λ₁|/|λ_k|, used only inside a_nd)
| k | a_nd | G_W(γ_k, 0) | n′_k (R1∧Cap) | sup at x |
|---|---|---|---|---|
| 1 | 0.108 | 220 | **6.19** | 260 |
| 2 | 0.181 | 40 | 0.307 | 260 |
| 3 | 0.260 | 17.7 | 0.478 | 260 |
| 4 | 0.338 | 10.0 | 0.084 | 260 |
| 6 | 0.489 | 4.5 | 0.041 | 260 |
| 10 | 0.754 | 1.7 | 0.018 | 260 |

Even k use an odd profile, which has zero circulation, so k = 2 sits below k = 3.

k = 1 diagnostics:
| variant | n′₁ |
|---|---|
| full | 6.61 |
| deficit phase removed (a_nd = ‖M‖/c + 1/R₀) | 1.71 |
| a_nd = 0 | 0.29 |
| Cap only | 28.9 |

n′₁ < 1 would need a_nd ≲ 0.012, which is below ‖M₁‖/|c| = 0.019 alone. **So no regrouping of the deficit phase alone makes the k = 1 nonlocal block a perturbation under the plain energy gain 1/γ₁.**

The relative form (274's ratio to ‖M‖, assumption A_M) grows like x, reaching 832 at x = 10⁴. It is not usable, which confirms 283 a2 in absolute form.

Not covered here:
- the nonlocal parts of the coupling blocks u^{nl}[h_l]·∇x̄_{k−l}. They carry a factor a_{k−l} ≤ 8.1e-3 for |k − l| ≥ 2, but a₁ = 0.8 for |k − l| = 1. **OPEN**, same method;
- oscillatory averaging. The low band of u^{nl} is non-resonant with e^{λ₁x}, so its gain could be ~2/|Im λ₁| = 4.4 instead of 220. This needs an integration by parts through the propagator, which is unproved. Even if all of it held, n′₁ ≈ 0.4·6.6 + 0.6·6.6/50 ≈ 2.7 > 1.

## 2. N1: C_{j,l} restated
271 used C_{j,l} = c_J C_β R₀^{−½}(|λ_l| + 0.71/√(νR₀)), i.e. ∂ₓh_l ≈ λ_l h_l. That is invalid on X_v (283 N1).

**Lemma N1′ (CLOSED as structure; C_OU IND).** In the right-preconditioned map g ↦ 𝔈_{kl}𝔇_l⁻¹g_l, write h_l = 𝔇_l⁻¹g_l. Then ∂ₓω_l = e^{λ_lx}(x√ν)⁻¹[λ_lφ_l + 𝒜_l^{nd}φ_l + 𝒜_l^{d}φ_l + g_l], and the four terms are bounded as follows:
- λ_lφ_l and 𝒜^{nd}φ_l: by (|λ_l| + a_nd,l)‖φ_l‖;
- g_l: by ‖g_l‖ ≤ ‖φ_l‖-equivalent through 1/G_l in the similarity-transformed matrix;
- 𝒜^{d}φ_l = 𝒜^{d}𝔇_l⁻¹g_l: in the row-k Duhamel this is ∫P_k(s, t)(1/x)L P_l(t, t′)dt. By the semigroup identity ∫_{t′}^{s}(1/x)L e^{(τ_s−τ_t)L}e^{(τ_t−τ_{t′})L}dt = (τ_s − τ_{t′})L e^{(τ_s−τ_{t′})L} and ‖σLe^{σL}‖ ≤ C_OU (= 1/e for self-adjoint L ≤ 0; C_OU = 1 is taken for β = ⅛, the drift and the k ≠ l phase mismatch), this term costs ≤ C_OU/G_l relative.

So, in every block where ∂ₓ hits an unknown h_l:
  **C_{j,l} = c_J C_β R₀^{−½}(Λ_l + 0.71/√(νR₀)),  Λ_l := |λ_l|(1 + ε/|c_l|) + ‖M_l‖/|c_l| + (1 + C_OU)/G_W(γ_l, 0).**

Where ∂ₓ hits the known x̄_j, 284 F5 is kept: the envelope is l_j = −γ_j + i Im λ_j.

| l | \|λ_l\| | Λ_l | C_l old → new |
|---|---|---|---|
| 1 | 0.457 | 0.568 | 0.0831 → 0.0957 |
| 2 | 0.912 | 1.138 | 0.1342 → 0.1595 |
| 3 | 1.366 | 1.734 | 0.1850 → 0.2261 |

The correction is +15–22 %, dominated by the deficit term ε/|c|.

Status: the semigroup step assumes 𝒜^{d}_k and 𝒜^{d}_l share the OU part. They differ by c_k vs c_l and the k-phase, which is a bounded perturbation absorbed in C_OU. **IND, not proved.**

## 3. Street constants (`perron289.log`, `kc289.log`; local model + N1 + c_N 7.47 + W¼)
Amplitudes:
- "trace": a₁ = A₁, a₂ = 8.1e-3(A₁/0.8)², a₃ = 2.1e-3(A₁/0.8)³, a_{k≥4} slaved;
- "slaved": the 274 recursion.

The trace a₂ is ~40× below the model-slaved a₂ (≈ 0.35 at A₁ = 0.8).

c_J: "c₁/c₂" means c₁ on the |j| = 1 blocks (284: 0.33–0.43) and c₂ on |j| ≥ 2 (284: ≤ 0.11, rounded to 0.15).

### 3.1 A₁*
| c_J | trace amps | slaved | trace, without N1 fix |
|---|---|---|---|
| .15/.15 | 0.099 | 0.098 | 0.099 |
| .33/.15 | 0.094 | 0.091 | 0.096 |
| **.43/.15 (284 eff)** | **0.090** | 0.086 | 0.093 |
| .43/.43 | 0.090 | 0.084 | 0.093 |

A₁* is pinned by the c_N 7.47 Reynolds row and moves only ~10 %. **Theorem U fails at A₁ = 0.80 by ×9** (q = 8.1–8.9).

### 3.2 U′ at A₁ = 0.80
Pass condition: Ĝ_core < Ĝ* = (1 − q_T − n_𝒯)/(c_in ĉ_out), and the core must absorb n_𝒦 (§4).
| c_J | K_c = 1 | 2 | 3 | 4 | 6 | 8 | 10 | 15 |
|---|---|---|---|---|---|---|---|---|
| .15 (model, local) | 0.081 | 0.77 | 2.2 | 4.3 | 10 | 18 | 28 | 51 |
| .15 + c_nl tail | ✗ (q_T + n_𝒯 = 1.34) | ✗ (1.11) | 1.8 | 3.9 | 10 | 18 | 28 | 51 |
| .33 + c_nl | ✗ q_T 1.89 | ✗ 1.39 | ✗ 1.11 | 0.009 | 0.79 | 2.0 | 3.5 | 7.2 |
| **.43 + c_nl** | ✗ q_T 2.47 | ✗ 1.81 | ✗ 1.44 | ✗ 1.22 | 0.034 | 0.57 | **1.27** | 3.2 |

Core majorant q_𝒦 ≈ 8–8.9 for every K_c, so the majorant gives nothing on Ĝ_core. The pod's Ĝ_core must be O(1). Since Ĝ_core ≥ 1 is expected (identity plus a non-contracting perturbation), only Ĝ* ≳ 2 is a realistic target.

**Answer: K_c = 1 or 2 does not suffice** for A₁ = 0.80 under any c_J scenario. With c_J,eff it needs K_c ≈ 10–15 (0.43) or 8–10 (0.33). Only the old model c_J 0.15 gives K_c = 3–4.

## 4. Consequence for Theorem U′ (honest)
- (U5)/(U6) with n_𝒦 = Ĝ_core·n′₁ ≥ 6.2 **cannot hold**. The k = 1 nonlocal Biot–Savart is O(6) in the energy gain and must be put **into the core operator**, i.e. 𝕃_𝒦 := 𝔇_𝒦 − 𝔈_{𝒦𝒦} − 𝔈^{nl}_{𝒦𝒦} with the exact kernel.
- That core is **not causal**: the exact BS couples downstream x′. The pod march (`propagate`) cannot enclose it as written. It needs a global-in-x solve on [R₀, X] with the W¼ far tail, a Fredholm/Galerkin solve rather than a Volterra march.
- k = 2, 3 (n′ 0.31 and 0.48) are then also core members. That is consistent with K_c ≥ 3 anyway.
- The tail is safe: n_𝒯 ≤ 0.084 for K_c ≥ 3, and ≤ 0.018 for K_c ≥ 10.
- U′-NK (283 §2.3) is unaffected in form.

## 5. Status list
| item | status |
|---|---|
| c_nl (valid absolute bound) | **CLOSED as a lemma** (Lemma C); **value IND**; k = 1 not small, so the "perturbative c_nl" route is **REFUTED at k = 1 (IND)** |
| N1 | **RESTATED** (Lemma N1′); semigroup constant C_OU **IND/OPEN** |
| A₁* | **0.090** (IND; c_J .43/.15, c_N 7.47, W¼, N1, trace amps) |
| U′ at A₁ 0.80, K_c 1–2 | **FAILS** (IND); K_c ≈ 10 with c_J,eff, plus a non-causal core for the exact k ≤ 3 BS (**BLOCKING**, new pod design) |
| still OPEN | nonlocal parts of the coupling blocks; c_J,eff for the |j| = 1 blocks at k ≥ 4 (0.43 assumed); C_OU; Oseen-profile ∇Ω̄ → orbit; the ×1.7 crude-method calibration; everything is float (IND) |

## 6. Self-check (not a referee)
- R1 ≤ Cap is not assumed. The min is taken pointwise. At a_nd = 0 the bound drops to 0.29, consistent with 283's δ(ξ → ∞) = ϵ/|Im λ| scale.
- perron289 with N1=False and c_J .15 reproduces 283's c_N 7.47 A₁* (0.099 vs 0.098; the difference is the trace a₂, a₃).
- The c_nl numbers depend on the profile model (Gaussian, Oseen ∇Ω̄). The sign of the conclusion (n′₁ ≫ 1) holds with margin ×6 under the 1.7 calibration in either direction.


## Referee (v63, 2026-10-01)
ACCEPTED_WITH_NOTES.
- Lemma C and Lemma N1′ are accepted as lemma structure. The constants are IND, and C_OU is OPEN.
- **n′₁ = 6.2 is overstated.** 96 % of it comes from a_nd·G_W with G_W = 1/γ₁ ≈ 210. That is a triangle-inequality bound on ∂ₓφ, and it charges the full slow-decay energy gain to terms that are not dissipative couplings:
  - The deficit phase λεG/c is a multiplier. Up to its real part it can be gauged into the propagator.
  - The −1/x term is the F = φ/(x√ν) rescaling and can also be gauged out.
  - So the honest residual is ‖M₁‖/|c|·G_W plus the dissipative part. Linear interpolation of the doc's own diagnostics gives n′₁ ≈ 0.29 + 5.9·(0.019/0.108) ≈ 1.3, and the ×1.7 crude-method calibration can move this either way.
- **The conclusion still stands, but marginally rather than ×6.** The k = 1 nonlocal block is not reliably < 1, so it cannot be certified as a perturbation. The gauged recomputation is owed (script-sized).
- **The non-causal core is a real structural fact.** The exact Biot–Savart kernel is elliptic in x, so any core that contains it needs a global-in-x (Fredholm/Galerkin) solve, not the Volterra march.
- K_c ≈ 10 is IND. It is driven by c_J,eff 0.43, which is itself IND (284), and it should be re-derived after the gauge fix.
- STRUCTURAL BLOCKER for U′ as designed: the march-only pod enclosure cannot hold the k ≤ 1 (likely ≤ 3) exact BS.
