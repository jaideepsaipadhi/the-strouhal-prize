# 41 — The 𝓜¹ (e₁-Oseen) collar e-Hölder constant, computed directly

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 (41, 43)). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. **C_cmp: 1.078** is the adopted value (02 v12; D₂^free form, as printed by collar_m1_aux.py and consistent with 31's 1.0794). The 1.116 in §0 #5 / §2 is the max(D₁^dir, D₂^free) form using D₁^dir = 1.077 (possible θ-grid noise, R8): valid but conservative. collar_m1_aux.py now prints both.
> 2. §0 #10 / §3 / Net effect: 'not binding' holds **against the CZ interior entry only**; under 43's velocity route the collar binds. Drop 'target 6.2e-11 stands' (superseded by 43 and by the wall block: 4.9e-12–1.0e-12).
> 3. R10 'E_H grows ~√k': data give k^{0.33} (31-style) / k^{0.20} (sure) on two k only; large-k growth not computed.
> 4. Feeding 43's V_col: use the circle E_H **without** the W-variation term (1240 / 1998; sure 1626 / 2159) since V_col adds 0.121a itself.

2026-09-28. Closes the open item in 31 §0, row "Collar e-Hölder": 31 §2.3 only ratio-scaled this constant, and referee point R6 flagged that. This file computes it directly from ∇𝔾^O and ∇²𝔾^O.
Inputs: 31 (§2.1 functional, §2.2 path lemma, §3 comparison lemma, Appendix A), 24 §1.2–1.3, 02 v8/v10/v11 (read only, not edited).
Parameters: ν = 2/65, Ω = 0.42 (the worst endpoint, 31 §1.4), α = ¾, drift e₁ (𝓜¹_k = λ + ∂₁ − νΔ, λ = ikΩ), k = 26 and k = 100.
Labels: PROVED / COMPUTED-RIGOROUS / INDICATIVE / OPEN. **No number in this file is COMPUTED-RIGOROUS.**

## 0. Summary

| # | claim | result | status |
|---|---|---|---|
| 1 | Heat representation of the Oseen velocity Green tensor | 𝔾^O(z) = ∫₀^∞ e^{−λs} E(z − s e₁, νs) ds. Here E(·,τ) = g_τ I + ∇²ψ_τ is the Leray-projected heat kernel, with −Δψ_τ = g_τ and ∂_aψ_τ = −x_a F(q)/(8πτ), q = \|x\|²/4τ, F(q) = (1 − e^{−q})/q. For z ≠ 0 the integrand is smooth and bounded, and ∇^jE = O(s^{−2−j}), so every ∇^j𝔾^O is an absolutely convergent 1-D integral of elementary functions. | PROVED (§1.1) |
| 2 | Tail by integration by parts | ∫_S^∞ e^{−λs}f = e^{−λS} Σ_{m<M} f^{(m)}(S)/λ^{m+1} + λ^{−M}∫_S^∞ e^{−λs}f^{(M)}. | identity PROVED; 4-term float use INDICATIVE |
| 3 | Kernel validation | **Drift 0:** matches the closed-form drift-free ν_j (31 App. A) to ≤ 1e-4 for r ∈ [1e-5, 60], j = 0, 1, 2, at k = 26 and k = 100. **Drift 1:** tr 𝔾^O equals the closed form 𝒢^O = e^{az₁}K₀(κr)/2πν to 1.5e-4; ∇ tr likewise to 3.3e-4; div 𝔾^O = 0 to 1e-11. The points checked include the wake. | INDICATIVE (float) |
| 4 | **E_H, 𝓜¹, k = 26, half-plane** | **1205** (δ = 1, worst normal–drift angle β = 90°). S (drift-free) gives 817, which reproduces 31's 819. | INDICATIVE |
| 5 | **E_H, 𝓜¹, k = 26, circle** | **1240** with 31-style functional-level distortion. The sure form, C_cmp·(\|z\| ≤ 2 part) + T₂ with C_cmp = 1.116 and T₂ = 160, gives **1626**. | INDICATIVE (geometry of the lemma PROVED in 31 §3) | **[RC-28: adopted C_cmp = 1.078; 1.116 is the conservative max form]**
| 6 | W-variation term | 0.121·e_sup, where e_sup is the whole-plane 𝓜¹ mass ∫\|k\|\|𝔾^O\|_F W_b on r ≤ 200, equal to 992. Term: **120**. | INDICATIVE |
| 7 | **Total, k = 26** | **E_H ≈ 1.36e3 (31-style); sure form ≤ 1.75e3.** | INDICATIVE |
| 8 | **Total, k = 100** | Half-plane 1952 (δ ≈ 0.01), circle 1998, sure form 2159. With +119: **≈ 2.12e3; sure form ≤ 2.28e3.** S gives 1856 (31: 1857). | INDICATIVE |
| 9 | Old ratio heuristic (31 §2.3) | It predicted ≈ 1.3e3 and ≤ 1.9e3 at k = 26. The direct values are 1.36e3 and 1.75e3, so the heuristic was right to about 5%. The whole-plane O/S mass ratio is 1.42 at k = 26 (exact quadrature; 31's FFT gave 1.36) and 1.08 at k = 100. | INDICATIVE |
| 10 | **Collar vs interior** | Collar ≤ 2.28e3·s over k ∈ {26, 100}, against the interior CZ entry c = 5.03e4. **The ratio is ≤ 0.045: the collar is not binding**, with a ×22 margin. Against the smallest interior c(k) ≥ 1.6e4 the ratio is ≤ 0.14. The e-block stays **4.68e3**. | INDICATIVE |
| 11 | arb version | The ingredients are listed in §5. None is done. | OPEN |

**Net effect:** 31 §0's "OPEN beyond the ratio scaling" becomes **computed (float)**. The new number is **E_H(𝓜¹) = 1.36e3 at k = 26 (≤ 1.75e3 in sure form), and ≤ 2.28e3 at k = 100.** Nothing downstream changes: 31 §4's ‖A‖ = 4.68e3 and target 6.2e-11 stand. **[RC-28: non-binding vs CZ interior only; 6.2e-11 superseded]**

---

## 1. Method

### 1.1 Heat representation [PROVED]
- The symbol of 𝔾^O is P(ξ)/D(ξ), with P = I − ξξᵀ/\|ξ\|² and D = λ + iξ₁ + ν\|ξ\|².
- λ = ikΩ is imaginary, and Re D = ν\|ξ\|² > 0 for ξ ≠ 0. So 1/D = ∫₀^∞ e^{−sD} ds, and e^{−isξ₁} is the shift by s e₁.
- Therefore 𝔾^O(z) = ∫₀^∞ e^{−λs}(P e^{νsΔ})(z − s e₁) ds, and P e^{τΔ} = g_τ I + ∇²ψ_τ with −Δψ_τ = g_τ.
- Radially, ψ_τ′(r) = −(1 − e^{−r²/4τ})/(2πr). Hence ∂_aψ = −x_a F(q)/(8πτ), with F(q) = ∫₀¹e^{−qt}dt entire and F^{(m)}(q) = (−1)^m γ(m+1, q)/q^{m+1}.
- **Integrand bounds for fixed z ≠ 0.**
  - As s → 0: q → ∞, and ∇^j∇²ψ tends to the Newtonian ∇^{j+2}Φ(z), which is bounded. g and its derivatives go to 0.
  - As s → ∞: \|z − se₁\| ~ s, and ∇^j E = O(s^{−2−j}).
  - So the integral converges absolutely, including at \|e^{−λs}\| = 1, and differentiation under the integral is legitimate. ∎
- **Note.** A representation via (λ + ∂₁)Ψ = Φ − ν𝒢 has a log/1/r singular integrand along the downstream axis. The heat form avoids that, which is why it was chosen.
- **Tail (claim 2).** This is repeated integration by parts. For s ≥ S = 80 and \|z\| ≤ 60, f is Newtonian plus Gaussian-small, and f^{(m)} = O((S − \|z\|)^{−2−j−m}).
  - Without the tail term, the far grid was truncation-dominated. The first run gave "O/S = 8, 28, 80" at r ∈ [30, 60]; those are the (60/20)^{2,3,4} truncation signatures. With the tail term the ratio is 1.000–1.0005.
  - That run was discarded.

### 1.2 Kernel tables [INDICATIVE]
- `scripts/collar_m1_kernel.py` builds the tensors symbolically (sympy with F as an abstract function, then lambdify with cse) and evaluates:
  - ν_j(r, θ) = \|k\|·‖∇^j𝔾^O‖_Frobenius, j = 0, 1, 2;
  - on r ∈ [1e-5, 60] (geometric grid) and θ ∈ [0, π] (the z₂ → −z₂ symmetry);
  - with the s-quadrature split as a log-trapezoid on [1e-16, 0.05], Simpson on [0.05, 80] with h ≤ 0.6/(2·0.52k) (≥ 12 nodes per period), and the IBP tail.
- Production grids:
  - k = 26: 80 × 37 (Ns = 4898);
  - k = 100: 70 × 37 (Ns = 14760).
- Beyond r = 60, the table uses ρ·ν_j^S (closed form), with ρ = max O/S on [30, 60] = 1.0005 / 1.0000. This rests on 𝔾^O = 𝔾^S(1 + O(1/(\|λ\|r))), from (λ + ∂₁)^{−1} = λ^{−1} − λ^{−2}∂₁ + … on the Leray part; the wake part is e^{−(Re κ − a)r}.

### 1.3 Functional and path lemma [formulas PROVED in 31; evaluation INDICATIVE]
- `scripts/collar_m1_EH.py` evaluates the 31 §2.1 functional
  Γ_∇(t; β) = ∫ min(ν₁(x−y) + ν₁(x−y*), 2t′μ₂(d_y)) W_b gain/min(1,t′) dy.
- The half-plane model has its inward normal at angle **β to the drift**, scanned over 12 values in [0, 2π). Around the circle every β occurs, so the sup over β is taken.
- **ν₁** is **direction-resolved**: the ray envelope sup_{r′≥r}, dilated by one θ-cell. The dilation covers interpolation and the ≤ 0.021 rad frame rotation of 31 §3.
- **μ₂** in the cancellation branch is the **direction-free** ray envelope. It is conservative, because it is the sup over the segment [y, y*].
- The polar grid about x runs to \|z\| ≤ 250 (as in 31's run1.py), with 560 × 720 nodes.
- The path lemma E_H = sup_{δ≤1}(2∫₀^δΓ̂ + δΓ̂(δ))/δ^α is evaluated by `scripts/collar_m1_post.py`. It uses the same fine-t method as 31 (log-interpolation, log-extrapolation below t = 1e-4, nonincreasing majorant on (0, 3]).
- **Circle, 31-style.** `cmp` mode puts the §3 distortions inside the functional.
- **Circle, sure form.** Γ^circle ≤ C_cmp·Γ^{hp, \|z\|≤2} + T₂, where:
  - C_cmp = max(D₁^dir, D₂^free)·1.0102·1.0204·1.0051;
  - T₂ = ∫_{2<\|z\|<200}(ν̃₁ + μ̃₁)W_b dz;
  - both come from `scripts/collar_m1_aux.py`.

## 2. Numbers [INDICATIVE]

### 2.1 Γ_∇(t) at the worst β (k = 26, Ω = 0.42)

| t | 1e-4 | 1e-2 | 0.1 | 1 | 3 |
|---|---|---|---|---|---|
| 𝓜¹, β = 90° | 1279 | 667 | 362 | 106 | 395 |
| S (31) | 1186 | 575 | 268 | 84 | 264 |

- The log slope is 132 per e-fold, the same as S: the singular part is model-independent.
- The O excess is concentrated at t ≥ 2, where there is no gain. Γ̂(1) = Γ(3) = 395 (S: 264).
- Over β, E_H(β) ranges from 1146 (β = 0, normal along the drift) to 1211 (β = 90°), a 5% spread.

### 2.2 E_H

| k | model | half-plane | circle (31-style) | circle, sure (C_cmp, T₂) | + W-var | **total (31-style / sure)** | δ* |
|---|---|---|---|---|---|---|---|
| 26 | S (check) | 817 | 840 (31) | — | 111 (31) | 951 / 1.29e3 (31) | 1 |
| 26 | **𝓜¹** | **1205** | **1240** | 1626 (1.116, 160) | 120 | **1.36e3 / 1.75e3** | 1 | **[RC-28: C_cmp 1.078 adopted; 1.116 conservative]**
| 100 | S (check) | 1856 | 1900 (31) | — | — | — | 0.01 |
| 100 | **𝓜¹** | **1952** | **1998** | 2159 (1.071, 134) | 119 | **2.12e3 / 2.28e3** | ≈0.01 |

Auxiliary constants (`collar_m1_aux.py`):

| k | whole-plane ∫\|k\|\|∇𝔾\|_F W_b, r ≤ 60: O / S | e_sup mass (r ≤ 200): O / S | T₂: O / S | D₁ (dir) | D₂ (dir-free) |
|---|---|---|---|---|---|
| 26 | 371.9 / 261.7 (1.42) | 992 / 982 | 160.0 / 132.4 | 1.077 | 1.040 |
| 100 | 465.2 / 431.7 (1.08) | 986 / 985 | 133.7 / 133.7 | 1.025 | 1.034 |

### 2.3 Convergence (k = 26 unless stated)

| check | change | effect |
|---|---|---|
| s-quadrature | h → h/2 and S 80 → 120 | max relative change in ν_j ≤ 9.6e-4 (k = 26) and ≤ 2.2e-4 (k = 100); E_H unchanged to 0.1 |
| r-grid | 50 → 80 radii (37 θ) | E_H 1205.8 → 1210.7 (0.4%) |
| θ-grid | 19 / 37 / 73 directions (50 r) | E_H 1269 / 1206 / 1174. The sequence decreases, with the steps halving (the one-cell dilation shrinks). The 37-grid value is conservative by ≈ 3–6% against the θ → ∞ limit (≈ 1.14e3). |
| t-integration | coarse trapezoid → fine interpolation | 1211 → 1205 |
| t < 1e-4 extrapolation | share of E_H | 0.3 (k = 26), 30 (k = 100, 1.5%) |
| functional reproduction | drift-free S through the same code | 817 / 1856, against 31's 819 / 1857; Γ(t) matches 31's table to the digit |

## 3. Conclusion
- The 𝓜¹ collar e-Hölder constant is **1.36e3 at k = 26** (31-style circle form, W-variation included). The sure comparison form gives **≤ 1.75e3**. At k = 100 the figures are **≤ 2.28e3** and ≈ 2.12e3.
- Against the interior CZ entry **5.03e4**, the ratio is ≤ 0.045. **The collar remains non-binding.** The e-block (4.68e3), ‖A‖, and the target (6.2e-11; working target 1e-12) are unchanged.
- The ratio heuristic of 31 §2.3 is confirmed to about 5% (central value) and was an upper bound in its ≤ 1.9e3 form at k = 26. At k = 100, 31 had no 𝓜¹ number; it is now 2.1–2.3e3.

## 4. Self-referee

| # | attack | outcome |
|---|---|---|
| R1 | "The IBP tail is an asymptotic series, not a bound." | The identity with remainder λ^{−M}∫e^{−λs}f^{(M)} is exact. Numerically, h/S doubling moves ν_j by ≤ 1e-3, and the drift-0 check at r = 60 (where truncation was worst) agrees to 1e-4. For arb, the remainder is bounded by \|λ\|^{−M}∫_S^∞\|f^{(M)}\| with explicit Newtonian majorants. **INDICATIVE; the fix for rigour is clear.** |
| R2 | "The drift-1 kernel is only validated through the drift-0 limit." | No. There are three independent drift-1 identities: tr 𝔾^O = 𝒢^O (closed form, 1.5e-4), ∇ tr 𝔾^O (3.3e-4), and div 𝔾^O = 0 (1e-11), at points including the wake (θ = 0, 0.02, 0.05) and upstream. The Leray part is tested through div = 0, and the scalar part through the trace. **Survives.** |
| R3 | "Direction resolution: ν₁ is interpolated between θ-nodes." | The lookup takes the nearest node of a one-cell-**dilated** ray envelope, which is conservative, and the θ-refinement sequence decreases. μ₂ is direction-free. **Survives (conservative, ≈ +5%).** |
| R4 | "β sampled at 12 values only." | E_H(β) is smooth, with a 5% total spread. The max at 90° and 270° is flanked by 1209–1210 at 60°/120°. A missed peak between samples is < 1%. **INDICATIVE.** |
| R5 | "Far field beyond r = 60 via ρ·S." | ρ is measured as 1.0005 on [30, 60], and the argument is 𝔾^O − 𝔾^S = O(\|λ\|^{−2}∇³Φ) on the Leray part plus an exponentially small wake. The \|z\| > 60 share of E_H is small: E_H with \|z\| ≤ 2 only is 1034 against 1205 in full at k = 26, and most of that difference is \|z\| ∈ [2, 60]. **INDICATIVE.** |
| R6 | "Small r < 1e-5: power-law extrapolation." | O/S → 1 as r → 0 (checked to 1e-4 at r = 1e-5). The t < 1e-4 region contributes 0.3 (k = 26). **Survives.** |
| R7 | "Is the half-plane functional with the 1-D reflection still valid for a non-radial kernel?" | The cancellation lemma (24 §1.2 item 4) is kernel-agnostic in its min(…, 2t′·sup_segment\|∇K\|) branch. The even-kernel refinement is not used. The reflection convention (Kelvin, mass-preserving) is 31 R9's, and its Z₀^Γ cost is unchanged. **Survives.** |
| R8 | "C_cmp uses D₁^dir = 1.077, which may be θ-grid noise." | Taking it anyway is conservative, and the sure form only matters as an upper bound. The 31-style value (1240) is the realistic one. **Survives.** |
| R9 | "W-variation uses the whole-plane e_sup cut at r = 200." | Same convention as 31 (916 there; 982 for S here with the exact kernel to 200). The 𝓜¹ value 992 is within 1% of S. **INDICATIVE.** |
| R10 | "k ∈ {26, 100} only." | E_H grows roughly like √k (31 §2.3), and for large k the O/S ratio → 1 (1.08 at k = 100). 31's min(velocity, CZ) argument covers every k: the collar is never worse than the interior c(k). **Survives, as in 31.** |
| R11 | "Runtime." | Kernel tables took 265 s (k = 26) and 445 s (k = 100) of wall time under a machine load of about 5. Each functional pass takes 40–90 s. All runs were under 10 min. |

## 5. What an arb version needs (OPEN)
1. **Kernel enclosures on (r, θ) cells.**
   - Evaluate the s-integral with acb integration (the integrand is elementary: exp, and F^{(m)} via ∫₀¹(−t)^m e^{−qt}dt, which is entire), split at s = 0.05.
   - Bound the IBP tail remainder explicitly.
   - Extend from nodes to cells with ν_j(z) ≤ ν_j(z₀) + \|z − z₀\|·sup_cell ν_{j+1}. This needs ν₃ for j = 2; the same code gives it with one more derivative.
2. **Near 0 (r ≤ r₀).** A proved bound ν_j^O ≤ ν_j^S(1 + C r) from the symbol difference P·iξ₁/(D_O D_S) = O(\|ξ\|^{−3}).
3. **Far field (r ≥ 60).** A proved ρ from the (λ + ∂₁)^{−1} expansion on the Leray part, plus the wake bound e^{−(Re κ − a)r}.
4. **Functional.** Upper sums on polar cells with the monotone envelopes, t-boxes (24 §5 item 2), β-cells via the one-cell dilation, and a proved A + B ln(1/t) form below t₀.
5. **Comparison constants.** D₁, D₂, T₂ and the e_sup mass from the same enclosures.

## Appendix — scripts (all float, INDICATIVE)
- `scripts/collar_m1_kernel.py K OM DRIFT NR NTH HFAC` — ν_j tables (npz; `COLLAR_OUT` sets the directory; `SMAX` sets the s cutoff). Drift 0 prints the closed-form check.
- `scripts/collar_m1_check.py` — drift-1 identities (trace, ∇trace, divergence).
- `scripts/collar_m1_EH.py TABLE NBETA [cmp] [zcut]` — Γ_∇(t; β) and E_H per β; saves the Γ arrays.
- `scripts/collar_m1_post.py LABEL GLOB C T2 …` — fine-t path lemma, sup over β, sure form C·Γ + T₂.
- `scripts/collar_m1_aux.py TABLE` — masses, e_sup, T₂, D₁, D₂, C_cmp.

The production tables live in the session scratchpad (not this folder): `nuO_k26_Om0.42_d1.0_n80x37_h1.0.npz`, `nuO_k100_Om0.42_d1.0_n70x37_h1.0.npz`.
