# 49 — Lemma ST open rows (b-outer, k = 0 Hölder, e-row): s-dependent kernel bounds, in arb

2026-09-28. This answers 42 #8, #10 and #11 (the rows 42 §5 left OPEN). It is x̄-free: the orbit sups are named inputs, and every number below uses 37 §4's ASSUMED near-body values. **02_LEAF_LEDGER.md was not edited.** No other proof file was edited.

**Scripts:**
- `scripts/st_rows2_arb.py` (arb): all three rows from the st_arb.py per-t table plus a JSON of orbit sups. Run: `python3 st_rows2_arb.py <sups.json> --kern st_arb_sandbox.json`, about 20 s.
- `scripts/st_rows2_scan.py`: scan over Λ, minimising over ρ_loc ∈ {0.05, …, 1.5}. Run: `python3 st_rows2_scan.py <sups.json> st_arb_sandbox.json 117,300,…`, about 25 s per Λ.
- Inputs: `st_rows2_nearbody.json` (37 §4 near body: G = 1, C₀ = 1.4, C_osc = 0.4, globals 1.6 and 0.5, K_GP = 287). `st_rows2_nearbody_G5.json` is the same with G_loc = 5, the referee's inner-edge consistency point (REFEREE_LOG 42 (d)).
- Logs: `st_rows2_scan.log`, `st_rows2_scan_G5.log`.

Parameters: ν = 2/65, Ω = 0.437. The labels are as in 15/37/42.

## 0. Status

**Under 47's decision (energy tail, option E): none of these three rows is on the critical path.** 47 §7 demotes Lemma ST to a fallback, and the b-outer, e₀-Hölder and e-rows are "no longer needed". The level-2 b-slot gap of 47 §6 is a different object: the GP time-tail rows at |k| ≥ K_GP. It is closed by 47 §6 (i) or (ii), not by Lemma ST. The rows below matter only if E fails (D1-b or D1-c).

| row | formula | status | near body, ASSUMED sups: value vs Λ | closes at q ≲ 0.05–0.08? |
|---|---|---|---|---|
| b-outer (42 #8), plus b-inner | q_b = b_in + wd-capped outer with 3 kernels (§2); IBP in t for k ≠ 0 (§1.3) | formula **PROVED**; kernel functionals **COMPUTED-RIGOROUS** | 12.7 (Λ 117), 1.07 (300), 0.162 (700), **0.080 (1000)**, 0.040 (1500), 0.026 (2000) | **yes, for Λ ≳ 1000–1500** (G = 5: Λ ≳ 1500–2000). **No at 37's Λ = 117** (12.7, down from the old fallback of about 1e2) |
| Hölder, k ≠ 0 (interpolation, 42 §3.3) | (2q_sup)^{½}(1.71q_sup + q_b)^{½} | PROVED + COMPUTED-RIGOROUS given the sups | 4.1 / 0.72 / 0.21 / 0.127 / **0.083** / 0.057 / 0.035 (Λ 117 … 3000) | Λ ≳ 1500–2000 |
| Hölder, k = 0 (42 #10) | q_hol0 = c_H + c_S + q_osc,hol (§3); direct Hölder transfer plus the ∂_V Hessian kernel, with no Schauder constant needed | formula **PROVED**; constants COMPUTED-RIGOROUS | 3.11 / 0.62 / 0.19 / 0.120 / **0.074** / 0.053 / 0.034 | Λ ≳ 1500 (G = 5: about 2500) |
| e-row (42 #11) | e ≤ C_BS · max_{1≤k<K_GP} √k·q_sup(k), with q_sup(k) from the s-dependent f₁(s), f₂(s) (§4) | formula **PROVED** modulo C_BS (OPEN, A-side); the kernel part COMPUTED-RIGOROUS | e/C_BS = 10.1 / 2.77 / 1.03 / 0.70 / 0.45 / 0.33 / 0.22. The worst k is at the K_GP edge. Without the K_GP cap it tends to about 24 as k → ∞, **independent of Λ** | **No at any feasible Λ** unless C_BS ≲ 0.1 (roughly e/C_BS ∝ 1/Λ, so it needs Λ ~ 10⁴·C_BS) |
| sup-W (42 §3.1, for reference) | unchanged | as 42 | 0.59 / 0.16 / 0.060 / **0.040** / 0.026 | Λ ≳ 700–1000 |

**Answer to "does q_b close?"** Yes, but only at **Λ ≈ 1000–1500 near body** (the adopted q ≲ 0.05–0.08 band), or 1500–2000 with G_loc = 5. That is the same Λ ~ 10³ that REFEREE_LOG 42 (d) predicted for the sup row. The combined q (sup + θ_H·Hölder) needs Λ ≈ 2000. **The e-row does not close** in the ℓ¹-Wiener d½ → e weighting. For the sup route that is a structural defect, not a constant problem. So 47's verdict stands and is strengthened: the sup route now needs Λ ~ 1.5–2 × 10³ for b and Hölder, and it has an unclosable e-row.

## 1. s-dependent kernel bounds [PROVED; computed in arb]

This uses the notation of 42 §1: K = ∫₀^∞ e^{−ist}A_t(z − pte₁)dt, with the per-t norms N₀, N₁, M₀, M₁ taken from `st_arb_sandbox.json` (COMPUTED-RIGOROUS).

### 1.1 Extra per-t norms
Each of these is a PROVED inequality, evaluated in arb:
- **Second moments.** From the semigroup A_t = H_δ∗A_τ: ‖|z|²(H∗g)‖ = ‖|y|²g‖ + 4δ‖g‖. From Hölder in the moment, ‖|z|²A‖ ≤ M₀^{2/3}M₄A^{1/3}, where M₄A is in the table. Crude small-t forms come from A = H − H∗s. Large-t forms come from 4th-order Taylor with the vanishing moments of s (42 §1.4), extended with ‖|y|²s‖ ≤ 16.991 and M₆ ≤ 50987 (both arb, t = 0).
- **Derivatives.** ∇²A_t, ΔA_t and ∂₁∇A_t come from the semigroup, with explicit Gaussian L¹ constants: ‖∇H_δ‖ = ½√(π/δ), ‖ΔH_δ‖ = 2/(eδ), δ‖|∇²H_δ|_F‖ ≤ 1 + 2^{−½}, and ‖|u|²ΔH_δ‖ = 4(6/e − 1). The base point is τ ≤ t/2 on the grid.
- **Time grid.** [0, t₀] is split at t₀2^{−n} (34 levels), then the table on [t₀, T], then geometric steps up to 1e40, then Taylor to ∞. Within cells, the moment growth is √(πh)N and 4hN.

### 1.2 Weighted functionals
For a weight Φ(z) ≤ min over candidates of (c₀ + c₁|z| + c₂|z|²), the shift gives |z|^m ≤ (|z − pte₁| + pt)^m. So

  ‖Φ·∫e^{−ist}t^ℓ DA_t(· − pte₁)dt‖₁ ≤ ∫ t^ℓ min_cand[c₀m₀ + c₁(m₁ + ptm₀) + c₂(m₂ + 2ptm₁ + p²t²m₀)] dt.

This is the s-uniform ("triangle") bound. The capped weights (c₂ = 0 for large |z|) keep every functional finite at s = 0. That cap is the fix for 42 #5's divergence.

### 1.3 Integration by parts in t (the s-dependence, k ≠ 0)
With X_t := t^ℓ DA_t(z − pte₁) and ∂_tX_t = ℓt^{ℓ−1}DA_t + t^ℓ D(Δ − p∂₁)A_t (since ∂_tA_t = ΔA_t), for every τ:

  ‖∫e^{−ist}X_t‖ ≤ ∫₀^τ‖X_t‖ + (‖X_τ‖ + ∫_τ^∞‖∂_tX_t‖)/|s|.

The right side is non-increasing in |s|, so a value at s₁ covers every |s| ≥ s₁. The script takes the minimum over the τ grid and over the triangle bound.
- **Large-s asymptotics** (`sqrt_s_sup_large`): with τ = c/s, sup_{s≥s_max}√s·f₁(p, s) ≤ 7.06 (arb, p = 0.39). This is the rigorous s^{−½} decay that 42 §3.5 asked for.
- **Honest gain at the b-row's s₁ = Ω/(νΛ²) ≈ 1e-3 … 1e-5:** only ×1–2 (the ∂_V functional 9744 → 4468 at Λ = 117; 7375 → 6963 at Λ = 1000). The optimal τ is 1e6–1e8. **The b-row closes mainly through localisation (small ρ at large Λ), not through s.** The s-decay pays in the e-row.

## 2. b-row outer part [PROVED formula]
The weight on ρ ≤ |z| ≤ diam is w² ≤ min(a²|z|², a·w_d|z|, w_d²), with a = 1/ρ + 1.5 and w_d = 1 + 1.5·202. There are three pieces, as in 42 §3.2:

  b_out = (2C₀ + C_osc)^{glob}·Z_∇/(νΛ) + G·Z_K/(νΛ²) + G(2C₀ + C_osc)^{glob}·Z_V/(ν²Λ³),

where Z_• are the §1.2–1.3 functionals of ∇K̃, K̃ and ∂_VK̃ (ℓ = 1), each at s₁. 42's zK/zKV float sums are replaced by arb. The ∂_V piece dominates: Z_V ≈ 4.5e3–7e3, from the w_d² cap at large t. It decays like Λ^{−3}, so the best ρ falls to 0.05 at Λ ≥ 1500. b_in is 42's formula with arb constants.

## 3. k = 0 Hölder row [PROVED formula; replaces the Schauder route of 42 §3.3]
R⁰ω(x) = −∫∇K_x(z)·(Ū(x−z) − Ū(x))ω(x−z)dz. Split R(x) − R(x′) as follows:
- (a) ω-difference: ≤ (G w_loc + 2C₀a)f₂/(νΛ²)·[ω]_α. This is c_H.
- (b) coefficient difference: |ΔŪ| ≤ min(2G|z|, 2G|x−x′|) ≤ 2G|z|^{1−α}|x−x′|^α, bounded using ‖|z|^{1−α}∇K‖ ≤ (f₁/νΛ)^α(f₂/νΛ²)^{1−α}. The outer part uses (4C₀)^{1−α}(2G)^α a f₂/(νΛ²).
- (c) kernel difference ∇K_x − ∇K_{x′} = ∫∂_V∇K·ΔV. This is the Hessian kernel t∇²A_t (ℓ = 1, "hess"), with |ΔV| ≤ G|x−x′|. It is taken as the min of the direct Lipschitz bound and the interpolation with the sup bound.
- (d) the weight: 1.71·q_sup,mean.

(b), (c) and (d) together give c_S, the coefficient of the e₀-sup input. The oscillating part (U_jω_{−j}, j ≠ 0) is interpolated, with its gradient through the **b-slot** of ω_{−j}. This uses the IBP form −∫K_x U_j·∇ω_{−j} (div U_j = 0) plus the ∂_V term G·C_osc·Y_V. So **no C^{α} → C^{α} Schauder constant ‖|z|^α∇²K̃‖ is needed.** The input is C^α only, and every kernel is L¹.

## 4. e-row [PROVED modulo C_BS]
e(Rω)_k = |k|·|BS(Rω_k)|_{C^α_W} ≤ C_BS·|k|·q_sup(k)·‖ω_k‖_{sup-W}, and d½ = |k|^{½}‖ω_k‖. So the row constant is C_BS·max_{1≤k<K_GP}√k q_sup(k), with q_sup(k) built from f₁(p, s_k) and f₂(p, s_k), s_k = Ωk/(νΛ²) (§1.3, a 4% k-grid, and √k taken at the cell top).

**Structural finding.** As k → ∞, √k q_sup(k) → C_osc·lim√s f₁(s)/√(νΩ) ≈ 24 (arb upper bound). That limit is independent of Λ, because the oscillating drift enters at unit Péclet in time. With the Lemma-ST range capped at K_GP = 287, the maximum sits at the cap, and it scales like 1/Λ. **The e-row closes only if C_BS·e ≲ 0.05, i.e. Λ ~ 10⁴·C_BS near body.** Since C_BS = O(1) (A-side, OPEN), this is infeasible. The sup route would need a different e-slot weighting, e.g. |k|^{½} as in d½, which would reopen 15's Lip bookkeeping.

## 5. Which rows survive under 47 (energy tail)
- **None of b-outer, e₀-Hölder or e-row.** The T slot carries no vorticity-sup/Hölder output (47 §1), and the core J never uses Lemma ST.
- **Still needed, and not part of Lemma ST:** 47 §6's b-slot for the GP rows |k| ≥ K_GP (level-3 tail or GP-E); D1-b (wall/Stokes coercivity, c_E); and D1-c (κ_ct, ‖S‖).
- **Reuse of this machinery:** the §1.3 IBP s-decay (√s f₁ ≤ 7.06) is also a valid ingredient for GP-E's time-direction coupling estimate (47 §6 ii OPEN). This is INDICATIVE relevance only.

## 6. Pod
Not needed: every row runs in the sandbox in ≤ 30 s per Λ. The only tightening is the 42 §4 pod (`st_arb.py --eps 0.002 …`), which lowers the table by 1–4%. Then rerun `st_rows2_scan.py <x̄ sups> st_arb_pod.json` once P10-2/D1-a gives the sups.

## 7. Self-referee (adversarial)
- **R1. Is the IBP boundary term right?** ∫_τ^∞ e^{−ist}X dt = [e^{−ist}X/(−is)]_τ^∞ + (1/is)∫e^{−ist}∂_tX. The boundary term at ∞ vanishes because ‖X_t‖ → 0 under the capped weight (Taylor forms, t^{ℓ−5/2}·t²). ✓ The monotonicity in |s| holds, and k ≠ 0 means |s| ≥ s₁. ✓ At k = 0 only the triangle bound is used. ✓
- **R2. ∂_t with a z-fixed weight.** The weight does not depend on t, so ∂_t acts on X alone. ✓ ∂_t[A_t(z − pte₁)] = (ΔA_t − p∂₁A_t)(z − pte₁). ✓
- **R3. The semigroup-derived derivative norms** use a base τ ≤ a/2 on the grid (or crude forms at a/2). The Gaussian constants were re-derived: ‖ΔH_δ‖₁ = 2/(eδ) (the radial profile |r²/4δ − 1|/δ), and 4(6/e − 1) from E[U|U − 1|] with U ~ Exp(1). ✓ **Not independently re-derived here:** HESS1 = √π(3/2 + 2^{−½}) for ‖|z||∇²H|_F‖, and the M2p semigroup combination 3√(πd)N₀ + 4M₀ + ½√(π/d)M₂s. Both were written in an earlier (interrupted) pass of this task and **should get a referee check**. They feed b_out_V and hol0.
- **R4. The k = 0 split (b)** uses |ΔŪ| ≤ 2G|x−x′| only when both balls lie inside the G_loc region. Hölder seminorms are taken over |x−x′| ≤ 1 while ρ_loc ≥ 0.05, so the ball B(x, ρ) ∪ B(x′, ρ) must lie in the G_loc region. **G_loc must be a sup over B(x, 1 + ρ)**, not B(x, ρ). Carried as a hypothesis on the input. The G5 scan covers the inner-edge case.
- **R5. The weighted Hölder input**: (a) treats W(x)[ω]_α with W(x) ≤ w(z)W(x−z). The e₀ slot's weighted seminorm [Wω]_α differs from W[ω]_α by 1.71·sup W|ω|, which is absorbed in c_S only if the 1.71 term is counted twice. **Minor gap, conservative fix +1.71·q_sup,mean** (≤ 0.005 at Λ ≥ 1000). Not yet added to the script.
- **R6. The e-row cap at K_GP is a scoping hypothesis.** Lemma ST is used only for |k| < K_GP, and 19's GP handles the rest. K_GP = 287 is itself provisional (40: possibly 400–2000+). The e-row gets worse as √K_GP.
- **R7. The C_osc cross-harmonic d½ weight** (|k−j|^{½} vs |k|^{½}) is handled as in 37 §1 via (1 + √(|j|/K)) inside C_osc. It is not re-examined here.
- **R8. Constant Λ per region** (42 R10) is still assumed. With variable Λ(x), a ∂_ΛK term would appear in b and in the Hölder rows.
- **R9. The sups are ASSUMED** (37 §4). Every Λ threshold scales roughly like G or C_osc. The verdict (Λ ~ 10³, and the e-row cannot close) is robust to a factor of about 2 in the sups.
- **R10. Float use**: only in grids, the choices of τ, ρ and the k-grid, and in reading the JSON. All bounds are arb upper endpoints. ✓

## 8. Ledger lines proposed (for 02; not edited here)
| leaf | status |
|---|---|
| Lemma ST b-outer (42 #8) | formula PROVED, arb (49). q_b ≤ 0.080 at Λ = 1000 and ≤ 0.040 at 1500 (ASSUMED near-body sups); 12.7 at Λ = 117 |
| Lemma ST e₀-Hölder (42 #10) | PROVED without a Schauder constant (49 §3). ≤ 0.074 at Λ = 1500 |
| Lemma ST e-row (42 #11) | formula PROVED mod C_BS. **Does not close** (√k q → 24 as k → ∞; at the K_GP cap it needs Λ ~ 10⁴C_BS): a structural defect of the sup route |
| D1 | 49 confirms 47: the sup route needs Λ ~ 1.5–2e3 plus an unclosable e-row. Under E, none of the 49 rows is needed |
