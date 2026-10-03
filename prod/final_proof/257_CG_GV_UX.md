# 257 — C_g with the exact Oseen kernel (+drift, iΩ, x = R₀ strip); G_V (Lemma V′); inf Ū_x on U; 250 §5–6 rewritten

Inputs: 237 §3, 248 §4.2 (C_g = 4.51 heat model, IND) + Referee; 250 §§2–6 + Referee R2/R4; 251 §2 (barrier on U, harmonic lemma, a_U OPEN);
215 (Oseenlet cert, DLMF 10.40 enclosures); 223 §1. ν = 2/65, a = 1/(2ν) = 16.25, R₀ = 200, β = 13. D enters only §3: quoted as a function of D and at
D ∈ {1.3635, 1.36, 1.4557, 1.47} (253 interval [1.36, 1.47]). C² cut: not involved (the cell cutoffs here are analysis devices, sin² ramps, C^{1,1}).
Scripts `scripts/a257/`: `cg257.py` (kernel integrals + representation self-test), `opt257.py` (cell search), `ux257.py` (mpmath). All float/mpmath,
single thread, `OMP_NUM_THREADS=1 python3 opt257.py 13 1 0 0.2` (≈4 min), `python3 ux257.py` (≈1 min).

## 0. Summary
| # | item | status | key number |
|---|---|---|---|
| 1 | C_g for L = Ū·∇ − νΔ (+iΩ) on the backward cell, ν∂ₓ² exact (Oseen kernel), drift absorbed | **CLOSED as a lemma; constant IND** (float quadrature, self-test 7e-4) | total cell factor **T = 210** (τ = 0) / **293** (τ = 1) at δ = 0.2, Ω = 0.5 ⇔ C_g-equivalent **5.94 / 8.29** (heat model 4.51); threshold **ln B < 64.28 / 64.11** (+0.81 with arb E_max) |
| 1s | x = R₀ strip (now width L_b = 0.1, was 0.19) | **REDUCED** to two interior weighted rows K_in, M_in on the lens R₀ − 0.1 ≤ x < R₀ | M ≤ T·max(K, K_in) |
| 2 | G_V (Lemma V′, gradient of the Lemma-V barrier regime) | **CLOSED as a lemma; constant IND**; inputs C_V, S_V, sup\|Ū − e₁\| ≤ 0.09 (REDUCED, 250 §4) | \|∇Ω̄\| ≤ (**282.7**·C_V + 3.43·S_V)·e^{−13d} on {d ≥ 5}; upstream source ≤ 1.3e-27·U_up·C_V |
| 3 | inf Ū_x on U (and on all of r ≥ R₀) | Oseenlet part **CLOSED** (analytic from 215's DLMF enclosures; grid 0.4 % below); w_A part **OPEN** (a_U) | **inf Ū_x ≥ 1 − 0.112925·D − a_U** = 0.84603 − a_U (D 1.3635), **0.83400 − a_U (D 1.47)** |
| 3′ | consequence for M″'s u_* = 0.834 | **fails at D = 1.47 for any a_U > 0**; recommend **u_* = 0.80** (needs a_U ≤ 0.046 / 0.034) | k = 1 factor 3.48 → 3.63 (safe), 1.42 → 1.48 (IND) |
| 4 | 250 §5–6 rewritten (backup `.bak_v56`) | **DONE**: negative finding retracted; condition r w₂² ≤ 2ν(a − \|w₁\|) holds in the wake; obstruction = θ = π trace (OPEN) | margin ×30 (Oseen) / ×4.4 (bootstrap) at β′ = 8 |

## 1. C_g with the Oseen corrections
### 1.1 Set-up: use the exact Oseen kernel, not the heat kernel
L₀ := ∂ₓ − νΔ (**includes ν∂ₓ²**). Fundamental solution Φ = (a/π)e^{ax}K₀(ar), L₀Φ = δ (same g as 193/215). Full operator L = iΩ + Ū·∇ − νΔ,
Ū = e₁ + δ, div δ = 0. So L₀k = f − δ·∇k − iΩk. Cutoff χ(q) = c(z), z = p − q, supported on the **backward** cell z_x ∈ [−h_f, L_b], |z_y| ≤ ρ
(z_x > 0 ⇔ q upstream of p; Φ is concentrated there), c = 1 near 0. Representation + one integration by parts on the −2ν∇χ·∇k term:
  ∂_jk(p) = ∫∂_jΦ(z)χ(f − δ·∇k − iΩk) + ∫k[∂_jΦ(z)(−c_x + νΔc)(z) + 2ν(∇∂_jΦ)(z)·∇c(z)].
Self-test (`cg257.py`, k = sin(3x+.3)cos(5y+.2)): both forms reproduce ∇k(0) to 7e-4 relative (quadrature error of the ramp kinks).
### 1.2 Weighted absorption
Hypotheses: |k| ≤ K e^{−βd}, |f| ≤ S e^{−βd}, M := sup e^{βd}|∇k| < ∞ (qualitative a priori; true for the smooth solution with Lemma T decay —
not re-proved here), δ̄ := sup|δ| on the cells. d = r − x is **convex**, so d(p) − d(q) ≤ ∇d(p)·z **exactly** (no curvature term); with
|∂_yd| ≤ a_y, ∂ₓd ∈ [−τ, 0]: weight w(z) = exp(β(a_y|z_y| + τ·max(0, −z_x))). Then
  **M ≤ [K(I₁ + I₂ + ΩI₃) + S·I₃] / (1 − δ̄I₃)**,  I₁ = ∫w|∇Φ||−c_x + νΔc|, I₂ = 2ν∫w‖∇²Φ‖_op|∇c|, I₃ = ∫w|∇Φ|c.
Cell factor T := (I₁ + I₂ + ΩI₃)/(1 − δ̄I₃) replaces e^{βρ}C_g/ρ = 159.3 of 248 (C_g = 4.51, ρ = 1/13). C_g-equivalent := T/(13e).
### 1.3 Numbers (β = 13, a_y = 1 (conservative, any θ); polar Gauss–Legendre, n_θ = 1600; cell search 108 shapes, best at the grid edge — T is an upper bound for that shape, not a minimum)
| τ (= sup(1 − x/r) on the cell) | shape L_b, h_f, ρ (ramp fractions .95/.9) | I₁ | I₂ | I₃ | T (δ̄=0, Ω=0) | T (δ̄ = 0.155 / 0.167 / 0.2, Ω = 0.5) |
|---|---|---|---|---|---|---|
| 0 (backward cell, 237's regime; forward part free) | 0.1, 0.3, 0.09 | 48.59 | 75.12 | 2.029 | **123.7** (heat 159.3) | 182.0 / 188.7 / **209.9** |
| 1 (fully conservative: any forward slope) | 0.1, 0.12, 0.09 | 66.38 | 98.20 | 2.172 | 164.6 | 249.8 / 260.0 / **292.9** |
- δ̄ = 0.155 / 0.167 is the certified Oseenlet |e₁ − Ū| bound on r ≥ 200 at D = 1.3635 / 1.47 (215); δ̄ = 0.2 leaves room a_U + sup|w_A| ≤ 0.033.
  Absorption needs δ̄I₃ < 1: 0.41–0.43 at δ̄ = 0.2. Ω = 0.5 ≥ πSt covers the k = 1 mode (ikΩ term as a zeroth-order source; k = 0: Ω = 0).
- **Threshold** 2 ln B − 133.9 + ln T < 0: **ln B < 64.28** (τ = 0, δ̄ = 0.2), **64.11** (τ = 1); arb E_max −135.52 adds +0.81 ⇒ 65.09 / 64.92.
  vs heat model 64.41. The Oseen corrections cost ≤ 0.3 in ln B; 237's C_g ≤ 10 budget (C_g-eq 5.94 / 8.29) holds.
- Why the heat model was pessimistic at δ̄ = 0: the exact kernel already contains ν∂ₓ², which the heat model treated as an O((ν/ρ)²) = 0.16 defect.
### 1.4 The x = R₀ strip
With L_b = 0.1 the backward cell leaves x ≥ R₀ only for x_p ∈ [R₀, R₀ + 0.1] (was 0.19). No boundary is involved: k is the true solution on both
sides. The same formula holds with K, M replaced by max(K, K_in), max(M, M_in), where
  K_in := sup_{R₀−0.1 ≤ x < R₀, |y| ≤ y_p+ρ} e^{β(r−x)}|k|,  M_in := same for |∇k|  (interior orbit / NK-ball rows on the lens; e^{β(r−x)} ≈ e^{βνη²/2} in the wake).
**REDUCED** to those two rows (237's "trace datum m₀, Gaussian by φ₁(τ₀) = 0" is the natural source; not computed here). M_in can be dropped by
applying the representation at interior points too (cells lie in the orbit domain), at the cost of K_in on a lens of width 0.2.
### 1.5 Status
CLOSED as a lemma (representation, convexity weight, absorption) given M < ∞; constant **IND** (float quadrature; arb version = same integrands,
smooth away from z = 0 where the polar Jacobian removes the |z|^{−1} singularity of ∇Φ; ∇²Φ only meets ∇c, which vanishes near 0). Strip REDUCED.

## 2. G_V — Lemma V′ (gradient on the Lemma-V barrier regime)
Setting (250 §3): Ū·∇Ω̄ − νΔΩ̄ = g_R, |Ω̄| ≤ C_V e^{−βd} (Lemma V), |g_R| ≤ S_V e^{−βd}, d = r − x, region {d ≥ 5, r ≥ R}. There ∂ₓd = x/r − 1 ∈ [−2, 0],
|∂_yd| ≤ 1 ⇒ a_y = 1, τ = 2 (forward slope up to 2 on x ≤ 0). Same lemma as §1.2 with Ω = 0:
| δ̄ = sup\|Ū − e₁\| | I₁ | I₂ | I₃ | **G_V** (coefficient of C_V) | coefficient of S_V |
|---|---|---|---|---|---|
| 0.09 (250 §4 hypothesis; true ~1.1e-3 off-wake) | 84.47 | 131.48 | 2.623 | **282.7** | 3.43 |
| 0.2 | | | | 454.3 | 5.51 |
**Lemma V′:** |∇Ω̄| ≤ (282.7·C_V + 3.43·S_V)e^{−13d} on {d ≥ 5, r ≥ R}, given Lemma V's bound on the cell neighbourhood (cell diameter ≤ 0.35 ⇒
{d ≥ 4.3, r ≥ R − 0.35}) and M < ∞. Cell L_b = 0.1, h_f = 0.12, ρ = 0.09.
Upstream source (250 §3): ∫_{−∞}^{R−5}σ ≤ U_up·G_V e^{−65}/13 ≤ **1.3e-27·U_up·(C_V + 0.012 S_V)**. Negligible.
Status: **CLOSED as a lemma, constant IND**; inputs C_V (Lemma V constant, V1/V2 REDUCED), S_V (e^{−βd}-weighted Reynolds source upstream ⇐ Prop U with
β′ = β, REDUCED), δ̄ ≤ 0.09 on {x ≤ 0} (base-flow sup, REDUCED — the Oseenlet part is ≤ 1.1e-3 there, w_A part = a_U-type, OPEN).

## 3. inf Ū_x on U = {r ≥ R₀, x < R₀}
Ū_x = 1 − u_{D,x} + w_{A,x}. **Signed** x-component, not |u_D| (|u_D| ≤ 0.1137·D is 215's bound and is weaker).
### 3.1 Oseenlet part (CLOSED)
215's variables: √r·u_x/D = C·[E(p₀ + p₁c) − c·q], C = 0.804094, z = ar, y = z(1−c), E = e^{−y}; U ⇔ y > a(r − R₀).
- p₁ > 0, c ≤ 1 ⇒ E(p₀ + p₁c) ≤ e^{−y}P(z), P(z) := 2 + 1/(4z) + 9/(128z²) ≥ p₀ + p₁ (DLMF 10.40(ii), ℓ = 2; 215).
- −cq = −q + (y/z)q. At fixed z, e^{−y}P − q + yq/z is convex in y with endpoints y = 0 (P − q) and y = 2z (q) ⇒ max = P − q.
- r > R₀: y ≥ aΔ, Δ = r − R₀; the value is decreasing in aΔ while aΔ ≤ 13 and ≤ q + 2e-6 beyond; with the z-dependence of q:
  sup ≤ P(z₀) − q(z₀) + 1.5q(z₀)/z₀, z₀ = 3250 (and r^{−½} ≤ R₀^{−½}).
- **sup_U u_{D,x} ≤ 0.112925·D** (mpmath: C·1.986081/√200). Grid (exact Bessel, r ∈ [200, 1000], 2000 θ): 0.112470·D, attained at the corner
  x → R₀⁻, y → 0⁺ (the wake crossing x = R₀). The same bound covers all of {r ≥ R₀} (on x ≥ R₀ the sup is again the r = R₀ axis point).
| D | sup u_{D,x} ≤ | inf(1 − u_{D,x}) ≥ |
|---|---|---|
| 1.36 | 0.15358 | 0.84642 |
| 1.3635 | 0.15397 | **0.84603** |
| 1.4557 | 0.16438 | 0.83562 |
| 1.47 | 0.16600 | **0.83400** |
### 3.2 w_A part (OPEN)
**inf_{r≥R₀} Ū_x ≥ 1 − 0.112925·D − max(a_U, sup_{x≥R₀}|w_A|)**, a_U = sup_U|w_A|.
- Harmonic piece (251 §2.3, CLOSED lemma, K_P IND): |h| ≤ 2.766·h_∂/W ≤ 0.195·h_∂ on U; h_∂ needs the interior a₀^W row on r = R₀ (229: C_u^W = 63 × G,
  no number yet) plus the trace of K∗(ω_A1_D) — **OPEN**.
- Biot–Savart piece K∗(ω_A1_D): **OPEN** (251 R11). Checked here: the pointwise kernel does not rescue it — with |ω_A| ≲ e/W only,
  ∫|ω_A|dy over a column x ≳ e·√2·log x, and ∫(log x)/x dx diverges; the dipole cancellation (243 §1.1) or the Gaussian η-decay of ω_A is required.
- 254-style split (w_A = w_R + w_res, w_R = explicit Oseen response to −curl⟨u′·∇u′⟩ from x̄): would make the dominant part of a_U a quadrature
  (POD, needs the R = 200 k ≠ 0 exterior field — 223 row "k ≠ 0 exterior OPEN") and w_res residual-sized. Not done here.
### 3.3 Consequence for Lemma M″
| u_* | a_U allowed (D = 1.3635) | (D = 1.47) | k = 1 factor safe / IND (250 §6) |
|---|---|---|---|
| 0.834 (242/250) | 0.012 | **none (−2e-7)** | 3.48 / 1.42 |
| 0.82 | 0.026 | 0.014 | 3.54 / 1.44 |
| **0.80 (recommended)** | 0.046 | 0.034 | **3.63 / 1.48** |
| 0.75 | 0.096 | 0.084 | 3.87 / 1.58 |
M″ holds for any u_* > 0; the choice only moves the factor 1/u_*. **Status: Oseenlet part CLOSED, a_U OPEN ⇒ hypothesis REDUCED to a_U ≤ 1 − 0.112925·D − u_*.**

## 4. 250 §5–6 rewritten (done in 250, backup `250_MPRIME_UPSTREAM.md.bak_v56`)
- Retracted: "|w|²r ≤ 2aν, wake 4.81 ≫ 0.0615". Exact: −w·∇d = w₁t − w₂y/r, |y/r| ≤ √(2t) ⇒ **r·w₂² ≤ 2ν(a − sup|w₁|)**.
- β′ = 8 (a = 0.508): RHS 2.17e-2 (D 1.3635) / 2.10e-2 (D 1.47, |w₁| ≤ 0.166); LHS 7.2e-4 (Oseen r|w₂| ≤ 0.38) / 4.8e-3 (bootstrap r|w_{A,2}| ≤ 0.6) ⇒ holds.
  β′ = 13 (a = 0.2): RHS 2.8e-3 / 2.0e-3 — Oseen part passes, bootstrap fails. sup|w₁| again contains a_U (§3).
- The drift therefore permits the Gaussian-rate barrier in the wake: |ω_k|² ≲ e^{−β′νη²}, β′ν = 0.246 > β_H = ⅛.
- Obstruction (stated): the datum on r = R must be ≤ Me^{−β′(R−x)}, i.e. e^{−2β′R} = e^{−3200} at θ = π; the source must be e^{−β′d}-weighted too.
  Trace-localised variant (parabolic wake region s ≤ s₀ + 251's polynomial barrier outside): one line, not done; gives Gaussian decay only for |η| ≤ √(2s₀/ν).
- §6: factor table gains a u_* = 0.80 column; the tail paragraph now names the trace (not the drift) as the obstruction. §0 row 5 / §7 of 250 were not
  edited (scope: §5–6); §5 states that it supersedes row 5.

## 5. What remains
1. a_U = sup_U|w_A| (and sup_{x≥R₀}|w_A|): OPEN — Biot–Savart piece on U (dipole cancellation or the w_R/w_res split); h_∂ needs the a₀^W row. Decides u_*.
2. Strip rows K_in, M_in on the lens R₀ − 0.1 ≤ x < R₀ (interior weighted sups of k): REDUCED.
3. Lemma V inputs C_V, S_V and δ̄ ≤ 0.09 upstream: REDUCED (unchanged from 250).
4. arb re-run of I₁, I₂, I₃ (turns T, G_V from IND to CLOSED): light, not done; POD not needed.
5. Gaussian η-decay of ω_k: OPEN, obstruction = θ = π trace (250 §5 as rewritten).
No doc other than 257 and 250 §5–6 was edited.

## Referee 257/258/259/260
(Hostile referee, round v56. Reruns: `ux257.py`; `c1_260_arb.py 30`, `cchi260_arb.py`, `sweep260.py 0.4355` (CUT=5); `bound258.py B|D 120`; and a combined bound (scratchpad/bound_ref258x259.py = bound258 with 259's k259 cover in ZARB NU). All reproduce the printed digits unless stated.)

**257**
- R1 (gap, C_g). §1.2 absorption assumes M = sup e^{βd}|∇k| < ∞ a priori. "True for the smooth solution with Lemma T decay" is not proved: Lemma T is a bound on k, not on ∇k. The fix is standard: run the same representation with a truncated weight min(e^{βd}, N) (or β−ε), where M_N is finite by interior regularity, and let N → ∞. Nothing in the doc does this. **C_g stays REDUCED (M < ∞ lemma missing) + IND**, not "CLOSED as a lemma". The same applies to G_V (Lemma V′).
- R2 (τ). §1.3 gives T only for τ ≤ 1. On U near θ = π, ∂ₓd = −2, so τ = 2. If C_g is used on all of r ≥ R₀ and not only on 237's backward-wake regime, the τ = 2 row is needed. That row exists in opt_13_1_2_0.09.log: T = 457 at δ̄ = 0.2 (C_g-eq 12.9, **above 237's ≤ 10 budget**), and 386.7 at δ̄ = 0.167. The doc must state that the C_g application region has τ ≤ 1.
- R3. δ̄ in the absorption includes a_U (OPEN), so T is conditional on a_U + sup|w_A| ≤ 0.033.
- R4 (inf Ū_x). Reproduced: 0.112925·D, and 1 − sup = 0.8340002 at D = 1.47. Nit: the allowed a_U at u_* = 0.834 is **+2.3e-7**, not −2e-7. The conclusion stands anyway: u_* = 0.834 is dead at D = 1.47, and u_* = 0.80 is the right choice. The Oseenlet part is CLOSED. The x ≥ R₀ claim is argued by r^{−½} monotonicity plus the r ≤ 1000 grid; acceptable.
- R5 (250 rewrite). Re-derived: L e^{−β′d} = β′e^{−β′d}[(1−2νβ′)t − w·∇d + ν/r], |∇d|² = 2t, Δd = 1/r. With the worst sign of w₁, minimising over t gives exactly r w₂² ≤ 2ν(a − |w₁|). The numbers check (8 → a = 0.5077; 7.2e-4 = 0.38²/200). The retraction is correct. The obstruction (the trace at θ = π) is correctly identified. §0 row 5 of 250 is still not edited, so there is an internal inconsistency until it is.

**258**
- Reproduced: bound258 B 120 → 1.8970 (×1.031); D → 4.0414. The precision ladder is sound in principle, because every accepted value is the upper endpoint of a finite ball. y_S point 0.27718 and cover 0.2819: accepted, **CLOSED at the grid + Lemma K under k244 H1–H4**. m ≥ 1 y_S at CUT = 5 is not run (IND, non-binding).

**Consistent band (258 y_S CUT = 5 + 245 m ≥ 1 cells + 259 N_U cover)**. This combination replaces both 258's and 259's band tables.
| K | 120 | 129 | 130 | 135 | 136 | 137 | 138 | 140 | 145 |
|---|---|---|---|---|---|---|---|---|---|
| B x·y | **1.544** | | 1.136 | 0.990 | 0.965 | 0.940 | | 0.869 | 0.771 |
| D x·y | **3.429** | 2.544 | **2.467** | 2.129 | 2.070 | 2.013 | **1.959** | 1.852 | 1.628 |
- B: margin **×1.157 (2.0) / ×1.310 (2.5)**. 259's 1.512 / ×1.170 used the CUT = 3 y_S and is superseded. **REDUCED** (pol_k16 stand-in, x_S, FARG/FARU, T/K float).
- D: ≤ 2.0 from **K = 138**, ≤ 2.5 from **K = 130**. **OPEN on [120, 137]**. The D m = 0 values are still 233-heuristic scaled.
- Binding: in B at K = 120 the ext N_U^ = 6.4859 is **set by the m ≥ 1 cell (6.486)**, not by m = 0 (6.4832). Any further m = 0 N_U work buys nothing in B until ext m ≥ 1 is tightened. This confirms 259 §4's heuristic, now on 245's cells.

**259**
- Lemma 259.1: re-derived. Cov(A(η)) = δ/L + 2L min(τ, τ′) + 1 a.e. (cross term 1_{τ<τ′} + 1_{τ′<τ}). diag(w²) ≤ μ² gives the PSD bound. The independence of the in-part and the S-part rests on the disjoint white-noise supports, which is fine. **PROVED.**
- Lemma 259.3: the "degree ≤ 5" claim for ph′ and 2ph + τph′ is taken from the code, not re-checked.
- Lemma 259.2: the dominant piece is 2μ sup|ph|/L (continuous spectrum). Correct, and honestly flagged.
- Ext 6.4567 / cover 6.4832: accepted as **CLOSED under H1–H4**. E_U = 1.85 is still added in full.
- The λψ cancellation (§3) is **IND only**. The sign bookkeeping is admitted unverified, and "drop the white part → 4.179" is not a bound. Its payoff is capped (B 1.456, D at K ≈ 135 per 259's own estimate) because ext m ≥ 1 binds. Low priority.
- The "ext m ≥ 1 N_U binding" item is now confirmed on 245's cells (see above) and is no longer merely a heuristic.

**260**
- Reproduced: c₁ = [1.34647429487 ± 3.1e-12], ‖Π₂‖ 1.502017, C_χ 4.79775 / 1.36497, and the sweep K* 1.3942e6 / 2.1702e6 (and 2.12e6 / 3.32e6 at 2.0). Rows match.
- Checked e₁: σ* = b/(c² − 1) = 0.579 gives e₁² = 14.17, e₁ = 3.764 ✓.
- c_ee = 12.04 being uncounted in 249 is a **genuine undercount** of 249's K*. It costs ×1.05.
- ρ_b split: correct. The split is exact by linearity, and 105's 1_{r<ρ_b} / 1_{r≥ρ_a} double-counts the ramp. **The 105 edit IS needed**, but it is a choice, not uniqueness: a ρ_a split is also legitimate (with no rank-one c_ee, and an e-row on the inner piece). ρ_b is fine because its constants are now certified.
- **Blocking:** the E_ee^tail flux/Ω slot on r ≥ 50 is OPEN (there is no sup-level N(u₂) in the chain). Every K* is conditional on it. Of the two routes, (ii) (an L² slot on the leakage band) is the cheaper one, but it touches Theorem N. The street beyond 200 (S1) is still an assumption.
- Minor: sweep260's Δw includes the 4.6097 loc slot in all variants, including "no c_ee". This is harmless, but the table label should say so.
- Status: the constants are **CLOSED**. K* is **REDUCED + OPEN (flux slot)**. The low band is 120 ≤ K < 2.17e6 (W0).
