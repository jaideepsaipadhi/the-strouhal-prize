# 132 — Item 1 (k ≥ 1 exterior): 113's ū₁-transport reference, redone in the 12/83 weighted sup norm, with pressure, on the real Re = 65 orbit

2026-09-29, round v27. Owned: this doc, `scripts/ek1_*.py`, and `scripts/ek1_*.{log,jsonl,json,npz}`. Nothing else was edited. All numbers are **float, IND**.

**Inputs:**
- The mean flow and harmonics are from `/root/cyl/dnsval/pol_k16.npz`, at Ω = 0.441435 (the real value, not 0.4363).
- Norm: 12 §2.2, N(v) = sup W|v| with W² = (1+r)(1+r−x₁); SPLIT (83) keeps these per-k rows.
- Reference: 113's ref B, λ = ikΩ + ū₁∂₁ − νΔ + ∇p, div u = 0. It uses the same MAC saddle discretisation (`wknp_ops.Grid`) and is solved with SuperLU.

## 0. Verdict

1. **The weighted-sup norm does not close item 1 at low k, and the obstruction is mostly not the diagonal.** At R₁ = 100:
   - The diagonal ‖K_kk‖_W is below 1 for every k ≥ 2 (interpolated at k = 2 and 8), and it is tiny for k ≥ 16.
   - The diagonal fails only at k = 1: ‖K₁₁‖_W ≥ 1.77, and the row grows with distance from inflow.
   - **What 113 never had is the vortex-street harmonic coupling** S_k B_{w_{±1}}, with |w₁| ≈ 0.055 at x = 100. In the sup norm its row is 7.2 / 1.77 / 0.48 / 0.29 at k = 1 / 4 / 16 / 64. The **total row is < 1 only for k ≳ 10** at R₁ = 100.
2. **The weight is irrelevant; the "sup" is the problem.** The W-weighted and unweighted row sums agree to within 1–12 % everywhere. The loss against 113's L² comes from two effects, neither of which an L² norm sees:
   - **k = 1:** downstream targets integrate the whole upstream wake shear through the long k = 1 kernel (ℓ₁ = 167).
   - **All low k:** the pointwise sup of a flux-coupling to |w₁|.
3. **High k (32–1024) closes in the sup norm, at R₁ = 100:**
   - calibrated rows ≤ 0.45 (k = 32) and ≤ 0.06 (k = 1024);
   - by the pure 122-N majorant, rows ≤ 1 only for k ≳ 85.
   - At R₁ = 50, |w₁| is ×2.1 larger and the majorant needs k ≳ 350 (§3).
   - Since 83 has K_E = 290, the **ℓ² tail block is covered at R₁ = 100** (calibrated). 122's "nothing below k₁ ≈ 1.1e3" is superseded for ref B: the diagonal part is negligible there, and only the j = ±1 coupling matters.
4. **Status: REDUCED.** The k ≥ 16 part is REDUCED to certification. The k ≤ 8 part is OPEN in the proof norm. Two ingredients are missing:
   - a **harmonic-coupled reference**, i.e. w_{±1} put into the reference (block-tridiagonal in k), or the (k, k±1) pair moved into the core (R₁ ≳ 300 needed, §4);
   - an **L² exterior for k ≤ 8 only**, whose costs are in §5.

## 1. Setup (`ek1_field.py`, `ek1_ops.py`, `ek1_run.py`)

**Fields (`ek1_field.py`).** w_j(x, y) for j = 0..4 is evaluated from the Galerkin coefficients: ψ-basis, base flow included for j = 0, tabulated on (r, θ) ∈ [15, 100] × [−1.25, 1.25] with cubic splines (error vs direct evaluation ≤ 1e-7).
- **Beyond r ≈ 97 (j = 0).** The fitted far wake is d = A′/√(x−x₀)·e^{−y²/4ν(x−x₀)} plus the potential part F x/(2πr²) and ū₂ from continuity.
  - Fit at x = 90: momentum ∫d = 1.456, which is consistent with C_d = 1.391. The fit gives A′ = 2.342 and x₀ = −60.3.
  - The profile misfit is 11 % of the peak (the real profile is not Gaussian).
  - The model matches the real ū₁(y = 0) at x = 90–100 to 3e-4.
  - The real centreline ū₁ is 0.79 for x = 30–70. The 113/122 Oseen plug-in (x₀ = 0) had 0.76 at x = 30.
- **Beyond x ≈ 88 (j ≥ 1).** The real y-profile at x = 88 is continued with Oseen-e₁ decay e^{−(q_j−a)(x−88)}. The 88–100 band is replaced because of the drop the r = 100 closure produces there (0.126 → 0.064; 126's edge mismatch). This gives |w₁|(100, 0) = 0.0546 and |w₁|(300) = 0.017.
  - This continuation is conservative (slower decay than the Galerkin data), but it is **ASSUMED**.
  - The blend produces |div ū| ≤ 5e-3 on [40, 140], against |∇ū| ≤ 0.05.

**Operators (`ek1_ops.py`).**
- K₀ = S_k B₀ with B₀ = ū₂∂₂ + (·)·∇ū, as in 113 ref B.
- Coupling: S_k B_{w_j} with B_{w_j}u = (w_j·∇)u + (u·∇)w_j. The fields are complex, and the conjugates are w_{−j}.

**Norm.** ‖K‖_W = max_t Σ_s |K_ts| W_t/W_s, computed from exact rows of S by batched transposed LU solves.
- It is the discrete operator norm in max-over-MAC-components sup. The Euclidean |v| of 12 costs at most ×√2 on top.
- It is taken on all fields, not only div-free ones, so it is an upper bound for the restricted operator.

**Windows** (113 rules, u = 0 on the box):
- k ≤ 16: R₁ = 100.
  - k = 1: L = 150 (Lfac ½ for memory: the pod is shared and a first L = 300 run was OOM-killed), hx = 1.0.
  - k = 4: L = 89, hx = 0.28.
  - k = 16: L = 22, hx = 0.07.
  - All use ny = 44 and a sinh-stretched y grid.
  - Targets: every stride-th column plus the first 3, every 2nd y row, |y| < 8 (744–900 rows).
- k = 64: one uniform box at (100, 0) with h = 1/(3|q|), covering 40/|q| or more (≥ 10ℓ_k downstream) by 30/|q|; targets in the inner third (1320 rows).
- k ≥ 32 (§3): the 122-N structure with the real coefficient sups, calibrated on the k = 64 box.

## 2. Results — R₁ = 100 (`ek1_win_R100.jsonl`, `ek1_box64.log`, `ek1_highk.log`)

Notation: "cpl" = row of S_k B_{w₁} + row of S_k B_{w₋₁} (both signs, weighted). j = ±2 rows are ≤ 3e-3 everywhere, and j = 3, 4 are ≤ 1e-3.

| k | source | ‖K_kk‖_W (diag, 113-analogue) | argmax | cpl (j = ±1) | W vs plain | total row (diag + cpl + j=±2) | < 1? |
|---|---|---|---|---|---|---|---|
| 1 | window L = 150 | **1.77** (grows: 0.06 → 0.74 → 1.04 → 1.26 at x−R₁ = 0/43/105/133) | (247.5, 0.25) | **7.19** | 1.12 | ≈ 9.0 | **NO** |
| 2 | log-interp. 1 ↔ 4 | ≈ 0.45 | — | ≈ 3.6 | — | ≈ 4 | **NO** |
| 4 | window | 0.113 (flat in x) | (115.7, −2.7) | **1.77** | 1.01 | 1.88 | **NO** |
| 8 | log-interp. 4 ↔ 16 | ≈ 0.035 | — | ≈ 0.92 | — | ≈ 0.96 | marginal |
| 16 | window | 0.011 | (106.9, −2.0) | **0.48** | 1.00 | 0.49 | yes |
| 32 | 122-N, calibrated | ≤ 0.03 (majorant) | — | 0.51 (majorant 2.11) | — | ≈ 0.5 | yes |
| 64 | box (100, 0) | 4.5e-4 | — | 0.29 (2 × 0.143) (majorant 1.18) | 1.00 | 0.29 | yes |
| 128 | calibrated / majorant | ≤ 6e-3 | — | 0.18 / 0.74 | — | 0.19 | yes |
| 256 | " | ≤ 4e-3 | — | 0.12 / 0.49 | — | 0.12 | yes |
| 512 | " | ≤ 2e-3 | — | 0.08 / 0.33 | — | 0.08 | yes (majorant too) |
| 1024 | " | ≤ 1.4e-3 | — | 0.056 / 0.23 | — | 0.06 | yes (majorant too) |

**How the high-k rows were obtained:**
- "Calibrated" = majorant × 0.242, where 0.242 = (discrete box) / (majorant) at k = 64, point (100, 0).
- The majorant is Row_j ≤ 2C(k) sup|w_j| per sign, with C(k) taken from 122 (`hke_kernel.log`).
- The Wiener factor (1+k)/(1+|k∓1|) is not included. It adds a factor 2 on the k = 1 ← k = 0 input and ≤ 1.25 for k ≥ 4, which makes k = 1 worse.

**Comparison with 113's L² on the Oseen plug-in:** 0.80 / 0.082 / 0.0059 at k = 1 / 4 / 16.
- In the sup norm the **diagonal** costs ×2.2 (k = 1, and growing with L), ×1.4 (k = 4) and ×1.9 (k = 16).
- So away from k = 1, porting 113's reference to the proof norm works **for the diagonal**.

## 3. High k and R₁ = 50 (`ek1_highk.log`)

**Real coefficient sups on x ≥ R₁:**

| R₁ | sup\|ū₂\| | sup\|∇ū\| | 1 − ū₁ | \|w₁\| | \|w₂\| | \|w₃\| |
|---|---|---|---|---|---|---|
| 50 | 2.8e-3 | 0.051 | 0.21 | 0.116 | 6.2e-3 | 3.2e-3 |
| 100 | 1.0e-3 | 0.036 | 0.18 | 0.055 | 1.7e-4 | 3e-5 |

**Majorant totals.** Row_B0 ≤ C·sup|ū₂| + C₀(sup|∂₂ū₂| + sup|∇ū|), where C₀ = 2∫|G_λ|W and the factor 2 is an allowance for Leray.

| k | 32 | 64 | 128 | 256 | 512 | 1024 |
|---|---|---|---|---|---|---|
| R₁ = 50 | 4.93 | 2.76 | 1.72 | 1.14 | 0.77 | 0.53 |
| R₁ = 100 | 2.15 | 1.20 | 0.75 | 0.50 | 0.34 | 0.23 |

- **Calibrated (×0.24):** R₁ = 50 gives < 1 for k ≳ 40; R₁ = 100 gives < 1 for k ≳ 10.
- **Diagonal part (Row_B0):** ≤ 0.055 at every k ≥ 32 for both R₁. Ref B's diagonal is **not** the high-k issue. 122's k₁ ≈ 1.1e3 came from putting 1 − ū₁ ≈ 0.2 into the perturbation, and ref B removes that.

## 4. Where the obstruction lives and what would fix it (in the sup norm)

- **k = 1 diagonal.**
  - The row grows with target distance from inflow and has not saturated at x − R₁ = 150. The saturation scale is ℓ₁ ≈ 167; 12's μ₁ ≈ 1.8e3 is the same slow-decay mass.
  - The input is the u·∇ū shear, 2d/σ per unit length, integrated along the wake.
  - This is intrinsic to a sup norm with a transport kernel of range ℓ₁ ≫ wake width. No choice of R₁ ≤ 300 cures it (|∂₂ū₁| decays only like x⁻¹).
  - It is the k = 1 analogue of 114/124's k = 0 flux-monotonicity issue, though milder: exponential saturation at ℓ₁ instead of a log divergence.
- **Coupling j = ±1.**
  - The row is roughly C_d(k)·|w₁| with C_d = 16 / 4.4 / 2.6 per sign at k = 4 / 16 / 64. Requiring row ≤ ½ at k = 4 needs |w₁| ≤ 0.015, i.e. **R₁ ≈ 300** (continuation model).
  - Alternatively, put w_{±1} into the reference. The reference then becomes the linearisation about the time-periodic transport, ū(t)·∇ restricted to (ū₁ + w₁e^{is} + c.c.)∂₁, block-tridiagonal in k.
  - The coupling in the sup norm is dominated by the (w_j·∇)u flux part: the argmax sits on the axis, where |w₁| peaks.
- **Neither is a pressure artefact.** Pressure is included, and the ratio of W-weighted to plain rows is 1.00–1.12.

## 5. If the exterior for k ≤ 8 is switched to L² (113's norm): what breaks elsewhere

The (W-)L² norm is where 113 already has ‖K‖ < 1 at R₁ = 100. The L² value of the ±1 coupling is **not computed here** (missing input).

1. **Circulation mode (12 §2.3, Lemma SV).** At odd k the inverse must produce the r⁻¹ potential-vortex tail from Ω-class data, with amplitude Γ_m(∞)/Ω̄. ∫|γ/r|²r dr diverges logarithmically, so **L² cannot hold k = 1, 3, 5, 7.**
   - Fix: a one-complex-dof border per odd k ≤ 8 (4 dofs), with the L² norm on the remainder. The border's Z₀ row goes through μ_k (1.8e3 at k = 1) and must be re-booked.
   - The k ≠ 0 flux inverse itself is bounded in L²: the symbol |ξ|/|ikΩ + iξ₁ū + ν|ξ|²| ≤ max(1/(νkΩ), 1/(2√(νkΩ))) = 18 / 4.6 at k = 4 / 16. So 124(a)'s unboundedness is a k = 0-only problem.
2. **Lemma Q′ / 83-A (the algebra).** L² is not an algebra. Every quadratic monomial v_j⊗v_{k−j} and the x̄ coupling need ‖·‖_∞ of one factor, so X must become L² ∩ L^∞ (or W-weighted H^{1+ε}) on k ≤ 8.
   - The L^∞ component then has to be controlled by local resolvent regularity: an interior Schauder/Agmon constant per k, not computed.
   - The certified coefficients (Lip(DF) ≤ 4.5, C_alg ≤ 3/2) no longer hold as stated: Z₂ picks up the Sobolev constant, ×(C_Sob·max_k C_reg(k)).
3. **83 Z₀ Perron edges.** r_c = f_ec = 1 and the reverse edge c ← e (z_ce ≲ 0.07) are sup-to-sup statements. With L² on k ≤ 8 the edge becomes an L² → core-trace (sup/H^{1/2}) map, which costs a trace/regularity constant.
   - 83 §1's harmonic-weight changes cost r_c = 24–81. A spatial change of the same kind is expected to be O(10), which would push Perron (0.916) above 1 unless z_ce shrinks accordingly. Not computed; flagged as the main risk.
4. **Residual and data class.** The x̄ residual would have to be delivered in weighted L² flux form on k ≤ 8 (EXT-XBAR). The sup-W² certificates of 12/83 do not transfer, but the pieces are the same.
5. **Mixed norm across K = 8 | 9.** Wiener and Young's inequality across a norm change are fine: the coupling is only j = ±1, ±2, so it is a finite band. It adds one more Lemma-83-A-type constant, which is certainly ≤ 2 given the ℓ¹ low block.

Net: an L² low-k exterior removes the k = 1 diagonal accumulation and (probably) the coupling. It pays the odd-k border, the L^∞ auxiliary norm in Z₂, and an O(10) risk on the z_ce edge.

**The cheaper sup-norm route** is a coupled k ∈ {1..8} reference with w_{±1}. That is one block-tridiagonal elliptic problem, 8 blocks of this size, which fits the pod. It is combined with an explicit treatment of the k = 1 diagonal, either inside that coupled reference (ū₂∂₂ + (·)·∇ū moved in as well, i.e. ref C plus shear) or by a larger core R₁.

## 6. Status

| item | status | evidence |
|---|---|---|
| 113 ref B ported to the 12/83 weighted-sup norm, with pressure, real pol_k16 mean flow, per-k rows | DONE (float, IND) | ek1_run/ek1_ops, ek1_win_R100.jsonl |
| diag ‖K_kk‖_W < 1, k ≥ 2 (R₁ = 100) | REDUCED (IND): 0.113 (k=4), 0.011 (16), ≤ 0.03 for k ≥ 32; k = 2, 8 interpolated | §2 |
| diag k = 1 | **FAILS** in sup: ≥ 1.77 on L = 150 and growing with the window | §2, §4 |
| harmonic coupling j = ±1 (not in 113) | **FAILS** for k ≲ 8–10 at R₁ = 100 (7.2 / 1.77 at k = 1 / 4); < 1 for k ≥ 16 | §2 |
| k ∈ [16, 1024] total row < 1 at R₁ = 100 (covers 83's K_E = 290 tail) | REDUCED (IND): 0.49 → 0.06 (calibrated); majorant only for k ≳ 85 | §2–3 |
| R₁ = 50 | high-k majorant < 1 only for k ≳ 350 (calibrated ≳ 40); low k not run | §3 |
| L²-exterior consequences | QUANTIFIED qualitatively + 4 concrete breaks (§5); L² coupling norm not computed | §5 |
| Certification | OPEN | — |

**Minimal missing inputs:**
- (i) a harmonic-coupled (w_{±1}-in-reference) low-k exterior inverse, with its sup-norm rows;
- (ii) a k = 1 diagonal fix (larger R₁ or shear in the reference);
- (iii) the real w_j beyond r = 100: x̄ is not defined there, so an exterior-orbit tail bound is needed (C-R, 04/67);
- (iv) k = 2, 8 and R₁ = 50 low-k runs, plus a resolution study;
- (v) an arb version.

## 7. Self-referee

1. **Resolution.** No refinement study was done (shared pod: load ≈ 25 on 2 cores; one run OOM-killed).
   - The discrete MAC misses the near-singular 1/(νr) core of ∇E below scale h. 122 measured that core at 22 % of C(64).
   - So the discrete coupling rows are low by ≲ 25 %. This does not change any verdict: failing entries fail by ×1.8–9, and the passing ones have margin ×2+ except k = 8.
2. **Windows.** The window truncates (u = 0), so the k = 1 diagonal 1.77 is a **lower** bound for the exterior. It grows toward outflow, and the argmax sits 2.5 cells from the outflow wall. Dirichlet walls reduce kernel mass, so the true value is larger.
3. **Sup over all fields, not only div-free ones.** This can only overestimate, but not by the ×4–9 factors that decide the verdict: the argmax inputs are generic.
4. **Interpolated rows** (k = 2, 8, and k ≥ 128 via the k = 64 calibration) are labelled as such. The k = 8 value of 0.96 is genuinely marginal.
5. **|w₁| beyond x = 88 is modelled** (profile frozen, Oseen-e₁ decay; slower than the Galerkin data). The coupling verdict scales linearly with it: a ×2 smaller true |w₁| at x ≥ 100 would make k = 4 pass (0.9) but not k = 1–2.
6. **Real vs plug-in mean flow.** The fit has x₀ = −60 (a weaker, wider wake than the x₀ = 0 plug-in), which lowers sup|∇ū| and helps the diagonal. The k = 1 diagonal still fails.
7. **Wiener factors** were not multiplied in. Including them makes k = 1 worse (×2 on the k = 0 input).
8. **Only one k = 64 box** (at y = 0, where |w₁| peaks) was run, not the planned 10. The calibration factor 0.24 is a single point.
