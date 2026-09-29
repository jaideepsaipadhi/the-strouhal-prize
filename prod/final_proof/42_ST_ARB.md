# 42 — Lemma ST kernel constants in arb (D5 / P10-4, first half) and the b, e, Hölder rows

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 (42)). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. **§3.6/§8 'Λ ≈ 220 vs 37's 117' is not like-for-like.** At 37's budget (osc term ≤ 0.25, rigorous F₁^w ≈ 2.93) Λ ≈ **152** (×1.3 from rigour). Also 0.25 is the wrong target: 37 §3 needs q ≲ 0.05–0.08 after Π₂ ≈ 11, i.e. Λ ~ 10³ near body (INDICATIVE). G_loc = 1 is inconsistent near the inner edge (ρ_loc = 1.5 reaches r < 1.5 where 37 assumes G = 5).
> 2. f₂ in §8 (7.86) vs §0 (7.854 + 3.980p): harmless rounding up. Pod estimate 8.8 min (vs 5–8). contour_Cn n-constant not independently re-derived (low risk). Constant-Λ is a hypothesis to carry.

2026-09-28. This file answers 02 v10 D5 ("turn the 37 constants rigorous; b/e/Hölder rows") and P10-4 (first half). It is x̄-free except where named orbit inputs appear. **02_LEAF_LEDGER.md was not edited.** No other proof file was edited.

**New scripts:**
- `scripts/st_arb.py`: rigorous (arb) upper bounds of f₀, f₁, f₂, f_S, and of the b-row kernel ‖F⁻¹[iηφ/Q²]‖₁. The bounds are **uniform in all p ≥ 0 and all real s**. Supports `--workers`, and prints a pod-runtime estimate and a JSON with the per-t table.
- `scripts/st_rows.py` (+ `scripts/st_rows_example.json`): Lemma ST rows from a JSON of orbit local sups. `--arb` evaluates them in arb.
- `scripts/st_arb_sandbox.json`: the sandbox run used below (eps = 0.02, hfac = 0.1, t ∈ [1e-4, 1e7]; 9 min on 2 cores).

Labels are PROVED, COMPUTED-RIGOROUS, INDICATIVE and OPEN, as in 15, 19 and 37. Parameters: ν = 2/65, Ω = 0.437.

## 0. Summary

| # | claim | status | method / value |
|---|---|---|---|
| 1 | Heat representation K = ∫₀^∞ e^{−ist} A_t(z − pte₁) dt, with A_t = F⁻¹[e^{−t\|η\|²}φ] = H_t − H_t∗s radial, and the resulting bounds **f₀ ≤ ∫N₀, f₁ ≤ ∫N₁, f₂ ≤ ∫M₁ + p∫tN₁** for all p ≥ 0 and s ∈ ℝ (§1) | **PROVED** | Re Q = \|η\|², the triangle inequality in t, and \|z\| ≤ \|z − pte₁\| + pt. The (p, s) continuum needs **no grid, no Lipschitz step and no box truncation in (p, s)**: the p ≤ 64, s ∈ [0, 50] box of 37/02 is covered, and so is everything outside it |
| 2 | f₀ ≤ **2.0700**, f₁ ≤ **2.8646**, f₂ ≤ **7.854 + 3.980·p**, f_S = ‖F⁻¹ψ‖₁ ≤ **1.5166**, ‖F⁻¹[iηφ/Q²]‖₁ ≤ **3.980** (all p, s) | **COMPUTED-RIGOROUS** (sandbox: 9 min at eps 0.02; 3.5 min at eps 0.05 gives 2.100 / 2.906 / 8.20 + 4.10p) | arb: entire Bessel series of H_t∗s with a majorant tail, cell-wise linear-envelope integration with rigorous second-derivative bounds, contour-shift and convolution tails in r, monotone (semigroup) left sums in t, and a 4th-moment tail in t (§2). The pod run only tightens these |
| 3 | The bounds enclose every entry of 37's float table (all 10 (p, s) points and f_S) | **CHECKED** | §2.5 |
| 4 | Sharpness: F₁ is 27% above 37's float sup 2.25, which is intrinsic to the triangle in t (the float value of ∫N₁ is about 2.76). F₂'s p-slope is 3.98 against the float 0.95 | INDICATIVE (float comparison) | §2.6. The mean term (G·f₂) is the one that pays. The osc term (f₁) pays only +27% |
| 5 | **37's F₂^w = f₂ + 1.5 f₃/Λ is infinite at k = 0 with drift** (f₃ = ‖\|z\|²∇K̃‖ = ∞ for s = 0, p > 0). The weighted pointwise-data constant ‖\|z\|K̃‖ is log-divergent there too | divergence INDICATIVE (parabolic-scaling argument, consistent with the t-integrals); the **replacement formula PROVED** | §3. Localise at ρ_loc and charge the outer part with first moments only. The formula is finite, x̄-free in its kernel part, and implemented in st_rows.py |
| 6 | Sup-W row (d½ and e₀-sup), localised: q_sup = [G_loc w_loc f₂ + (2C₀ + C_osc)(1/ρ_loc + 1.5) f₂]/(νΛ²) + C_osc,loc(f₁ + 1.5f₂/Λ)/(νΛ) | formula **PROVED**; numbers OPEN (need x̄ local sups) | §3.1 |
| 7 | b-row (sup W²\|∇ω_k\|, k ≠ 0): inner part q_b,in = w_loc²[G(f₂ + f₀)/(νΛ²) + 2G C₀ b_V/(ν²Λ³) + C_osc f₁/(νΛ) + G C_osc b_V/(ν²Λ³)] | inner formula **PROVED**, with its kernel constants COMPUTED-RIGOROUS | §3.2 |
| 8 | b-row outer part (\|z\| > ρ_loc, weight w²) | **OPEN**. The rigorous diam-truncated fallback gives q_b ≈ 10²: useless | It needs \|z\|²-moments, which are finite only for s > 0. Those need s-dependent kernel bounds (route in §5) |
| 9 | Hölder parts for k ≠ 0: [W Rω_k]_α ≤ (2q_sup)^{1−α}(1.71q_sup + q_b)^α | formula **PROVED** (interpolation); number inherits #8, so OPEN | §3.3 |
| 10 | e₀ Hölder part (k = 0, C^α input only) | **OPEN** | It needs a Schauder-type kernel constant ‖\|z\|^α∇²K̃‖₁. Same machinery; not run (§3.3) |
| 11 | e-row (\|k\|·\|u_k\|_{C^α_W}) | **OPEN** (structural) | The \|k\| weight against d½'s \|k\|^{1/2} needs the s-decay f₁(s) ≲ s^{−1/2} rigorously, plus the weighted Biot–Savart constant C_BS (13 §2 / 15 H4 weighted, A-side, OPEN) (§3.5) |
| 12 | Data rows T_Λ: Y → X: flux and Ω-class (f₁ + 1.5f₂/Λ)/(νΛ); pointwise (f₀ + 1.5 zK(p, Λ·diam)/Λ)/(νΛ²) | **PROVED** + COMPUTED-RIGOROUS constants | §3.4 |

**Bottom line.** The x̄-free half of D5 is done for the sup-W row: f₀, f₁, f₂ (affine in p) and f_S are rigorous on the whole (p, s) half-plane. What remains OPEN is (i) the x̄ local sups, (ii) the b-row outer part, the k = 0 Hölder part and the e-row, all of which need an **s-dependent** kernel enclosure (§5), and (iii) the correction to 37: the k = 0 weighted row must be localised (#5).

---

## 1. Representation and uniformity [PROVED]

Notation as in 37 §1–2. Q(η) = |η|² + is + ipη₁, φ = 1 − ψ, ψ = e^{−|η|⁴}, and s := F⁻¹ψ (real, radial, ∫s = 1).

1. For η ≠ 0, Re Q = |η|² > 0, so 1/Q = ∫₀^∞ e^{−tQ} dt, and e^{−tQ}φ = e^{−ist}·e^{−iptη₁}·e^{−t|η|²}φ. Hence
   **K(z) = ∫₀^∞ e^{−ist} A_t(z − pte₁) dt**, where A_t := F⁻¹[e^{−t|η|²}φ] = H_t − H_t∗s, and H_t = (4πt)⁻¹e^{−|z|²/4t}.
   The integral converges in W^{1,1}, since ∫‖∇A_t‖₁dt < ∞ (below). So Fubini holds and ∇K = ∫e^{−ist}∇A_t(· − pte₁)dt.
2. |e^{−ist}| = 1 and |z| ≤ |z − pte₁| + pt. Therefore, **for every p ≥ 0 and every real s**,
   f₀ ≤ ∫N₀, f₁ ≤ ∫N₁, f₂ ≤ ∫M₁ + p∫tN₁,
   where N₀ = ‖A_t‖₁, N₁ = ‖∇A_t‖₁, M₁ = ‖|z|∇A_t‖₁ and M₀ = ‖|z|A_t‖₁.
   The same argument with 1/Q² = ∫t e^{−tQ}dt gives ‖F⁻¹[iηφ/Q²]‖₁ ≤ ∫tN₁ =: F2b. This is the ∂_V-kernel of the b-row (§3.2).
3. **Semigroup monotonicity.** A_{t'} = H_{t'−t}∗A_t, and ‖H‖₁ = 1. So N₀ and N₁ are non-increasing, and M₁(t') ≤ M₁(t) + √(π(t'−t))·N₁(t) (E|Z_δ| = √(πδ)). Hence left-endpoint sums over any t-grid are upper bounds. No derivative in t is needed.
4. **Vanishing moments.** ψ − 1 = O(|η|⁴), so ∫s·y^α = 0 for 1 ≤ |α| ≤ 3. The 4th-order Taylor remainder gives
   ‖∇A_t‖₁ ≤ (M₄/24)·D₅·t^{−5/2}, ‖|z|∇A_t‖₁ ≤ (M₄D₅′t^{−2} + M₅D₅t^{−5/2})/24, ‖A_t‖₁ ≤ (M₄/24)D₄t^{−2}.
   Here M_m = ‖|y|^m s‖₁, and the D's are Hermite L¹ norms bounded by Cauchy–Schwarz: ‖g⁽ⁿ⁾‖₁ ≤ 2^{−n/2}√n!. This gives D₅ ≤ 2.803, D₅′ ≤ 17.06, D₄ ≤ 1.225 and D₄′ ≤ 6.58.
5. **Small t, [0, t₀].** ‖∇A_t‖ ≤ ½√(π/t) + ‖∇s‖, ‖A_t‖ ≤ 1 + ‖s‖, and ‖|z|∇A_t‖ ≤ 2 + ‖|y|∇s‖ + √(πt)‖∇s‖. The integrals are closed form (st_arb.py `assemble`).

**Why this is the right object for 37.** It removes the continuum-box problem in (p, s) entirely. It also explains 37's two observations structurally:
- f₁ is uniformly bounded in the drift, since p does not enter ∫N₁;
- f₂ is affine in p, with slope ≤ ∫tN₁, which is finite because N₁ ~ t^{−5/2}.

## 2. The arb computation [COMPUTED-RIGOROUS]

### 2.1 Per-t radial norms
- **Series for S_t := H_t∗s.** S_t(r) = (2π)⁻¹Σ_k (−1)^k (r/2)^{2k} m_{2k+1}(t)/(k!)², where m_n(t) = ∫₀^∞ρ^n e^{−tρ²−ρ⁴}dρ.
  - Closed form: m_{2j+1}(t) = Γ(j+1) 2^{−(j+2)} U((j+1)/2, ½, t²/4) (Tricomi U), and Γ((j+1)/2)/4 at t = 0.
  - The top two values are computed with U, raising the precision until the balls are tight (arb's U can return a wide ball; this was caught in testing as a 1e3× blow-up at t ≈ 5). The rest follow from the **backward** recurrence M_{j−1} = (tM_j + 2M_{j+1})/j, which has positive terms and so no cancellation.
  - Truncation at K uses a majorant tail with an explicitly decreasing ratio: Gautschi for the t = 0 majorant, and exact for the t-majorant. This is added as a ball radius for derivative orders 0–3.
  - The precision is set from the largest term (up to 2^{250}), plus log₂(1/tol) + 80 bits. The largest ball radius observed for ∇A_t at the grid edges was 1.5e-20.
- **H_t** is exact, and **A_t = H_t − S_t**.
- **r-cells.** h = hfac·max(σ_t·c, min(r, 1), 1e-3), with σ_t = √(2t) and c = 0.3 for t > 1.
  - Estimate: ∫_a^b |g| r^w ≤ ∫ linear envelope of (|g(a)|, |g(b)|)·r^w + (B/2)∫(r−a)(b−r)r^w, exact in arb, with B ≥ sup_cell |g''|. B is the minimum of:
    - the explicit heat-kernel derivative on the cell ball, plus an S-part bound (|J^{(n)}| ≤ 1; the contour shift e^{8λ⁴+tλ²−λr}; or the split S = H∗s with the Gaussian-tail monotonicity of |He_n|e^{−x²/2} beyond √n);
    - the semigroup bound |∂ⁿA_t| ≤ sup|∂ⁿH_{t/2}|·‖A_{t/2}‖₁, both global and local (split). The value ‖A_{t/2}‖₁ is taken from an already-computed grid point τ ≤ t/2, by monotonicity. This is why st_arb runs **octave batches**;
    - the endpoint derivative values plus (h/2)·(the next-order bound).
- **r > R = 48 + 12σ_t.** The heat part is closed form. For the S part, split |y| > 48 or |z − y| > 12σ_t: this uses the contour tails of s (|∂ⁿs(y)| ≤ C_n(λ)e^{−λ|y|}, C_n explicit) and Gaussian tails.

### 2.2 In t
- [0, t₀] is analytic (§1.5).
- [t₀, T] uses a geometric grid (1 + eps) and monotone left sums (§1.3).
- [T, ∞) uses §1.4, with M₄ ≤ 665.34 and M₅ ≤ 5457.5 computed rigorously at t = 0.
- At T = 1e7 the t-tail adds 0.049 to F2b and less than 1e-4 elsewhere.

### 2.3 Byproducts (t = 0, rigorous)
‖s‖₁ ≤ 1.51652, ‖∇s‖₁ ≤ 1.27665, ‖|y|s‖₁ ≤ 4.1245, ‖|y|∇s‖₁ ≤ 4.4546, M₄ ≤ 665.34, M₅ ≤ 5457.5. A float trapezoid check gives ‖s‖₁ = 1.51519.

### 2.4 Sandbox results (2 cores)

| run | t-points | wall | F0 | F1 | F2a | F2b | F0a |
|---|---|---|---|---|---|---|---|
| eps 0.05, hfac 0.1, t ∈ [1e-4, 1e4] (M₄ t-tail from 1e4; before the large-t cell refinement) | 379 | 161 s | 2.1283 | 2.9264 | 8.602 | 5.802 | 13.00 |
| eps 0.05, hfac 0.1, t ∈ [1e-4, 1e7] | 521 | 213 s | 2.1003 | 2.9064 | 8.199 | 4.096 | 8.903 |
| **eps 0.02, hfac 0.1, t ∈ [1e-4, 1e7]** (adopted, `st_arb_sandbox.json`) | 1281 | 549 s | **2.0700** | **2.8646** | **7.854** | **3.980** | 8.510 |

- Going from eps 0.05 to 0.02 lowers every constant by 1.5–4%, as expected for left sums with slack of about eps/2·|d ln N/d ln t|.
- The pod (eps 0.002, hfac 0.03) should give roughly another 1–3%.
- The t-tail (T = 1e4 → 1e7) was the main slack in F2b.

### 2.5 Enclosure of 37's float table (`st_arb.py` prints this)
Every entry is enclosed:
- f₀ ≤ 2.070 (float ≤ 1.30);
- f₁ ≤ 2.865 (float ≤ 2.16);
- f₂ ≤ 7.85 + 3.98p. At p = 16 that is 71.5, against the float 19.3–19.9;
- f_S ≤ 1.5166 (float 1.5152; 37 rounds it to 1.52).

### 2.6 Where the remaining slack is (INDICATIVE)
A float Hankel evaluation of the same t-integrands (70 t-values, scratch script) gives ∫N₁ ≈ 2.76 and ∫tN₁ ≈ 4.6. The last figure is float-noise-inflated at large t, and is still above the arb 3.98.

So:
- the arb pipeline sits **within about 4% of the triangle-inequality limit**, and the pod can recover only that;
- the gap to the true sup (f₁: 2.25, i.e. +27%; f₂ slope: 0.95, i.e. ×4.2) is the **cancellation between different t** that the triangle discards. For f₂ with large p, pieces of A_t at different t overlap along the drift line (Δt ≲ √t/p) and cancel.

Tightening this needs a different, non-triangle enclosure: for example, a direct 2-D enclosure of K on a (p, s) grid plus Lipschitz in (p, s). That is the expensive route the task anticipated, and it is not needed unless the mean term binds.

## 3. Rows of Lemma ST (formulas; `st_rows.py`)

Scaling: K_x(z) = K̃(Λz)/ν, with p = |Ū(x)|/(νΛ) and s = Ωk/(νΛ²). Then ‖∇K_x‖₁ = f₁/(νΛ), ‖|z|∇K_x‖₁ = f₂/(νΛ²), ‖K_x‖₁ = f₀/(νΛ²), and ‖∂_VK_x‖₁ ≤ b_V/(ν²Λ³) with b_V ≤ F2b. The weight is w(z) = 1 + 1.5|z| (unscaled), and w_loc := 1 + 1.5ρ_loc.

**Correction to 37 §1 (claim #5).** At k = 0 (s = 0) with drift p > 0, K̃ decays anisotropically. In the parabolic region z₁ ~ L, z₂ ~ √L, K̃ ~ L^{−5/2} and |∇K̃| ~ L^{−3}. So ∫|z|²|∇K̃| gains L^{1/2} per dyadic shell (divergent), ∫|z||K̃| gains L⁰ (log-divergent), and ∫|z||∇K̃| gains L^{−1/2} (convergent). This matches the t-integrands: p²t²N₁ ~ t^{−1/2} and ptN₀ ~ t^{−1} are not integrable, while ptN₁ ~ t^{−3/2} is.

So 37's F₂^w = f₂ + 1.5f₃/Λ is infinite for the k = 0 (e₀) row. The fix below uses only first moments outside B(x, ρ_loc).

### 3.1 Sup-W row (d½; e₀ sup part) [PROVED]
- On |z| ≤ ρ_loc: |Ū(y) − Ū(x)| ≤ G_loc|z| and w ≤ w_loc.
- On |z| > ρ_loc: |Ū(y) − Ū(x)| ≤ 2C₀ and |U_j| ≤ C_osc, together with ∫_{|z|>ρ}|∇K_x|w ≤ (1/ρ + 1.5)·f₂/(νΛ²).

These give

  **q_sup = G_loc·w_loc·f₂/(νΛ²) + (2C₀ + C_osc)(1/ρ_loc + 1.5)·f₂/(νΛ²) + C_osc,loc·(f₁ + 1.5f₂/Λ)/(νΛ)**,

with f₂ ≤ F2a + p_loc·F2b and p_loc = C₀,loc/(νΛ). This supersedes 37's q = G F₂^w/(νΛ²) + C_osc F₁^w/(νΛ) for the weighted row.

### 3.2 b-row (sup W²|∇ω_k|, k ≠ 0) [inner PROVED; outer OPEN]
Integrate R by parts in the other direction, using div Ū = div U_j = 0:

  (Rω)(x) = −∫K_x(x−y)[(Ū(y)−Ū(x))·∇ω(y) + ΣU_j(y)·∇ω_{k−j}(y)]dy.

Then ∂_{x_i} hits three things: the kernel argument (∇K), the frozen V = Ū(x) (∂_iŪ(x)·∂_VK), and the factor −Ū(x) (−∂_iŪ(x)∫K∇ω). With W²(x) ≤ w(z)²W²(y):

  q_b,in = w_loc²·[G(f₂ + f₀)/(νΛ²) + 2G·C₀·b_V/(ν²Λ³) + C_osc·f₁/(νΛ) + G·C_osc·b_V/(ν²Λ³)].

**Outer part (|z| > ρ_loc, weight w²).** This needs |z|²-moments of ∇K, K and ∂_VK. They are finite for s > 0 (k ≠ 0), but **not** under the s-uniform triangle.
- The rigorous fallback truncates at |z| ≤ diam D (w² ≤ w_diam·w, w_diam = 1 + 1.5·202 = 304) and uses truncated first moments zK and zKV, computed from the per-t table.
- It gives q_b,out ≈ 1e2 at the assumed sups. **OPEN**; route in §5.

### 3.3 Hölder parts
- **k ≠ 0 [PROVED formula].** For |x − y| ≤ 1: |f(x) − f(y)| ≤ min(2 sup|f|, |x−y| sup|∇f|). With |∇W| ≤ 1.71 (15 H-rules) and W ≤ W², this gives
  [W Rω_k]_α ≤ (2q_sup)^{1−α}(1.71q_sup + q_b)^α.
  The number inherits the OPEN outer b-row.
- **k = 0 (e₀) [OPEN].** The input has C^α only, with no ∇ω₀ in X, so a Schauder-type bound is needed, with kernel constant h_α = ‖|z|^α∇²K̃‖₁ (finite: |z|^{α−2} near 0). The p-part is ∫(pt)^α‖∇²A_t‖dt, which is finite. st_arb.py extends directly (radial Hessian |A''| + |A'|/r). Not run.

### 3.4 Data rows (T_Λ: Y → X, sup-W slot) [PROVED]
- flux G, and the Ω-class per |k|: (f₁ + 1.5f₂/Λ)/(νΛ);
- pointwise f: (f₀ + 1.5·zK/Λ)/(νΛ²), where zK = ‖|z|K̃·1_{|z|≤Λ·diam}‖₁ ≤ F0a + ∫min(pt, Λ·diam)N₀ dt. This is finite but grows like log(Λ·diam) at s = 0.

### 3.5 e-row [OPEN, structural]
The e-row is e(Rω)_k = |k|·|BS(Rω_k)|_{C^α_W}. The Biot–Savart map on the weighted walled domain needs C_BS (13 §2 / 15 H4 weighted, an A-side item that is still OPEN). But even given C_BS:
- the output weight is |k|;
- the d½ input weight is |k|^{1/2}.

So the row closes only if q_sup(k) decays like k^{−1/2}. That is the physical s-decay of f₁(s) (37's table: f₁(0, 4) = 1.39 against 2.16). The s-uniform triangle cannot see it. Needed: a rigorous f₁(p, s) ≲ c/√s for s ≥ s₀ (§5). `st_rows.py` prints e_row = |k|·C_BS·(q_sup + θ_H·q_hol) only when C_BS is supplied.

### 3.6 Illustration at 37 §4's ASSUMED sups (near body, G = 1, C₀ = 1.4, C_osc = 0.4; C₀,glob = 1.6, C_osc,glob = 0.5) — INDICATIVE, not x̄

| Λ | best ρ_loc | q_sup (mean / osc / outer) | q_b (inner) |
|---|---|---|---|
| 117 | 1.5 | 0.58 (0.07 / 0.33 / 0.18) | 106 (3.7) |
| 200 | 1.5 | 0.27 (0.02 / 0.19 / 0.06) | 28 (2.1) |
| 220 | 1.5 | 0.24 (0.02 / 0.17 / 0.05) | 22 (1.9) |
| 300 | 1.5 | 0.16 (0.01 / 0.13 / 0.02) | 11 (1.4) |

- At Λ = 117, 37 §4's q_osc = 0.25 target becomes 0.33, because rigorous f₁ = 2.86 and the F₁^w weight add about 33%. The localisation charge adds 0.18.
- **Rigorous q_sup ≤ 0.25 needs Λ ≈ 220 here, against 117 in 37**: about 1.9× more modes per direction. That strengthens 02 D1 (the energy tail). **[RC-28: like-for-like Λ ≈ 152; binding q ≲ 0.05–0.08 → Λ ~ 10³]**
- `python3 st_rows.py st_rows_example.json --kern st_arb_sandbox.json --arb` prints every row at the example's Λ = 117, ρ_loc = 1.

## 4. POD

The per-t cost in the sandbox is 0.79 s at hfac 0.1. The cost is linear in 1/hfac, and there are ln(T/t₀)/ln(1 + eps) t-points.

```
cd /workspace/fp/final_proof/scripts && ulimit -v 250000000 && \
python3 -u st_arb.py --eps 0.002 --hfac 0.03 --t0 1e-5 --T 1e8 --workers 120 --json st_arb_pod.json | tee st_arb_pod.log
```

- **Estimated runtime:** 1.5e4 t-points at about 2.6 s each, over 120 workers, in 43 octave batches: **about 5–8 min wall**. The script prints its own estimate.
- **Memory:** under 0.1 GB per worker (observed RSS 25–30 MB), so about 5 GB total.
- Run it alone, as usual.
- **Expected effect:** F1 → about 2.80–2.84 and F2b → about 3.9. It cannot beat the triangle limit (§2.6).
- **Then:** `python3 st_rows.py <orbit_sups.json> --kern st_arb_pod.json --arb` once the P10-2 fields give G, C₀, C_osc per region (P10-4 second half).

## 5. What would close #8, #10 and #11 (x̄-free, OPEN)

The missing piece is an **s-dependent** enclosure of the kernel moments for s ≥ s₀ > 0 (k ≠ 0). A route that stays in the present machinery:
- Rotate the time contour, t → te^{−iθ}. Re[e^{−iθ}Q] = cosθ|η|² + sinθ(pη₁ + s).
- Completing the square, e^{−te^{−iθ}Q} decays like e^{−t(s sinθ − p² sin²θ/(4cosθ))}. That is exponential decay for tanθ < 4s/p².
- The rotated A-kernels are complex-time heat kernels (explicit Gaussians) convolved with s. Every moment, including |z|², then becomes ∫e^{−γt}(…) and is finite. The rate γ ≈ s·sinθ gives f₁(s) ≲ s^{−1/2} for large s.
- This is the same series/cell/tail code with complex t. It is the natural next script, after the x̄ sups.

## 6. Scope
- Not touched here, and inherited as in 37: the wall and collar commutators (19 §3.3, G3), the broken-element consistency of Π₂, κ and κ_S (they need x̄), and ε_band (method PROVED in 37).
- The ledger lines proposed in §8 are for the next 02 update. 02 was not edited.

## 7. Self-referee (adversarial)

- **R1. Is the s-uniform bound legitimate for the sup over k?** Yes. Lemma ST needs sup_{x,k}q, and a bound valid for every s covers every k. It is wasteful for large k (§3.5), but never wrong.
- **R2. Monotonicity of N₀ and N₁ in t is used for left sums.** Is it proved, or only observed? It is proved: A_{t'} = H_{t'−t}∗A_t, and Young gives ‖H∗f‖₁ ≤ ‖f‖₁. The computed upper bounds also came out non-increasing on all 1281 grid points (0 violations printed); this is a sanity check, not a hypothesis.
- **R3. Is arb's Tricomi U trustworthy?**
  - Every returned ball is an enclosure by arb's contract.
  - The failure mode seen was a *wide* ball (relative 2^{−200} at 390-bit precision), which inflates bounds but never breaks them. The code now raises the precision until the ball is tight.
  - Checked: m_{2j+1}(t) from U agrees with the direct U evaluation and with mpmath quadrature at moderate j and t (the backward recurrence reproduced m_7(7) to 60 digits).
- **R4. The contour constant e^{8λ⁴}.** It comes from Re w² = (|η|² − λ²)² − 4λ²(η·e)² ≥ (|η|² − λ²)² − 4λ²|η|², maximised at u = 3λ². The integrals over v = u − 3λ² are taken over all of ℝ (an upper bound), with (√u + λ)ⁿ ≤ 2^{n−1}(u^{n/2} + λⁿ) and the convexity split. ✓ This is only used where it is tiny: r > 48, or cell sups at large r.
- **R5. Are the Taylor-moment constants (D's) sharp?** No. Cauchy–Schwarz on the Hermite L¹ norms is loose by about 1.3–1.6×. They enter only the t > T tail (≤ 0.05 in F2b at T = 1e7) and the semigroup ‖A_{t/2}‖ fallback. Harmless.
- **R6. Could the per-cell B be wrong where H_t is extremely narrow (t = 1e-4)?** Near the origin h ≤ hfac·max(σ_t, r), and the H-part of B is an arb ball evaluation of the explicit Hermite formula on the whole cell. So it is an enclosure regardless of how narrow H_t is; only sharpness depends on h. At t = 1e-4, N₁ = 91.26 against ½√(π/t) + ‖∇s‖ = 89.9: consistent. The small excess is the mixed term and cell slack.
- **R7. The claim "f₃ = ∞ at s = 0, p > 0" is heuristic** (parabolic scaling). Nothing rigorous depends on it: §3.1 simply does not use f₃, and it is rigorous as written. The claim only explains why 37's F₂^w must not be used at k = 0.
- **R8. st_rows.py float mode.** It is INDICATIVE arithmetic; `--arb` is used for ledger numbers. The zK and zKV table sums are float sums of upward-rounded terms, padded by 1e-12 relative. The local sups G, C₀ and C_osc are **inputs**: every q printed here is conditional on them, and the §3.6 numbers use 37's ASSUMED round values.
- **R9. Discretisation dependence.** Every run is rigorous at its own eps and hfac. Refinement only lowers the bounds: eps 0.05 → 0.02 took 1.5–4% off (§2.4).
- **R10. Is the b-row derivation complete?**
  - The x-dependence of K_x enters only through V = Ū(x). σ = Ωk is fixed per harmonic, and Λ is constant on B(x, ρ_loc). With variable Λ(x), a ∂_Λ K term appears, the same structure as ∂_V; it is not included, so **constant Λ per region is assumed**.
  - The cross-harmonic Wiener sum is handled as in 37 §1, via C_osc with ρ^{|j|}.
- **R11. The weight w(z)² for W²** is the 19 §1 submultiplicativity, squared. ✓

## 8. Ledger lines proposed (for 02; not edited here)

| leaf | status |
|---|---|
| D5 kernel constants (37 §2) | **COMPUTED-RIGOROUS, uniform in all (p, s)**: f₀ ≤ 2.070, f₁ ≤ 2.865, f₂ ≤ 7.86 + 3.98p, f_S ≤ 1.517, b_V ≤ 3.98 (42, st_arb.py; the pod run tightens them). Heat-representation method PROVED |
| 37 §1 correction | The weighted k = 0 row must be localised (f₃ = ∞ at s = 0, p > 0): q_sup (42 §3.1) replaces G F₂^w/(νΛ²) + C_osc F₁^w/(νΛ) |
| Lemma ST b / e / Hölder | b inner PROVED (42 §3.2); b outer, e₀-Hölder and e-row OPEN, all needing an s-dependent kernel enclosure (42 §5); Hölder for k ≠ 0 PROVED by interpolation |
| D1 input | At the ASSUMED sups, rigorous q_sup ≤ 0.25 needs Λ ≈ 220 near the body (37: 117), which further favours the energy tail |
| POD P10-4a | `st_arb.py --eps 0.002 --hfac 0.03 --t0 1e-5 --T 1e8 --workers 120` (about 5–8 min, < 5 GB) |
