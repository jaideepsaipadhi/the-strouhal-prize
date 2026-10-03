# 318 — Item 5 sharpening attempts: (a) decay inside the strip integral, (b) the triple w_R count, (c) the 0.0633 limit

Inputs: 315 + Referee, scripts/a315 (au315.py, au315_consts.json), 308, 292 (au292.py), 297 §2, 277, 271/254 (γ₁).
Script: `scripts/a318/sh318.py`. It imports au315 and reuses the cached arb constants.
- `BETA=0 python3 sh318.py` → `sh318_beta0.log` (≈1 min).
- `BETA=0.0095 python3 sh318.py` → `sh318_beta0.0095.log` + `sh318_beta0.0095.json` (≈10 min on 2 procs).

Fixed throughout: A₁ = 0.50, E′ = 1.7e-5, R₀ = 300, D = 1.47. All kernel and Poisson pieces are arb upper bounds (`up()`), assembled exactly as in 315.

## 0. Verdict
| | κ(1) | T at c_N 0.97, ρ = 1 | vs 0.0633 | vs 0.0911 | c_N threshold 0.0633 / 0.0911 |
|---|---|---|---|---|---|
| 315 | 0.33597 | 0.08149 | FAIL | PASS | 0.753 / 1.084 |
| **(b) Poisson h on the strip** (rigorous) | **0.31646** | **0.07676** | FAIL | PASS | **0.800 / 1.151** |
| (a)+(b), with decay β = 2γ₁ = 0.0095 (**IND row**) | 0.29901 | 0.07253 | FAIL | PASS | 0.847 / 1.219 |

**Item 5 still fails 0.0633 at c_N = 0.97, ρ = 1.** Under (b), the 0.0633 target needs c_N ≤ 0.800, ρ ≲ 0.7 (linear interpolation between ρ = 0.5 and 1), or A₁ ≤ 0.454. The gains are 6 % from (b) and another 5 % from (a), and neither is structural. The binding sharpening is (c): the target 0.0633 is a margin choice, and the hard limit is 0.0911.

## 1. (a) Where in the strip it matters, and A₁ decay
- **Is only part of the strip relevant?** No. 292 needs sup|w_A| over all of x ≥ R₀, so the sup has to cover the whole strip. The argmax already sits near the inlet, at x ≈ 305–330.
- **Decay weight.** The w_R majorant carries the factor e^{−β(x′−R₀)}, with β = 2γ₁ because the source is ∝ A₁². In each x′-cell the weight is taken at the cell's smallest x′. The S₁ block gets the weight at X_a, and the far bound is left unweighted.
- **Why the gain is small.** The weight is ≈ 1 near R₀, and the majorant's sup sits within ~10–30 of R₀. The corner c1U is unchanged, because its S₁ starts at x′ = R₀. The net effect is that C_S(1) goes 0.1324 → 0.1171 and C_U goes 0.0679 → 0.0643.
- **Status: IND.** The step needs a decaying row N0(w_R)(x′) ≤ N0·e^{−2γ₁(x′−R₀)}. The rows in 254/271 are sup-normed, and 271's r_w explicitly converts the decaying product into a sup. No proved row supplies this, so it is not booked.

## 2. (b) Does w_R enter three times?
In 315's assembly, κ = 3C_U + C_S comes from three places:
- C_U from w_R on U;
- C_U from h on U, because sup_D|h| contains sup_arc|w_R|;
- C_S + C_U on the strip, because h enters again.

**This is not double counting.** a_U and the strip sup are sups at different points, so each one needs its own bound on h. The loose part is using sup_D|h| at strip points.

**Sharpening (rigorous).**
1. At z in the strip, |h(z)| ≤ P_z[|w_R|_arc] + (the other arc data, unchanged). The arc profile |w_R(R₀e^{iθ})| ≤ m(δ), with δ = R₀(1 − cos θ). This uses rearrangement in y′ to move to (R₀ − δ, 0), and the fact that the kernels decrease leftward. Each value is the minimum of three bounds: the corner C_U, a pure-S₂ bound, and S₂ + ρS₁ with S₁ = [R₀, R₀ − δ + ℓ]. The one-sided corner S₁ formula is an upper bound for points left of R₀. The profile is then made monotone with an envelope.
2. For z = (x, y) with x ≥ R₀:
   - the harmonic measure of a symmetric arc is largest on the axis (rearrangement on the circle);
   - it decreases in |z| (inversion to interior radius R₀/|z|);
   - so P_z[m] ≤ H(x) = Σ_k m_k ω_k(x, 0), with ω = (2/π)atan(((1+s)/(1−s))tan(α/2)) and s = R₀/x.
3. This gives **κ_b = 2C_U + max_x[S(x) + H(x)]**, evaluated on the common refinement of the 315 leaves, with H taken at the left edge of each box.

**Why the gain is only 0.0195 at ρ = 1.**
- The arc profile is flat (≈ 0.067) for θ ≲ 0.03. It halves only at θ ≈ 0.1, i.e. at arc length ~30, which reflects the majorant's log((x′−R₀)/ℓ) growth.
- The strip sup then moves to x ≈ 307.5, where H is still about 0.057.

**The U side.** Near the arc, w_R + h = w_A − B̃, so the U side really cancels. With the triangle inequality, though, it stays 2C_U. Exploiting the cancellation needs a Lipschitz or Dirichlet-Green argument for w_R − P[w_R]. That is not cheap.

## 3. (c) The 0.0633 limit
The bound is ln B < (133.9 − ln T_G(δ̄))/2, with T_G = (I₁ + I₂ + I₃/2)/(1 − δ̄I₃). It uses the τ = 1, 600×2400 rows (I₁ 68.88, I₂ 103.96, I₃ 2.229), and δ̄ = 0.13672 + (a_U + sup|w_A|). Values in arb:

| a_U + sup\|w_A\| | ln B < | margin to 64.0 |
|---|---|---|
| 0.0633 | 64.07545 | 0.0754 |
| 0.07253 ((a)+(b)) | 64.05653 | 0.0565 |
| **0.07676 ((b))** | **64.04762** | **0.0476** |
| 0.08149 (315) | 64.0374 | 0.0374 |
| 0.0911 | 64.0162 | 0.016 (= C_g ≤ 10 edge) |

- **Neither 600×2400 nor 297 moved the limit.** 292 already computed 0.0633 and 0.0911 with the 600×2400 T (313.92), and 297 reproduces ln B < 64.07545 unchanged. So the target stays 0.0633 and the hard cap stays 0.0911.
- **No ledger item spends the 0.075 margin.**
  - B1's tail term is ~5e-6 relative.
  - B5 (Δln B ≤ 0.39) is far larger than 0.075 either way, and it is routed elsewhere or OPEN (297 §3).
- **Recommendation:** relax the item 5 target from 0.0633 to the cap 0.0911. Then item 5 **PASSES at c_N = 0.97, ρ = 1** with the rigorous (b), and with 315 alone, while keeping ln B margin 0.048 (0.037 with 315 alone).
- **Thresholds against 0.0911 at A₁ = 0.50:**
  - c_N ≤ 1.151 at ρ = 1 (b);
  - at c_N = 0.97: ρ ≤ 1.5 passes (κ_b(1.5) = 0.3732, so T = 0.0905);
  - ρ = 2 fails (T = 0.1017).

## 4. Status
- (b) is CERTIFIED (arb, same hypotheses as 315).
- (a) is IND: it needs a decaying w_R row.
- (c) is a ledger decision: adopting the 0.0911 cap makes item 5 PASS at modulus c_N.
- Under the 0.0633 target, item 5 is still FAIL. It needs c_N ≤ 0.800.
