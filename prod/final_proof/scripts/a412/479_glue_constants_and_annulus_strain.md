# 479 — Glue constants (C_tr2 = 1.5), and a NEW concern: velocity-energy strain in the glue annulus

## 1. C_tr2: wall vorticity against |Aq| on the Dirichlet annulus 1 < r < 7

Computed with cemb.py at s = 1. The series converges like Σ j^{−2}, so there is no tail problem.

| m | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| C_m | 1.458 | **1.497** | 1.463 | 1.343 | 1.274 | 1.246 |

Converged across N = 80, 120, 160 to about 1%. Since the modes are orthogonal, ‖ω(1)‖_{L²(wall)} ≤ max_m C_m |Aq| = **1.50 |Aq|**.

## 2. The glue term in the X-norm, honestly

Write νAq = ∂_t q − P(U·∇q + q·∇U). Then |Aq| ≤ ν^{−1}(|w| + U_∞|∇q| + s̄|q|), and

per unit time: |J_w| ≤ P_{b,L} · 1.5 · ν^{−1}(|w| + …) |v|, with P_{b,L} = 2ν/(Lb) · √(2π ln((b+L)/b)).

| b, L | P_{b,L} | glue rate ≈ 37·P_{b,L} | compare δ/2 |
|---|---|---|---|
| 7, 40 | 9.9e-4 | **0.037** | δ = 0.05 → 0.025 ✗; δ = 0.1 → 0.05 ✓ |
| 7, 80 | 5.7e-4 | 0.021 | δ = 0.1 ✓ (2.4×) |
| 10, 40 | 8.1e-4 | 0.030 | δ = 0.1 ✓ |

So the X-norm fix of 478 closes only with **δ ≈ 0.1**, not 0.05. The ν^{−1} in |Aq| eats the gain from C_tr2. At b = 7 the near count at δ = 0.1 is 44 (Galerkin), so this is affordable.

## 3. NEW CONCERN: strain anti-damping of the velocity energy inside the glue annulus [O]

The global Q-energy in 457 A1 is a velocity energy. On the annulus [b, b+L], the inner energy survives with weight χ², and it contains the stretching term ⟨S v, v⟩χ² ≥ −s(x)|χv|².
- s ≈ 0.3–0.1 in the wake for r = 7–47 (465 envelope and 458).
- The comparison counts (464) cover only D = {r < b}.
- 457 noted that the *pressure* interior part is "local, small (|∇U| ≤ 0.54)". The *strain* term itself is not small against δ, and nothing in 456–459 absorbs it on the annulus.

Options, each costed:
- **(a) Extend the strain-potential count over the annulus, r < b + L.** Weyl gives about ∫(s+δ)₊/(4πν) dA. The δ-part alone is |annulus|·δ/(4πν) ≈ 6780·δ/0.5, which is about 1300 modes at δ = 0.1 for L = 40. Too expensive.
- **(b) Thin annulus, L ≈ 1–2.** The strain region is small, so it can be counted. But P_{b,L} grows like 1/L, giving a glue rate of about 0.4. Fails.
- **(c) Weighted velocity energy in the annulus**, ρ = e^{−η min(x,X)}. This gives ηU_x damping in the wake, which beats s ≈ 0.1–0.3 only for η ≳ 0.3, and that is the steep-weight regime of 470–472. It also creates a weight-gradient pressure term ∫p∇ρ²·v, with the same wall-pressure structure as J_w but larger (η instead of 1/L). Likely fails.
- **(d) No velocity energy outside D at all.** Glue at r = b directly to the weighted vorticity energy, with Q's outer part controlled only through ω. The near-field velocity energy is then on D, with v|_{r=b} ≠ 0, so boundary flux terms ∮(p + ½|v|²...)v·n appear at r = b. These are the Schwarz-type interface terms that 457 eliminated.
- **(e) Velocity-form strain count restricted to the wake sector of the annulus**, plus diffusion-only control off-wake with no count. Off-wake, velocity energy has neither damping nor growth: s is small, of order 1e-2 by r = 20. It is only marginally non-decaying, so it needs δ_off ≤ s_off. That is plausible if s_off < δ/2 beyond some radius. The wake-sector area is about 2·6√(νx)·L, which gives about 100–200 modes at δ = 0.1. **Most promising.** It needs the angle-dependent envelope (465 already gives θ-bins).

## Status

C_tr2 is done. The glue closes at δ = 0.1 *given* the annulus is coercive. Annulus coercivity is now the open structural item. Option (e) is next. I would check it numerically with the existing machinery: a count of νA − s_env(r,θ) on [7, 47] Dirichlet with the θ-binned envelope.
