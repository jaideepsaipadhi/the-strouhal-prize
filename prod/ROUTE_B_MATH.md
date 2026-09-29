# Route B — the mathematics (Sept 25)

Constants: ν = 2/Re_c ≈ 0.0431, k = 1/(2ν) ≈ 11.6, Ω ≈ 0.357, c₁ = νΩ² ≈ 0.0055, drag D ≈ 1.52.

## Lemma A — influence of exterior Reynolds-stress forcing (item 3). Closed modulo one input.

Let the k = 0 forcing beyond R₀ be the curl of the Reynolds stress F = −⟨(v₁·∇)v̄₁⟩, plus higher harmonics, which are smaller.

**Step 1 (decay of F).** By Lemma 2 (exponential kernel off Σ), v₁ decays like e^{−c₁(r−R₀)} along the wake and faster off it. So

  |F(y)| ≤ A₁² e^{−2c₁(|y|−R₀)} · 1_{wake strip of width 2√(ν|y|)} + (off-wake part, exponentially smaller),

where A₁ := sup_{r=R₀} |v₁|.

**Step 2 (response).** The k = 0 response is u = 𝔈 ∗ F, with 𝔈 the steady Oseen velocity tensor. 𝔈 has two parts:
- a potential part, bounded by (2π)⁻¹|z|⁻¹;
- a wake part, supported downstream of the source with factor e^{−k(|z| − z₁)}.

**Step 3 (effect on the interior).** Take x with |x| ≤ R₀/2. Every exterior source y lies at distance ≥ |y| − R₀/2 from x, and x is upstream of y or lateral to it (z₁ = x₁ − y₁ ≤ 0 whenever y is in the wake). So the wake part contributes ≤ e^{−kR₀/2}, which is negligible. The potential part gives

  |u(x)| ≤ (2π)⁻¹ ∫_{R₀}^∞ A₁² e^{−2c₁(s−R₀)} · 2√(νs) / (s − R₀/2) ds
      ≤ (2π)⁻¹ · A₁² · √(ν/R₀) · 4/(2c₁)
      =: K_ext A₁².

**Numbers.** K_ext = 1.21 at R₀ = 100, 0.85 at R₀ = 200, 0.70 at R₀ = 300.

**Only input left: A₁(R₀).** It is a sup of the k = 1 harmonic at one radius, and the ladder certificate gives it. Mathematically it is also bounded by Lemma 2′ applied to the certified interior mode: |v₁| ≲ ‖v₁‖_X W⁻¹, so A₁ ≲ ‖ω₁‖ R₀^{−1/2}. For the Re = 50 orbit (‖ω₁‖ ≈ 1.25), this gives A₁² ≲ 0.016 and a coupling of ≲ 0.02. That is small enough.

## Lemma B — B1's hypotheses V1/V2 (item 5). Reduced to one remainder constant.

Beyond R₀ write U = e₁ + D·𝔒 + w_rem, where 𝔒 is the drag Oseenlet per unit force (`oseenlet.py`, Lamb form).

**V1 (wake deficit).** The Oseenlet's streamwise deficit is ≤ D/√(4πνR₀): 0.206 at R₀ = 100, 0.146 at 200. With β = 1/(4ν), the margin is 1 − 2νβ − δ = 0.29 (R₀ = 100) and 0.35 (R₀ = 200). So V1 holds provided |w_rem| < 0.29.

**V2 (transverse velocity).** The Oseenlet's transverse velocity is ≤ D/(2πr) from the potential part, plus at most the same again from the wake part. So V2 needs

  2D/(2πr) ≤ √(2ν · margin / r),

which holds for all r ≥ 4.6. At R₀ = 100 it holds by a factor of about 5.

**Only input left:** |w_rem(r)| ≤ C_rem/r for r ≥ R₀, with C_rem ≲ 0.29·R₀ (≈ 29 at R₀ = 100). This is the steady certificate's exterior remainder bound. It is the same kind of statement as Lemma C below, applied to the nonlinear steady problem, so it needs no new ideas.

## Lemma C — the interior tail (item 2). The extrapolation is replaced by a structural argument.

For data supported in r ≤ ρ, the exterior solution beyond ρ is

  D_F·𝔒_drag + L_F·𝔒_lift + Σ_m (exact Oseen multipoles e^{kx} K_m(kr) e^{imθ} and their ψ-companions).

**Step 1 (exact rows for the Oseenlets).** Making the outer rows exact on the Oseenlets costs nothing: `d3q9.py` already does it for drag, and lift is the rotated field.

**Step 2 (the rest is an exact-mode residual).** What remains in the truncation error is the rows' residual on the multipoles. For the ω row this residual is the closed-form D17 Riccati identity, E_m = O(m⁴ z^{−2}) with z = kR ~ 10³. For the ψ row, a multipole's non-harmonic ψ-companion at r = R has size ∫_R^∞ (R/s)^{|m|} s|ω_m| ds = O(R^{−1/2}) relative to its amplitude.

**Step 3 (conclusion).** So the truncation error for fixed data is O(R^{−1/2}), summable over doublings. That replaces the geometric extrapolation.

**Consistency check.** Measured decay per doubling is 0.82 and 0.77. A pure R^{−1/2} law would give 0.71; the difference is the pre-asymptotic m-sum.

**Needed to make it airtight:** add the lift Oseenlet column (the same code as drag), and bound the multipole sum at z = kR. Both are explicit.

## Proposition D — assembly (item 6)

The k = 0 block constant satisfies

  ‖L₀⁻¹‖ ≤ b_in(R₀) / (1 − η_in) + K_ext A₁² · b_in(R₀),

where η_in = C_C R^{−1/2} comes from Lemma C, and the exterior term comes from Lemma A. This plugs into the ladder's Newton–Kantorovich inequality unchanged.

## What computation is left, reduced to the minimum

- **One run:** b_in at data support R₀ = 100 (`RD=100` in `d3q13.py`).
- **A₁(R₀):** a byproduct of C3. A crude a priori bound, A₁² ≲ 0.016, already makes the Lemma A term ≲ 0.02.
- **C_rem:** a byproduct of the steady certificate.
- **Lift Oseenlet column:** code, not computation.

Everything else above is closed-form.
