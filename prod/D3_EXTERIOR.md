# D3 — the exterior-transfer lemma

## Setting

- Harmonic k, spectral point λ = ikΩ.
- Wake weight W = √(1+r)·√(1+r−x₁), flow in the +x₁ direction.
- Base-flow deviation w = U − e₁. From the steady asymptotics (B1 citation, Babenko / Galdi Ch. XII):
  - |w| ≤ C_U W⁻¹
  - |∇ω_U| ≤ C_U r^{−3/2} e^{−(r−x₁)/(4ν)}
- **Data norm Y.** ‖g‖_Y = sup W⁴|g| on vorticity rows.
- **Output norm X_k.**
  - k ≥ 1: ‖v‖ = sup |ψ|/r + sup W²|ω|
  - k = 0: ‖v‖ = sup |ψ|/r + sup W|ω| [v51: + sup_{r≤R₀} W|∇ψ₀| (velocity row a₀^W, uncapped, Fix(S); C_u^W ≈ 61 IND, final_proof 213 §3)]

  The steady Oseen wake only decays like r^{−1/2}, so for k = 0 the right weight is W, not W². This was checked numerically: with W² the k = 0 bound grows like R^{1.6} (1863 → 5767 from R100 to R200).

## The key reformulation

The truncated operator T_R is the interior operator on 1 < r < R, closed at r = R by the exact Oseen DtN for ψ and ω. It is **exactly** the full linearised operator L_λ, except that the base flow is replaced by

  Ũ = U for r < R,  Ũ = e₁ for r > R.

Hence

  L_λ = T_R + Δ_R,  Δ_R v = 1_{r>R} [ (w·∇)ζ + (v·∇)ω_U ],

written in vorticity form, with ζ = curl v. There is no DtN error term separate from Δ_R: an exact DtN for Ũ is exactly what T_R is.

If ‖T_R⁻¹ Δ_R‖_{X→X} =: η(R) < 1, then L_λ is invertible with

  ‖L_λ⁻¹‖_{Y→X} ≤ b(R) / (1 − η(R)),

where b(R) = ‖T_R⁻¹‖_{Y→X} is the certified number.

## Lemma (exterior error)

For each fixed k, η(R) ≤ C_k R^{−1/2}. The constant C_k depends on ν, k, Ω and C_U, but not on R.

## Proof

Write g = Δ_R v, which is supported in r > R. In r > R the operator T_R is the free Oseen operator, so

  T_R⁻¹ g = E g + (interior correction),

where E is the whole-plane Oseen resolvent. The scalar kernel is

  K_λ(x) = (2πν)⁻¹ e^{x₁/2ν} K₀(√(1+4νλ)|x|/2ν).

For |x| ≥ 1 it satisfies

  |K_λ(x)| + |∇K_λ(x)| ≲ |x|^{−1/2} exp(−[Re√(1+4νλ)·|x| − x₁]/2ν).

The interior correction is T_R⁻¹ applied to the mismatch that E g leaves on r ≤ R, and it is bounded by b(R) times that mismatch. So

  η(R) ≤ ‖E g‖_{X, r>R} + b(R) · τ(R),

where τ(R) is the Y-size of E g's influence on r ≤ R.

### (a) Size of g

k ≥ 1 (|ζ| ≤ W⁻²):
- Advection term: |w||∇ζ| ≲ W⁻¹·W⁻²·(νr)^{−1/2}, using local parabolic regularity with lateral scale √(νr).
- Velocity term: the Biot–Savart moment split of Lemma 2′, with Γ = 0 (Kelvin, λ ≠ 0), gives |v| ≲ r⁻¹, so |v||∇ω_U| ≲ r^{−5/2}, confined to the wake.

k = 0 (|ζ| ≤ W⁻¹):
- |w||∇ζ| ≲ r^{−3/2} in the wake.
- |v| ≲ W⁻¹, so |v||∇ω_U| ≲ r⁻², in the wake.
- Off the wake, both terms are exponentially small.

### (b) Advective and diffusive feedback: exponentially small

- A source at y influences x only through K_λ(x − y).
- The wake part of g (x₂ = O(√(νr)), r > R) lies downstream of every point of the disk r ≤ R. For such pairs (x − y)₁ ≤ −|x − y| + O(√(νR)), so the exponent is ≤ −|x − y|/(2ν) · (1 + O(R^{−1/2})).
- Integrating over y beyond R, only a shell of thickness O(ν) contributes. The contribution is ≲ ν · sup_{r∈(R, R+ν)} |g| ≲ R^{−3/2} (k = 0, the worse case) in sup norm, and ≲ R^{−1/2} after the W⁴ weight near the axis, where W ≍ √R.
- Off the wake, |w| ≲ r⁻¹ (potential flow) and ζ ≲ W⁻⁴·‖f‖, so g ≲ r⁻⁵. Weighted by W⁴ ≍ r⁴, that is ≲ R⁻¹.

### (c) Elliptic feedback: velocity induced inside by exterior vorticity

- Let δζ = E g in r > R.
- Its induced velocity at |x| ≤ R is ∫ δζ(y)(x − y)^⊥ / (2π|x − y|²) dy.
- Wake cancellation: across any wake cross-section, ∫ δζ dx₂ equals the jump in δu₁ across the wake, which is zero because the perturbation velocity has the same limit on both sides (it decays off the wake). So δζ is laterally a dipole sheet, with moment per unit length ≲ sup|δu| · √(νr).
- Dipole kernel ≲ |x − y|⁻², so the induced velocity is ≲ ∫_R^∞ sup|δu|(r) √(νr) r⁻² dr.
- With sup|δu| ≲ R^{−1/2} (k = 0; smaller for k ≥ 1), this is ≲ R^{−1/2} · R^{−1/2} = R⁻¹.
- The resulting interior mismatch, as ψ-data at r = R, is O(R⁻¹) × R (the ψ/r normalisation). That gives ≲ 1 · R⁻¹ · R^{1/2} in the Y-weight of the ψ-DtN row, which is O(R^{−1/2}).

### (d) Exterior part of the output

- ‖E g‖_{X, r>R}: for k ≥ 1, ‖K_λ‖_{L¹} ≤ C/c(λ) with c(λ) = νk²Ω² + O(ν²). Sizes from (a), times the X weights, give ≲ R^{−1/2}.
- For k = 0, the steady Oseen kernel integrated along the wake gives the same order: the r^{−3/2} source accumulates to r^{−1/2}·R^{−1/2} relative to the W weight.

### Conclusion

Adding (b), (c) and (d): η(R) ≤ C_k (1 + b(R)) R^{−1/2}. ∎

## Consequence

The certified bounds grow only logarithmically:
- k = 2 (X₂ norm): 245 → 276 from R100 to R200.
- k = 0 (X₀ norm): 41.2 → 44.5 → 48.9 from R50 to R200.

Therefore b(R) · η(R) ≲ log R · R^{−1/2} → 0, and the certified truncated inverse transfers to the exterior problem for R large. Together with the angular-resolution rule, this closes D3 **qualitatively**.

## What is NOT done — stated plainly

The constants C_k have not been evaluated. The lemma shows the product tends to zero; it does not yet show b(R)·η(R) < 1 at R = 200. My earlier crude sup-norm estimate of the same term was about 2 × b, which was hopeless. The sector argument above removes the O(1) part: only an O(ν) shell and O(R^{−1/2}) dipole terms survive. But a number is still needed.

That number is a 1-D quadrature job: the kernel bounds K₀, K₁ along the wake, the dipole-sheet integral, and the shell integral, with C_U taken from the computed base flow (w at r = R). This is cheap, but it is its own item, **D3-q**.

---

## D3-q — direct measurement (Sept 25) — the lemma's k = 0 claim FAILS pre-asymptotically

**Method** (`d3q.py`). Use nested grids with identical radial nodes: common h = ln 200/72, Nt = 48. Then

  D = P_small (T_big⁻¹ − T_small⁻¹)

is exactly the effect, on the interior solution operator, of replacing uniform flow in the shell (R_s, R_b) by the true base flow. Norms are the certified ones. The shell error is estimated as η_shell ≈ ‖D‖ / ‖T_s⁻¹‖.

| k | shell 53 → 103 | shell 103 → 200 |
|---|---|---|
| 0 | ‖D‖ = 9.97, η ≈ 0.25 | ‖D‖ = 17.0, η ≈ 0.39 |
| 2 | ‖D‖ = 1.99, η ≈ 0.011 | ‖D‖ = 5.77, η ≈ 0.028 |

**Reading.**
- **Neither shell error decays with R.** Both grow per doubling, contradicting the R^{−1/2} rate claimed above. The lemma's argument is at best asymptotic, and is not visible at R ≤ 200.
- **k = 2.** η is small (~0.03 per doubling), so b·η < 1 closes numerically if the tail stays near this level. But without decay, the tail sum is not controlled by the lemma as written.
- **k = 0.** The change of the WALL vorticity alone is 7.7, out of b = 43.8, and it is driven by data near the body. Together with b(R) growing ~ +4 per doubling, this says the steady inverse in this norm pair is **log-divergent in R**: the continuum operator is not bounded Y → X₀.

  The likely mechanism is the 2-D steady net-force term. The drag enters the ψ far-field row (a.Rn · s_src · D), and the Oseen far field of a net force is not captured by any fixed algebraic weight. This is the Stokes/Oseen-paradox structure that Galdi's X^{2,q} handles by separating the force.

**Consequence.** D3-q is NOT closed. The fix for k = 0 is structural, not a tuning:

  v = F · 𝔈 + ṽ,

where 𝔈 is the Oseen fundamental solution (explicit), F is the net force (one scalar unknown per component), and ṽ is certified in the decaying norm. Then re-measure η_shell for ṽ. For k ≥ 1 there is no net-force term (Γ = 0, exponential decay), and the only open point is why η_shell grows. One candidate: the steady base flow U itself differs between the two grids. That is base-flow truncation error, which should be separated out by using the same U on both grids.

The earlier lemma in this file stands as heuristic only.

## D3-q, round 2 — both fixes run (Sept 25); the real culprit is the far-field row itself

Scripts: `d3q2.py` (frozen base flow, optional force split), `d3q3.py` (uniform flow in the shell), `d3q4.py` (parity split).

| test | k=0, shell 103→200 | k=2, 53→103 | k=2, 103→200 |
|---|---|---|---|
| original (own U per grid) | ‖D‖ 17.0 (η 0.39) | 1.99 (0.011) | 5.77 (0.028) |
| FROZEN base flow | 17.0 (0.38) | 1.98 (0.011) | **1.71 (0.0083)** |
| FROZEN + drag-mode split | 17.0 (0.38) | — | — |
| UNIFORM flow in shell | **17.1 (0.39)** | — | **1.72 (0.0084)** |

**Findings.**

1. **k = 2.** The earlier growth was base-flow truncation: each grid computed its own U. With U frozen, η falls from 0.0112 to 0.0083 per doubling (≈ R^{−0.43}, close to the predicted R^{−1/2}). The uniform-shell test gives the same number, so the physical shell term is negligible and what remains is the far-field row's own error.
   - Extrapolating the tail geometrically (ratio ≈ 0.86 per doubling, conservative) gives η_total(200) ≲ 0.05. That is **≪ 1**.
   - k ≥ 1 therefore closes numerically. Making it rigorous needs a bound on the discrete far-field-row error, not on the physics.

2. **k = 0.** Neither fix changes anything, and with uniform flow in the shell the error is unchanged (17.1). So the ENTIRE k=0 cut-off error is non-transparency of the steady far-field row, not base-flow physics and not the drag mode. It is present in both symmetry classes: θ-odd data 18, θ-even data 33. So it is not only a missing lift/circulation mode.

   The mechanism is consistent with the ψ outer row treating the exterior ψ as harmonic plus a drag source. For steady Oseen flow the wake vorticity leaving through r = R contributes a non-harmonic part of ψ. The wake half-width at R is √(νR) ≈ 3, only a few angular cells, so this is an O(1) error.

**Consequence.** D3 for k = 0 needs an exact steady Oseen DtN for the coupled (ψ, ω) system. That means adding to the ψ row the Biot–Savart contribution of the exterior Oseen vorticity, which the ω-DtN modes already determine. The alternative is a certified bound on the current row's error. This is a boundary-condition construction, not another measurement.
