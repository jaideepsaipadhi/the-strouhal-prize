# 174 — Route (a): ring-decay bound for the potential part of the high-k ring commutator (v29)

Script: scripts/ring_decay.py → scripts/ring_decay.log (layout 34.7 / [37, 50] / 100) and scripts/ring_decay_90.log (S₁ = [37, 90]). mpmath, < 5 s.
Setting: 119-U / 173. y = sup_k a_k, where a_k is the core→ring commutator (L²(r ≤ ρ_b) data → L²(S₁)). Its crude bound at this layout is 119-U's (1.5/ℓ)(|k|Ωρ₀ + e^{−gap} + …), which tends to 9.65 as k → ∞ and is 48.9 at k = 120.

## 1. Split of λu on S₁ [PROVED]
Scope: Dirichlet/no-flux-edged harmonics only. That is all |k| ≥ 120 under the 172 split. For DtN-edged harmonics, (I−P) carries the exterior condition and q_f's R₂-coefficient differs. Sign convention as in 119-S, ∇q_f := −(I−P)f: f is supported in r ≤ ρ_b, so on r > ρ_b Pf = +∇q_f (the norms are sign-free), with q_f harmonic on (ρ_b, R₂) and ∂_r q_f = 0 at R₂ (f·n = 0 there). Per mode:
  q_{f,m} = β_m(r^{−m} + R₂^{−2m} r^m),  with harmonic conjugate q̃_{f,m} = β_m(r^{−m} − R₂^{−2m} r^m).
The equation λu + Mu + ∇p = f (M = transport + reaction − νΔ) gives λu = −∇q_f − PMu on S₁. So
  λψ = −q̃_f + ψ[−PMu],  p₁ = q_f + (the q_N and π pieces of 119-S).
The potential part of 119's ψ-piece plus q_f-piece is therefore
  T_pot f := −q̃_f ∇^⊥χ₁ − q_f ∇χ₁ on S₁.
These two terms point along e_θ and e_r, so they are pointwise orthogonal: |T_pot f| = |χ₁′|√(q_f² + q̃_f²).

## 2. Lemma 174-A (ring decay of the potential part) [PROVED; constants exact by quadrature]
‖T_pot f‖_{L²(S₁)} ≤ A‖f‖, where A := sup_m A_m and
  A_m² = ∫_{S₁} χ₁′²(q_m² + q̃_m²) r dr / ∫_{ρ_b}^{R₂}(q_m′² + m²q_m²/r²) r dr.
Proof: ‖T_pot f‖² = Σ_m |β_m|²·(numerator). Also ‖∇q_f‖²_{r>ρ_b} = Σ|β_m|²·(denominator) ≤ ‖(I−P)f‖² ≤ ‖f‖². The θ-average factors are common to both. For m = 0, q_f is constant on r > ρ_b (gauge 0), so it contributes nothing. □
χ₁ is the smoothstep in log r (119's), so rχ₁′ = s′(t)/ℓ.

| layout | ℓ | A₁ | A₂ | A₃ | A₁₀ | **A = sup** | 119-U limit | 116 crude floor √2(1.5/ℓ)(ρ_b/ρ_c′) |
|---|---|---|---|---|---|---|---|---|
| S₁ = [37, 50] | 0.301 | 2.341 | 1.317 | 0.881 | 0.141 | **2.34** (m = 1) | 9.65 | 6.61 |
| S₁ = [37, 90] | 0.889 | 1.079 | (log) | | | **1.08** (m = 1) | 3.27 | 2.24 |

A_m is computed for every m = 1…200 and decreases monotonically (log). For m > 200 the r^m parts are ≤ 2^{−400} relative on [ρ_b, ρ_c], so the numerator is ≤ (1.5/ℓ)²·ℓ·2ρ_c′^{−2m}(1 + 2^{−400}), and the denominator restricted to [ρ_b, ρ_c] is ≥ (1 − 2^{−400})·m(ρ_b^{−2m} − ρ_c^{−2m}). This gives A_m ≤ 1.4e-6, so sup = A₁. The 116-F formula evaluated at this layout gives an IND proxy floor of about 1.03. It is proved only for the proxy L_O and the μ_m pairing, and is not a certified lower bound on a_∞.

## 3. The remainder is OPEN: the vortical part on S₁
What is left is T_rem f := ψ[−PMu]∇^⊥χ₁ − q_N∇χ₁ + π∇χ₁ plus 119-U's commutator terms c_uρ₀ + c_gρ₁.
- The π part is Π_S (172: ≤ 0.224·4.98 = 1.1 at k = 120, 0.12 at 10⁴).
- Bounding ψ[PMu] and q_N by GLOBAL norms does not work. ‖νAu‖ ≈ N_k‖f‖ is dominated by the wall Stokes layer, and would give (1.5/ℓ)N_k ≈ 50 at k = 120, worse than the crude bound.
- Two inputs are missing.
  - **Lemma V (OPEN, corrected per referee): high-k vortical smallness on S₁.**
    - Advection does NOT damp. Along characteristics, (λ + Ū·∇)ω = 0 gives |ω| constant with phase e^{−ikΩs/U}. Where Ū·e_r > 0 (the wake), core vorticity reaches S₁ damped only by diffusion of that phase, roughly exp(−νk²Ω²s/U³).
    - That factor is large at k = 120 (exponent about 0.03·2800·s/1.7 ≈ 50·s for s ≳ 2), but proving it needs a streamline/wake-geometry argument, not a radial gap.
    - Off the wake, diffusive decay e^{−√(|k|Ω/ν)d} (exponent about 30) applies.
  - **Lemma V′ (OPEN): transport of the potential field.** With u ≈ ∇q_f/λ on S₁ (Δ∇q = 0), N(∇q) = O((|Ū|m/r + |∇Ū|)/|λ|)·‖∇q‖. This is small for |k| ≥ 120 but must be written.
  - On S₁, u is then potential up to that error. Hence PMu = P(Ū·∇u + (u·∇)Ū) restricted to S₁ is controlled by the potential field, and q_N by its gap-decayed harmonic.
  - It is a 105 §6.2-type statement (e^{−c√(kΩ/ν)g} for the solenoidal part), which is already used in the parametrix but not proved at this layout.
- IND expectation, given V and V′: a_k ≈ A + (1.5/ℓ)Π_S + small. That is about 3.4–3.5 at k = 120 (Π_S term ≈ 1.1), about 2.5 at k = 10³, and tends to 2.34 as k → ∞.

## 4. Consequence for Z₂ (route R3, 138's `best`, ρ_R′ = 0.073 carried, d = 0; conditional on Lemma V)
| y | 1.03 (138) | 2.0 | 2.34 | 3.0 | 48.9 (crude, 173) |
|---|---|---|---|---|---|
| R3 loss | 0.416 | 0.241 | 0.207 (k → ∞ limit) | 0.156 | 0.0015 |

With sup y ≈ 3.5 (binding at k = 120), the R3 loss is ≈ 0.13–0.14.

- At [37, 50], route (a) (given V and V′) gives a loss of ≈ 0.14, about ⅓ of 138's assumed 0.42, instead of the crude factor-280 loss.
- At S₁ = [37, 90] the potential constant is 1.08, i.e. the 138 regime (loss ≈ 0.41), if the parametrix overlap allows ρ_c = 90 < R₂ = 100 (126/138 constraint, unchecked).

## Status
| item | status |
|---|---|
| Lemma 174-A: potential part of a_k on S₁ ≤ 2.34 ‖f‖ ([37, 50]), 1.08 ([37, 90]), Dirichlet/no-flux-edged harmonics | **PROVED** (exact 1-D quadrature for m ≤ 200; tail majorant) |
| Lemmas V (vortical smallness on S₁, wake-streamline form) and V′ (potential-field transport) | **OPEN**: the two missing inputs |
| y and Z₂ at the R₂ = 100 layout | **REDUCED**: y ≈ 3.5, loss ≈ 0.14, conditional on V and V′ (vs 0.0015 crude, 0.42 assumed); a wider S₁ (unchecked overlap) gives ≈ 0.3 |

## Referee (2026-09-29)
Lemma 174-A ACCEPTED (A₁ = 2.3409 recomputed independently).
AMENDs, all applied:
- sign convention and Dirichlet-edge scope;
- 1.03 relabelled an IND proxy floor;
- Lemma V corrected (advection gives a phase, not decay; diffusion of the phase damps);
- Lemma V′ added;
- the Z₂ headline now includes Π_S (y ≈ 3.5, loss ≈ 0.14);
- log paths.
