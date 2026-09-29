# ASM_K0CAP — K0O/K0F k=0 kernel bounds redone with the smoothed weight Ŵ_h (asm_k0cap_, round 1, awaiting referee)
Pure math. The only computation was a <1 s evaluation of closed-form constants. No MORNING_RUNS entry.
Notation as in ASM_K0O and ASM_K0F: a = 12.5, b = a/4, d(z) = |z| − z₁, C_Φ = 18.195, ω = −∇Φ*G (Y0 flux form of ASM_NORM_RB).
Weight (ASM_WNORM): Ŵ² = (1+r)(1+s(d)), with s(t) = h·tanh(t/h) and h = 1. Majorant: K̂(x) := Ŵ(x)∫ e^{−a d(z)/2}|z|⁻¹ Ŵ(y)⁻² dy over the data region |y| ≥ R, evaluated for |x| = ρ ≥ R.

## 0. Tools under Ŵ [PROVED]
(T1̂) s is increasing and concave with s(0) = 0, so it is subadditive. Hence s(d(x)) ≤ s(d(y)+d(z)) ≤ s(d(y)) + s(d(z)), which gives 1+s(d(x)) ≤ (1+s(d(y)))(1+s(d(z))). **T1 submultiplicativity HOLDS** for Ŵ, with constant 1: Ŵ(x) ≤ √(1+ρ)·√(1+s(d(y)))·√(1+s(d(z))).
(T2) The disc bound ∫_{|z|<L} e^{−b d(z)}/|z| dz ≤ 2π√(πL/(2b)) contains no weight. **It holds verbatim.**
(T3̂) s ≤ d, so √(1+s(d))·e^{−a d/4} ≤ √(1+d)·e^{−a d/4} ≤ 1.
(T4) FAILS under Ŵ. On |y| = r, Ŵ(y)⁻² ≥ 1/((1+r)(1+h)), so the angular integral is ≥ 2πr/((1+r)(1+h)). It is not O(√r). The √(1+d(y)) gain used in K0O region I and in K0F region N is lost where d(y) > h.

## 1. Pieces that carry over UNCHANGED [PROVED]
K0O §2–3 and K0F §2 use only (T1), (T2), (T3) and the inequality W(y)⁻²√(1+d(y)) ≤ 1/(1+|y|). Under Ŵ, the same chain is Ŵ(y)⁻²√(1+s(d(y))) = 1/((1+|y|)√(1+s)) ≤ 1/(1+|y|). With (T1̂) and (T3̂) the proofs are line for line the same, so:
- Ĉ_II ≤ 4π√(4π/a) = 12.60 (data ρ/2 < |y| ≤ ρ)
- Ĉ_III = K̂_out ≤ 60.84 (data |y| ≥ ρ)
- Ĉ_F ≤ 4π√(π/b)/(1−2^{−1/2}) = 43.018 (data |y| ≥ max(R, ρ/2))
All three are independent of R and ρ, so they hold at R = 200 and at R = 50.

## 2. Inner-data pieces are INFINITE under Ŵ [PROVED, lower bound on the majorant]
Claim: for every R ≥ 1 and every ρ ≥ 2R, with x = (ρ,0) and w := √(2ρ/a),
  K̂(x) ≥ c·ln((1+ρ)/(1+max(R,w))), with c = e^{−1/2}√(2/a)/(3(1+h)) = 0.04044.
The right side → ∞ as ρ → ∞ (it grows like ½c·ln ρ). So **Ĉ_I = Ĉ_N = ∞**. This holds at both R = 200 and R = 50, with data restricted to |y| ≥ R.
Proof. Take the upstream strip S = {y = (−σ, y₂): max(R,w) ≤ σ ≤ ρ, |y₂| ≤ w}. It lies in |y| ≥ R.
- z = x − y = (ρ+σ, −y₂), so d(z) = y₂²/(|z|+z₁) ≤ w²/(2ρ) = 1/a. Hence e^{−a d(z)/2} ≥ e^{−1/2}.
- |z|² ≤ (2ρ)² + w² ≤ 9ρ², so |z| ≤ 3ρ.
- s ≤ h and |y| ≤ σ + w ≤ 2σ give Ŵ(y)² ≤ 2(1+σ)(1+h).
- On the axis, d(x) = 0, so Ŵ(x) = √(1+ρ).
Integrating: K̂ ≥ √(1+ρ)·e^{−1/2}(3ρ)⁻¹·2w·∫dσ/(2(1+σ)(1+h)). Since √(1+ρ)·2w/(3ρ) ≥ 2√(2/a)/3, the claim follows. ∎
Values of the lower bound: 0.32 at ρ = 1e6, 0.50 at ρ = 1e10, 0.97 at ρ = 1e20. The growth is logarithmic and slow, but the bound is unbounded.
This is only a lower bound on the MAJORANT. So it shows that the K0O/K0F method gives ∞. That the OPERATOR itself is unbounded in all-Ŵ norms is the accepted ASM_N57B §1 result (the log L mechanism is the same: capped upstream data are collected by the wake paraboloid). I did not re-check that N57B's sector data can be placed in |y| ≥ R. By this section's geometry it is plausible, since the upstream strip is at |y| ≥ R.
Why the argument fails: in K0O region I, case B used T4b, a √(r/D) decay on {d(y) ≥ D}. Under the cap, Ŵ(y)⁻² stops decaying in d once d > h.

## 3. Recomputed constants
| constant | W (K0O/K0F, accepted) | all-Ŵ (Y0 = sup Ŵ²|G|, output Ŵ|ω₀|) | R1 mix (Y0 = sup W²|G|, output Ŵ|ω₀|) |
|---|---|---|---|
| C_I (R=200) | 54.06 | ∞ | 54.06 |
| C_II | 12.60 | 12.60 | 12.60 |
| C_III | 60.84 | 60.84 | 60.84 |
| C_F | 43.018 | 43.018 | 43.018 |
| C_N (R=200 / 50) | 24.83 / 25.01 | ∞ / ∞ | 24.83 / 25.01 |
| C_Φ·C_tot (R=200 / 50) | 1234.4 / 1237.8 | ∞ | 1234.4 / 1237.8 |
| L_ext = 4C_ΦC_tot/(1+R) (R=200 / 50) | 24.57 / 97.1 | ∞ | 24.57 / 97.1 |
R1 column [PROVED]: Ŵ(x) ≤ W(x), so K̂_mix ≤ K and every accepted W constant transfers unchanged. C_I at R = 50 is 53.93·√(1+1/50) = 54.47.
Bounded-range note: for ρ ≤ ρ_max, the lower bound in §2 is small, e.g. ≤ 0.32 up to ρ ~ 1e6. An explicit UPPER bound of the form Ĉ_N(ρ) ≤ A + B·ln(ρ/R) was NOT derived; it is OPEN.

## 4. Consequence for the adopted path (R-b)
Under R-b as written (Y0 = inf sup Ŵ²|G|, e = |ω₀|_{C^α_Ŵ}), the k=0 outward and far-sum bounds are infinite, so the exterior e-row constant and L_ext cannot be closed. This is consistent with, and adds to, ASM_N57B §1 (all-Ŵ unboundedness). The finite options are:
- (R1) Uncapped W² on the Y0 flux row. This gives the numbers above. The admissibility cost (a stricter upstream flux requirement, ~100× at R=100) is recorded in N57B. For the Lip step: the monomial Ŵ²|ω₀∇ψ₀| must become W²|·|, which needs W-weights on e and a₀. Under R1 the Lip bookkeeping of ASM_NORM_RB §4 is therefore NOT automatic; it is OPEN.
- (R2) A log-weakened output weight, Ŵ/(1+ln(1+ρ/R)). Its constant is not derived here.
- A decision is needed from asm_norm_rb / the referee. This item does not make it.

## 5. Status
PROVED: T1̂ submultiplicativity; T2 unchanged; T4 failure; Ĉ_II, Ĉ_III, Ĉ_F unchanged; Ĉ_I = Ĉ_N = ∞ (explicit log lower bound); R1 transfer.
ESTIMATED: none. Numbers were evaluated from closed forms in under 1 s.
OPEN: the Ĉ_N(ρ) log upper bound; R2 constants; Lip under R1; cylinder correction (whole-plane kernel only, as in K0O/K0F).
