# 588 — Two lemmas that cut the exterior cost: m=0 diffusive insensitivity, and the far-wake conveyor. Map cost 2796 s → 642 s, phase-mode test intact.

## Lemma 1 (m=0 edge insensitivity)
Let δu solve the homogeneous m=0 problem δu_t = ν(δu″ + δu′/r − δu/r²) on 1<r<R, with δu(1,t) = 0, δu(R,t) = δ(t) and δu(·,0) = 0. Then

  |δu(r,t)| ≤ √(R/r) · sup_{s≤t}|δ(s)| · erfc((R−r)/(2√(νt))).

*Proof.* Put v = √r δu. Then v_t = ν(v″ − (3/4) v/r²). The potential term is dissipative, so by the comparison principle on (1,R), |v| is bounded by √R sup|δ| times the solution of the heat equation on the half-line x = R − r with unit boundary value. That solution is erfc(x/(2√(νt))). ∎

**Consequence.** For a circulation error δΓ at R, δ = δΓ/(2πR) and

  |δψ₀(R)| ≤ ∫₁^R |δu| dr ≤ (1 + O(√(νT)/R)) · 2√(νT/π) · δΓ/(2πR) = 0.0031 δΓ

at R=48 over one period (ν=0.04, T=16.4). At r ≤ R−6 the interior is affected by less than erfc(3.7) ≈ 2e-7.

So **the Kelvin circulation needs no special accuracy**: a 1% error in Γ (≈0.007) moves ψ₀(R) by 2e-5. This matches m0sens.py (edge +2% gives 2.5e-3 relative in ψ₀ ≈ 0.01). It also explains 581–585: those routes prescribed ψ₀(R) directly and so bypassed this smoothing.

## Lemma 2 (far-wake conveyor)
For exterior vorticity at r′ ≥ x_c in the thin far wake (|y′| ≲ c√(νx′/U)):
- **The multipole weights reduce to the line circulation.** ψ_ind,m(R) = (1/2π)∫ ζ (R/r′)^m e^{−imθ′}/(2m) dA′ = (1/2π)∫ γ(x′) (R/x′)^m/(2m) dx′ · (1 + O(m² ⟨y²⟩/x′²)), with γ(x) = ∫ζ dy and ⟨y²⟩ ≈ 2νx/U.
- **The line circulation is transported.** Integrating the strip equation in y gives γ_t + ∂_x(Ūγ) = ν γ_xx − ∫∂_y(v′ Ω̄_W) dy − ∂_x∫u′Ω̄_W dy. The last two terms are boundary terms (zero) and a slowly varying correction carried by Ω̄_W ~ x^{−1/2} with u′ ~ x^{−1}. To leading order, γ(x,t) = γ(x − Ut, 0), a conveyor.

The relative error at the cut is O(2m²ν/(U x_c)) + O(νT/x_c²): 8e-4 at m=1, x_c=100. Higher m are suppressed further by (R/x_c)^m.

So the strip only needs to cover 36 < x < x_c. Beyond x_c, a particle conveyor carries the circulation flux leaving the strip end (and, for the phase-mode test, the initial far wake from W), and it adds its closed-form multipole sum to q_m.

**Check (conv.py; strip driven by the exact disc states; q_m error against exact over T/2):**

| strip end | m=1 | m=2 | m=4 | m=8 |
|---|---|---|---|---|
| x=400 (+conveyor) | 1.53% | 1.49% | 1.51% | 1.79% |
| x=100 (+conveyor) | 2.00% | 1.64% | 1.63% | 1.97% |
| x=70 | 2.02% | 1.94% | 2.28% | 2.79% |
| x=60 | 4.9% | 4.5% | 4.2% | 4.3% |

The ~1.5% floor is the strip's own error near R, the same as in 579–587. The cut is safe down to x_c ≈ 100 and degrades below 70.

## Full-period phase-mode test with the cut (x1=100 + conveyor, all else as 587)
| | defect r<10 / 20 / 30 / 40 / 48 | μ | wall time (4 sweeps, 2 cores) |
|---|---|---|---|
| 587: x1=400 | 0.0121 / 0.0068 / 0.0057 / 0.0089 / 0.0171 | 0.9986 | 2796 s |
| **x1=100 + conveyor** | **0.0148 / 0.0078 / 0.0064 / 0.0110 / 0.0186** | 0.9973 | **642 s** |

Picard convergence is unchanged: |dQ|/|Q| 1.9, 5.3e-2, 3.8e-4, 1.9e-5.

## Remaining cost levers
- (Lemma 3, numerical: Picard gain ≈ 0.05–0.1.) Three sweeps reach 4e-4, so for Arnoldi use 3 sweeps, not 4.
- Port the strip to C (numpy RK4 + FFT BS now), expected ~10×.
- With both, one map application is ~1 min and a 13-vector Arnoldi is ~15 min.
