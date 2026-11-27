# 530 — The Fourier-in-time NK has a fatal time tail. The shooting (period-map) formulation removes it. Sizes of P_N.

## Fields on the R48M176 orbit (max over θ and 6 times; `gradU.py`)
- sup|∇U| = 6.5, at the wall.
- Stretching reduced to its useful part:
  - the rotation part of v·∇U is skew and goes into C;
  - only the compressive strain eigenvalue e remains;
  - minus the Hardy allowance ν/(8(r − 1)²), keeping ν′ = ν/2.
- S_eff = (e − a)₊, per radius:

  | r | 1.05 | 1.21 | 1.5 | 2 | 3 | 5 | 8 | 20 | 47 |
  |---|---|---|---|---|---|---|---|---|---|
  | sup S_eff | 0.54 | **1.05** | 0.79 | 0.58 | 0.42 | 0.35 | 0.28 | 0.12 | 0.045 |
  | local angular M needed, ε = 0.05 | 24 | 39 | 42 | 48 | 64 | 96 | 134 | 221 | 317 |

- **Spatial P_N with local resolution κ_c(x) = √(S_eff/(ν′ε)): ≈ 1.2e4 real dofs at ε = 0.05, 3e4 at ε = 0.02.**
  That is small, provided the basis is adaptive in space. A polar basis with a global M per radius wastes most of it.

## Time tail of S in the Fourier-in-time formulation (529 §3)
- ∂_t is skew, so high harmonics decay only through resonance: spatial scale |U|/(kΩ), then viscosity. This gives
  ε_t(K) ≈ sup S_eff|U|²/(ν′K²Ω²).
  - sup S_eff|U|² = 0.59 at r = 1.25, the boundary layer, where |U| ≈ 0.5 and the strain is large.

  | K_t | 10 | 16 | 24 | 36 |
  |---|---|---|---|---|
  | ε_t | 2.0 | 0.78 | 0.35 | 0.16 |

  ε_t = 0.02 needs **K_t ≈ 100**.
- Non-resonant high-k, low-κ directions are worse: ‖(ikΩ + C)⁻¹‖ ~ 2/(kΩ), giving ε_t ~ 2e/(kΩ) ≈ 5/k.
- **The time-Fourier NK is killed as a certificate operator.** x̄ can stay time-Fourier (K = 10 resolves the orbit); the operator cannot.

## Shooting formulation: F(x₀, Ω) = Φ_{2π/Ω}(x₀) − x₀, bordered by the phase condition
- **No time truncation.** Time is integrated, so the time tail is gone. The only truncation is spatial.
- **Spatial tail of the period map.** On the tail (νκ² > S_eff), the energy identity gives decay at rate ≥ 2(ν′κ² − S_eff), while advection mixes
  without creating energy. Over one period T = 16.4, a tail mode loses e^{−(ν′κ² − e)T}. At κ = 2κ_c that is about e^{−3ν′κ_c²T} ≈ e^{−10}.
  The cross-coupling problem of 528 becomes a Gronwall statement along the flow, not a static Schur complement. The cell-Péclet constraint is gone,
  because the advection is integrated exactly by the integrator, not split.
- **The rigour moves into the validated integrator**, the 516–519 line:
  - the a-posteriori defect of the numerical trajectory and of the linearised flow;
  - the propagation bound ‖Φ(t, s)‖ ≤ exp(∫ sup S_eff) from the energy identity, which needs no resolution.

  This is exactly where the stepper (integ6c) stands. What it lacks: an off-node defect bound in V′, and interval arithmetic.
- **NK numbers in shooting form** (L² proxies, bordered):
  - b_s = ‖(I − M)⁻¹‖ ≈ 4.5 on the complement (523, G-norm Krylov). With the amplitude mode, ≤ κ_eff/(1 − μ_a) ≈ 3.5·5 = 17.
  - Y₀,s = ‖(I − M)⁻¹(Φ_T(x̄₀) − x̄₀)‖. The defect Φ_T(x̄₀) − x̄₀ ≈ ∫Φ(T, s)F(x̄(s))ds is the 520/526 forced response:
    ≈ 8e-6 (L², M = 176) at its saturated value, and the amplitude projection is negligible (527). So **Y₀,s ≈ 4.5·8e-6 ≈ 4e-5**.
  - Z₂,s = ‖D²Φ_T‖ ≲ T·L·Φ*³ ≈ 16·4·3³/… On the order of 10²–10³, which is crude.
  - 2·Y₀,s·b_s·Z₂,s ≈ 2·4e-5·17·(2·10²) ≈ 0.27, crude. The margin depends on Z₂,s, which is the next quantity to pin down.
    It is ∫Φ(T, s)B(Φ(s)v, Φ(s)w)ds, measurable with the stepper by second-order variations.

## gkc
1. Fourier-in-time NK with a polar or Oseen split: killed (528).
2. Fourier-in-time with C(I + K): killed by the time tail, K_t ~ 100+.
3. **Shooting on the period map with a validated integrator: alive.** P_N is about 1e4 adaptive dofs, there is no time truncation, and the existing
   stepper is the right tool. Open items: Z₂,s, a rigorous integrator defect, and the tail Gronwall constant.
