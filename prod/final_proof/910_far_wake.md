# 910 — The far steady wake as an explicit expansion

DRAFT

## 1. Why this was needed
908 listed "explicit asymptotics of the steady wake beyond r ≈ 600" as missing. It is worse than that. The residual of the computed orbit had only been measured for r < 800. Measured further out it is

| test fields in | ‖F(ū)‖_{Z′}, steady part |
|---|---|
| r < 1,500 | 5·10⁻⁷ |
| r < 2,200 | 1·10⁻⁵ |
| r < 3,000 | 2.8·10⁻⁴ |

So **the figure 3.0·10⁻⁷ in 908 is right only for r < 800**. The computed wake slowly loses about 10⁻⁵ of its momentum, and far out the dual norm charges a lost force almost at full size. No finite grid repairs this well: a wake that is cut off, or slightly wrong at the end, sends node-to-node oscillations back upstream.

The remedy is to compute the far wake by hand.

## 2. The expansion
Use parabolic coordinates x + iy = (σ + iτ)², so σ = √r cos(θ/2), τ = √r sin(θ/2). The upper half-plane is σ,τ > 0, the wake axis is τ = 0. With W = −ΔΨ the steady Navier–Stokes equations are

  Ψ_τW_σ − Ψ_σW_τ = ν(W_σσ + W_ττ),  W = −(Ψ_σσ + Ψ_ττ)/(4(σ² + τ²)).  (1)

Write

  Ψ = 2στ + P(σ,τ) + Σ_{n≤N} Σ_j σ^{−n}(ln σ)^j ℓ_{nj}(τ).  (2)

2στ = y is the uniform stream. P is harmonic, a finite sum of real or imaginary parts of ζ^{−n}(ln ζ − iπ/2)^j with ζ = σ + iτ. The ℓ_{nj} decay like e^{−τ²/ν}, so the vorticity is confined to the wake.

**Proposition W.** For every N there are such functions with

 (1) = O(σ^{−N−3}(ln σ)^{J}) in the wake, and (1) = 0 outside it up to terms of size e^{−τ²/ν}.

They are determined by the constants p₀ and c_n, d_n (n ≥ 2 even).

*Proof.*
1. Put W = Σσ^{−2−n}(ln σ)^j w_{nj}(τ) and F_{nj} for the coefficients of Ψ − 2στ, including the expansion of P for large σ. Collecting powers of σ in (1) gives linear equations

   νw″_{nj} + 2τw′_{nj} + 2(n+2)w_{nj} = 2(j+1)w_{n,j+1} + R_{nj},  (3)

   where R_{nj} contains only orders below n. For n = 0 the right side is zero and w = c·τe^{−τ²/ν}: the classical wake.
2. w must be odd in τ and decay. For odd n the odd solution of the homogeneous equation decays only algebraically, so (3) has exactly one admissible solution. For even n the function v_n = H_{n+1}(τ/√ν)e^{−τ²/ν} solves the homogeneous equation. This gives the free constant c_n, and a solvability condition: the right side must be orthogonal to H_{n+1}. The term 2(j+1)w_{n,j+1} on the right contains a free multiple of v_n, which is chosen to meet the condition. So each even order may bring in one more power of ln σ, and no other obstruction occurs.
3. ℓ_{nj} follows from w_{nj} by integrating twice from τ = ∞. Its value at τ = 0 is a number b_{nj}, and Ψ must vanish there. The functions
   Re ζ^{−n}(ln ζ − iπ/2)^j (n odd), Im ζ^{−n}(ln ζ − iπ/2)^{j+1} (n even)
   are harmonic, vanish on the upstream axis σ = 0, and equal a multiple of σ^{−n}(ln σ)^j plus lower powers of ln σ on τ = 0. So a unique combination cancels all b_{nj}. For even n ≥ 2 one may add d_n Im ζ^{−n}, which vanishes on both axes.
4. What is left over in (1) starts at the first order that was not solved. Outside the wake W is exponentially small and Ψ is harmonic. ∎

The displacement effect of the wake on the outer flow, and its reaction on the wake, are contained in P. Nothing has to be matched.

`wake9.py` solves (3) by Chebyshev collocation, 73 points on 0 < τ < 8√ν. The residual of (1) relative to its largest term is

| N | r = 10² | 10³ | 10⁴ | 10⁵ | rate |
|---|---|---|---|---|---|
| 0 | 1.2·10⁻¹ | 4.2·10⁻² | 1.4·10⁻² | 4.4·10⁻³ | r^{−1/2} |
| 1 | 3.2·10⁻² | 3.3·10⁻³ | 3.3·10⁻⁴ | 3.3·10⁻⁵ | r^{−1} |
| 2 | 2.0·10⁻² | 9.4·10⁻⁴ | 3.7·10⁻⁵ | 1.4·10⁻⁶ | r^{−3/2} ln |
| 3 | 6.1·10⁻³ | 8.6·10⁻⁵ | 1.0·10⁻⁶ | 1.2·10⁻⁸ | r^{−2} ln |
| 4 | 2.6·10⁻³ | 1.6·10⁻⁵ | 8.1·10⁻⁸ | | r^{−5/2} ln² |
| 5 | 9.7·10⁻⁴ | 1.7·10⁻⁶ | 4·10⁻⁹ | | r^{−3} ln² |

exactly the predicted rates.

## 3. How good it is
**Dual norm of the residual.** With the constants of §4, test fields on r > R_g, and only ην‖∇z‖² in the test norm:

| N | R_g = 1,500 | 3,000 | 10,000 |
|---|---|---|---|
| 0 | 1.2·10⁻¹ | | |
| 2 | 4.1·10⁻⁴ | | |
| 4 | 1.9·10⁻⁵ | 3.4·10⁻⁶ | 1.7·10⁻⁷ |
| 5 | 2.7·10⁻⁶ | 3.4·10⁻⁷ | 9·10⁻⁹ |
| 6 | **7.3·10⁻⁸** | **6.8·10⁻⁹** | |

The first-order wake alone (N = 0), which is what one usually finds in the literature, is off by six orders of magnitude.

**No decay beyond is needed.** The bound for r > R_g includes everything out to infinity: the contributions of the shells r ~ 4^jR_g decrease geometrically.

## 4. The constants
p₀, c₂, d₂, c₄, d₄ are fitted to the computed mean flow on 900 < r < 2,500 (velocities, least squares, `wakefit.py`): p₀ = −0.70258, c₂ = −34.0, d₂ = −3.09, c₄ = −384, d₄ = −211. The largest velocity difference is 1.2·10⁻⁶ at r = 900 and 1.4·10⁻⁷ at r = 2,500, where the wake deficit is 0.04. −2p₀ = 1.4052 is the drag coefficient.
