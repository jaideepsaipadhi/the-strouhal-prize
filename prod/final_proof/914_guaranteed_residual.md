# 914 — Guaranteed bounds for the residual of the orbit

**Status.** Lemmas 1–4 are proved by hand. The evaluation is a computer calculation with proved error bounds for the interpolation and the rounding.
**Result: ‖F(ū)‖_{Z′} ≤ 2.04·10⁻⁷ for the orbit of 913 §6, on the whole exterior and for all harmonics.** The closing inequality with guaranteed constants allows 2.85·10⁻⁷ (922; the first version in 912 §7 had 1.1·10⁻⁶). A second program finds the upper bound 1.55·10⁻⁷ (921).

> **Correction (30 December, see 923 §3 (1)).** At the circles r = R_k, k ≤ 3, the vorticity has a tiny jump, and the integration by parts leaves terms on the circle. They were missing here. They add 1.7·10⁻⁹ to harmonic 0 and less than 10⁻¹¹ to the others, and the correction outside costs less than was assumed. The total is 2.038·10⁻⁷, so the result stays. The new table is in 923 §4.

## 1. What is guaranteed here, and what is not
Until now every number in the proof was a floating-point number. This document replaces the first of them: the error ‖F(ū)‖ of the computed orbit. The estimate is that of 913. What is new is that every step from the coefficients of the orbit to the final number comes with a proved error bound.

The other constants of the closing inequality (condition (A), the certificates, b_XX; see 912 §7) are still floating-point numbers. And the programs have not been checked by anyone else.

## 2. The flow, exactly
The orbit must be a definite function, not "the output of a program". Knots, coefficients and constants are floating-point numbers, taken as exact rational numbers.

**The angular map.** With r = e^ρ,

 Θ(ρ,x) = C(ρ)[(1−d)x + d sinh(γx)/γ],  C^{−2} = 1/m² + r²/(4(r+100)),  d = 0.02, m = 2.2,

and γ(ρ) > 0 is defined by Θ(ρ,1) = π. For |y| < (r+100)^{1/2} the spacing is almost uniform, outside it grows geometrically. The knots in x are n/52, for harmonic 0 n/104.

**The harmonics.** ψ_k for k = 1,…,17 is a tensor spline of degree 11 in (ρ,x) for r < R_k. Beyond R_k it is zero, for k ≤ 3 a sum of explicit potentials c_n r^{−n}cos nθ (or sin nθ). For harmonic 0 and r < R₀ = 199,297 (the knot 199,296.80; the first version said 201,300)

 ψ₀ = (r − 3r^{−3} + 2r^{−5}) sin θ + κ₁P₁ + κ₂P₂ − H(ρ)(1−x) + spline.

- P₁ + P₂ is the potential part of the explicit wake of 910, a sum of terms Re c r^{−n/2}e^{−inθ/2}(½ ln r + iθ/2 − iπ/2)^j. P₁ contains the terms n ≤ 3 and is switched on at r ≈ 45, P₂ the terms 4 ≤ n ≤ 8, switched on at r ≈ 600. The switches are κ_i = ½erfc(−β_i ln(r/r_i)), β = 3 and 8, and zero where this is below 10⁻³⁰.
- H = κ₁P₁ + κ₂P₂ at θ = 0. So the explicit part vanishes on the axis, and so does the spline.
- The localised part of the wake (the functions ℓ_nj of 910) has been put into the spline by interpolation. This changes the flow by less than 2·10⁻¹⁴.

For r > R₀ the steady flow is the explicit wake itself. (915, 916 and 917 use a spline for the localised part beyond R₀ as well. The difference is about 10⁻¹⁴; 919 §8 shows that it does not matter.)

**The jumps.** At r = R_k the two formulas for ψ_k do not agree exactly. The flow is therefore corrected outside: with the jumps J₀ = [ψ_k], J₁ = [∂_ρψ_k] and s = ln(r/R_k),

 ψ_k := formula − J₀(θ)(1+2s)(1−s)² − J₁(θ)s(1−s)²  for 0 < s < 1.

This keeps ψ_k and its first derivative continuous, so the velocity is in H¹.

**Lemma 1 (the price of a jump).** Let w be the velocity of this correction, A₀ ≥ ‖w‖₂ and A₁ ≥ ‖rω_w‖₂ on the half plane. Then it changes the residual by at most

 (4/ην)^{1/2}(2.02A₀ + νA₁/R_k) + 2C₀^{−1/2}kΩA₀.

*Proof.* The nonlinear terms are div(U⊗w + w⊗U), and |U| ≤ 1.01 for r > R_k. So they pair with ∇z. The term with w⊗w is smaller than the slack in 1.01. The viscous term is ν∫ω_wω_z, the time derivative kΩ∫w·z. ∎

`ends914.py` computes the jumps on the last cells: the correction adds at most 9.7·10⁻¹⁰ at r = R₀ and 1.5·10⁻¹² for the harmonics 1 to 3. The same lemma covers the places where a switch is cut off.

## 3. The residual at the nodes
**Coordinates.** Put W_k = r²ω_k and t = 1/Θ_x. All derivatives are taken in (ρ,x). Then

 W = −(ψ_ρρ + Aψ_ρx + Cψ_xx + Bψ_x),
 A = −2Θ_ρt, C = (1+Θ_ρ²)t², B = −(1+Θ_ρ²)t³Θ_xx + (2Θ_ρtΘ_ρx − Θ_ρρ)t,

and g_k = ρ_k r²Θ_x is

 g_k = ikΩΘ_xW_k + r^{−2}Σ_l[ψ_{l,x}(W_{k−l,ρ} − 2W_{k−l}) − ψ_{l,ρ}W_{k−l,x}] − νr^{−2}Θ_x[W_ρρ + AW_ρx + CW_xx + BW_x − 4(W_ρ − Θ_ρtW_x) + 4W]_k.

The nonlinear term is a determinant, so the angular map drops out of it.

**The cells.** The knots of all harmonics are nested. On each cell of the common mesh every spline is one polynomial. Cells wider than 0.0095 in ρ (0.0101 for r > 6,000) are divided. This gives 2,569 × 104 cells.

**Two errors.** On each cell g_k is evaluated at 16 × 16 Gauss nodes and replaced by the interpolating polynomial g̃_k. The difference has two sources, the interpolation and the rounding. Both are bounded by one number, a *majorant*: the value of the same formula with every term replaced by an upper bound of its absolute value and every minus by a plus. The same code computes g (mode 0) and its majorant (mode 1).

**Lemma 2 (interpolation).** Let f be continuous on the square [−1,1]². For each real s let f(·,s) and f(s,·) be analytic in the ellipse with foci ±1 and semi-axes (R ± R^{−1})/2, and bounded there by G₁ and G₂. Let I be the interpolation at the m × m Gauss nodes. Then

 ‖f − If‖_{L²} ≤ 4(ε₁ + ε₂),  ε_i = 2G_iR^{−(m−1)}/(R−1).

*Proof.* A function of one variable has a polynomial p of degree m − 1 with |f − p| ≤ ε (truncate the Chebyshev series). The Gauss weights are positive and add up to 2, and the rule is exact for |I(p−f)|². So ‖I(p−f)‖₂ ≤ √2ε and ‖f − If‖₂ ≤ 2√2ε. In two variables write f − I₁I₂f = (f − I₂f) + I₂(f − I₁f). The first term has norm at most √2·2√2ε₂. For the second, ‖I₂h‖² = Σw_s‖h(·,s)‖² ≤ 2(2√2ε₁)². ∎

For the majorant on the ellipse a polynomial Σc_{pq}T_p(ξ)T_q(η) is bounded by Σ|c_{pq}|(R^p + R^{−p})/2. Only one variable is complex at a time; this keeps the bounds of high polynomial coefficients harmless. R is one of 4, 6, 10, 16, 24, whichever is best.

**Lemma 3 (rounding).** Let u be the unit roundoff. Every term of g_k is computed with at most 600 rounded operations on any path from the data. So the computed value differs from the exact one by at most 600u(1+10⁻¹⁰) times the real majorant.

*Proof.* This is the standard forward analysis for expressions of sums and products, applied term by term. It does not depend on the order of the additions. ∎

What enters as data:
- *B-spline values.* The recursion of de Boor and Cox only adds, multiplies and divides positive numbers if ξ − t_i is computed from differences of knots. So every value has a small relative error. The angular knots are integers here (x is multiplied by 52 or 104).
- *Derivatives of the splines.* Their coefficients are differences of the given ones, divided by differences of knots. Four differences on 104 intervals amplify a rounding error by 10⁹. They are therefore formed with pairs of extended numbers (relative error 2⁻¹¹⁸ per step) and a running error bound.
- *The angular map.* C, γ and their first four derivatives are computed at each radial node in ball arithmetic with 100 bits (library Arb). sinh(γx) comes from a table of exponentials with the same guarantee and one multiplication. The same holds for sin Θ, cos Θ, κ_i, H and P_i.
- *The map on the ellipses.* The enclosure of γ needs an existence argument: g ↦ g − (S(g) − K)/S′(c), S(g) = sinh g/g, maps the disc |g − c| ≤ q into itself if |S(c) − K|/S′(c) + S″(c+q)q²/S′(c) ≤ q. This holds because S(g) = ∫₀¹cosh(gt)dt gives |S″(g)| ≤ S″(Re g).

**Size of the errors.** The largest difference between g_k and g̃_k (root mean square over a cell) is 2·10⁻¹¹. It comes from the rounding, for k = 1 near r = 20, where g₁ itself reaches 1.2·10⁻³. For harmonic 0 the weight of an error grows like r ln r. So this harmonic is computed with 64-bit mantissa, and the difference stays below 7·10⁻¹⁴.

## 4. The two integrations
From here on g̃_k is an explicit piecewise polynomial. The functions R₁, S₁, R₂, S₂ of 913 are *defined* by g̃_k and by arbitrary spline coefficients p_i. Nothing has to be solved exactly: the coefficients p_i come from a floating-point solver, and any choice gives a valid bound (913, Remark 3).

- R₁ and S₁ are piecewise polynomials of degree m + 1 and m + 2 in ρ. Their values are computed with integration matrices that are exact for polynomials. R₁ may contain an arbitrary linear function of ρ. It is chosen such that the L² norm of rR₁ is smallest.
- The integrals of |M|² are computed with m + 4 Gauss nodes in each direction. The integrand is a product of two such polynomials with a function of the map. The rule is exact if this function is replaced by a polynomial of degree 5, and the map is so smooth on the scale of a cell that the error is below 10⁻³ of the integral. The bound contains the factor 1.001.
- The defect d = g_k − g̃_k is paired with ζ directly. For k ≥ 1, with the angular mean of ζ normalised to 0 at r = R_k,
  ∫∫|dζ|dρdx ≤ (1 + ln R_k)(∫∫|d|²/Θ_x dρdx)^{1/2}‖z‖₂.
  For k = 0, with the inequalities of Hardy in ρ and in θ,
  ∫∫|dζ|dρdx ≤ 2(∫∫|d|²·2min(1,4θ²)(1+ρ)²r²/Θ_x dρdx)^{1/2}‖∇z‖₂.
- The values of νω_k and q_k on the axis, which enter R₂, have an error δ(ρ) (interpolation and rounding, bounded in the same way). It is paired with z on the axis; for k ≥ 1, ∫|z(r,0)|²dr ≤ ((πC₀)^{−1} + (C₀ην)^{−1/2})(ην‖∇z‖₂² + C₀‖z‖₂²), for k = 0 see Lemma 4.
- Rounding in the running sums is bounded by n u times the sum of the absolute values, n < 4,000.

*Proof of the two inequalities.* On the half circle ∫|ζ − ζ̄|²dθ ≤ ∫|ζ_θ|²dθ, and |ζ_θ| ≤ r|z|. This gives the 1. For the mean, |ζ̄(ρ)|² ≤ π^{−1}ln R_k‖z‖², and ∫∫Θ_xdxdρ = π ln R_k. For k = 0, ζ vanishes on the axis, so ∫|ζ|²dθ ≤ ∫|ζ_θ|²dθ and ∫|ζ|²/(4θ²)dθ ≤ ∫|ζ_θ|²dθ. Finally ∫|z|²/(r²(1+ρ)²)dA ≤ 4‖∇z‖². ∎

## 5. The far wake, r > R₀
In parabolic coordinates x + iy = (s + it)² the explicit wake is 2st + P + L with L = Σs^{−n}ln^j(s)ℓ_nj(t), and the residual of the vorticity equation is a *finite* sum

 E(s,t) = Σ_{a≥3,j}s^{−a}ln^j(s)e_aj(t).

- ℓ₀₀ = −p₀ erfc(t/√ν) exactly. Then the order a = 2 vanishes identically. This matters: any error there, however small, would give a divergent integral ∫dx/x.
- The other ℓ_nj are explicit polynomials on 0 ≤ t ≤ 8√ν with four zero derivatives at the end, corrected such that L + P = 0 on the axis.
- The orders 3 ≤ a ≤ 10 vanish up to the accuracy of the ℓ_nj; what is left of them is computed. The first true remainder is a = 11.

**Lemma 4.** Let m(s) = ∫₀^∞tE dt + νω(s,0) and Rh(s,t) = ∫_t^∞(t′−t)E dt′. Then

 F⁺_{r>R} = ∫m ζ_t(s,0)ds + ∫∫Rh ζ_tt dsdt,

ζ_t(s,0) = 2s∂_yζ, and with x = s²

 ∫_R^∞|z(x,0)|²dx/(x(1+ln x)²) ≤ 1.53²‖∇z‖₂².

*Proof.* Two integrations by parts in t. The term with ω is the one on the axis (913 §2). For the last inequality split z on the circle into its mean and the rest. The mean satisfies Hardy's inequality in ρ, ∫|z̄|²(1+ρ)^{−2}dρ ≤ 4∫|z̄_ρ|²dρ ≤ (2/π)‖∇z‖². The rest satisfies |z − z̄|² ≤ (π/6)∫|z_θ|²dθ at every point of the circle. ∎

`far9.py` adds up all terms with the triangle inequality: for r > R₀ the far wake contributes less than 4·10⁻¹³ to harmonic 0 and less than 10⁻¹² to the harmonics 1 to 3.

## 6. Result
`sum914.py` adds the parts of 913 §3 (all numbers are upper bounds for the dual norm):

| harmonic | main part | remainder E | defect g − g̃ | outside R_k | circle r = R_k | **bound** |
|---|---|---|---|---|---|---|
| 0 | 2.5·10⁻⁸ | 4.4·10⁻⁹ | 3.6·10⁻⁹ | | | **3.4·10⁻⁸** |
| 1 | 7.3·10⁻⁸ | 3.2·10⁻⁹ | 2.5·10⁻⁸ | 1.1·10⁻⁸ | 3.4·10⁻⁸ | **1.20·10⁻⁷** |
| 2 | 7.2·10⁻⁸ | 3·10⁻¹⁰ | 3.9·10⁻⁹ | 5·10⁻¹⁰ | 1.5·10⁻⁹ | **7.4·10⁻⁸** |
| 3 | 7.3·10⁻⁸ | 7·10⁻¹¹ | 1.7·10⁻⁹ | 1·10⁻¹⁰ | 4·10⁻¹⁰ | **7.5·10⁻⁸** |
| 4 | 7.1·10⁻⁸ | 7·10⁻¹¹ | 7·10⁻¹⁰ | 5·10⁻¹⁰ | 5.6·10⁻⁹ | **7.7·10⁻⁸** |
| 5 | 6.3·10⁻⁸ | 7·10⁻¹¹ | 3·10⁻¹⁰ | 6·10⁻¹⁰ | 9·10⁻¹⁰ | **6.4·10⁻⁸** |
| 6–8 | | | | | | **6.4·10⁻⁸** |
| 9–11 | | | | | | **1.3·10⁻⁸** |
| 12–14 | | | | | | **4·10⁻⁹** |
| 15–17 | | | | | | **1.8·10⁻⁸** |
| 18–34 (products only) | | | | | | **1.2·10⁻⁸** |
| **all** | | | | | | **2.04·10⁻⁷** |

- The complete output is in `scripts/a908/run914/bounds914.txt`. `sum914.py` adds the numbers of this output. They are printed with a few digits. In the first version the rounded numbers were added; now each of them is first rounded up (`total914.txt`). The sum goes from 2.035 to 2.036·10⁻⁷. The run takes 25 minutes on two processor cores.
- Harmonics above 34 do not occur, because the flow has 17.
- What is left comes from the angular mesh at r = 10 to 30, for the harmonics 1 to 6. With 64 instead of 52 intervals it would fall by a factor of about 8. This is not needed.

**Consistency checks.**
- The rows of the discrete equations, computed once from the strong form (this kernel) and once from the weak form (the solver), agree to 3·10⁻⁶ of their size (`check914.py`).
- The linearised kernel of 915 applied to ∂_τū gives k times the bounds above, as it must.
- The bound is 14 to 29 per cent above the lower bound from test fields (913 §4).

**What is not covered.** The proof that the programs do what this document says. The error bounds of §3 and §4 assume that the arithmetic of the processor follows the IEEE standard and that the compiler does not reorder operations inside a product. An independent implementation would settle both.

## Files
`scripts/a908/`: `rg.c` (kernel, both modes), `geo914.py` (ball arithmetic), `rig9.py` (driver and the two integrations), `far9.py` (§5), `ends914.py` (Lemma 1), `sum914.py`, `check914.py`, `run914/` (meshes, run scripts, output). The orbit (`orbit914b/`, 95 MB) is kept with the session's output files.
