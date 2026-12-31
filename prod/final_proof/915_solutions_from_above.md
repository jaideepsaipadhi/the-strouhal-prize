# 915 — The 35 approximate solutions once more, bounded from above

**Status.** Lemmas 1–5 are proved by hand. With them the computation of §4 shows that **condition (C) holds with R ≤ 0.1371**. All errors of the interpolation and of rounding are included. The programs have not been checked by a second person.

> **Correction (30 December, see 919 §6).** In the first version the harmonics 12 to 17 of the residuals were counted only for r > R_k. They have now been computed for all r (`run919/`). R changes from 0.13709 to 0.13710, so the bound 0.1371 stays.
>
> **Second correction (30 December, see 922 §1 (6)).** The harmonics 3 to 5 of the functionals end at r = 719.9 with a very small jump. The strong form of e_i has terms on this circle, which are not in the computation below. They add at most 1.1·10⁻⁵ to R. **So R ≤ 0.1372.** The proof uses 0.1374.
>
> **Third correction (30 December, see 923 §3 (2)–(4)).** For r > 3.366·10¹⁰ the steady part of x_i is now defined by the explicit formula a_iT₀ and not by a spline. This lowers the bound: **R ≤ 0.1324.** The terms on the circles where the tails are joined (6·10⁻⁷) and a guaranteed bound for the products that were left out (5·10⁻⁶) are included.
>
> A second program (921) finds R ≤ 0.0196. The estimate below is right but far from sharp, because the residuals are mostly long smooth waves.

## 1. What was wrong
The closing inequality uses 35 approximate solutions x_i of

 L x_i + d_i ∂_τū = e_i.

Together with the frequency change d_i they undo the 35 dangerous directions of condition (A) (908 §3). Their error is the number R in (C): Σβ_iρ_i(z)² ≤ R²‖z‖_Z², where ρ_i is the residual of x_i. The solutions of 911 had R = 0.033 on test spaces, but two things were not right (912 §11).
- The harmonics ended at r ≈ 650 and 1,750 without their potential part. This adds about 0.015 (912, Lemma 4), and the test fields did not see it.
- R was only a lower bound.

The norm is ‖z‖_Z² = ην‖∇z‖² + C₀‖z̃‖². This is the norm in which 917 measures the forces. (911 used a stronger norm for the test fields. For the residuals it is not needed any more.)

## 2. The new solutions
They now have the same form as the orbit (914 §2).
- *Meshes.* Harmonics 1 and 2 use the radial mesh of the orbit and end at r = 2,600 and 1,100. Harmonics 3 to 11 are as in the orbit. There are 52 angular intervals, degree 11.
- *The steady part* has 104 angular intervals. The finer mesh is needed because of the solution x_0: the mode m_0 is large near θ = π, and 52 intervals do not resolve what it produces upstream between r = 100 and 450.
- *Explicit parts.* For harmonics 1 to 5 potential tails r^{−n}cos nθ or r^{−n}sin nθ. (The orbit has them for harmonics 1 to 3 only.) Harmonics 4 and 5 need the dipole term n = 1 because of the solutions x_28 to x_34: far from the wake they are ψ ≈ c cos θ/r with c up to 0.01. Without it these two harmonics would end with a jump of the stress at r = 470 and 355. For the steady part the derivative T_0 of the explicit wake with respect to its strength p₀. It is switched on around r = 3·10⁹. There the wake is much wider than the region where the solution is produced, so T_0 alone describes it. The coefficient a_i is an unknown of the linear system, fixed by the requirement that the spline part dies out.
- *Functionals.* e_i(z) = ν∫χω(m_i)ω(z) as in 909, where m_i is the i-th mode, one spline per harmonic on the meshes above, and χ a cut-off in ln r between r = 3,000 and 10,147.

`cert9.py` solves the groups of harmonics (0–2, 3–5, 6–8, 9–11, and again 0 on the finer mesh) one after another. Each group is solved with a direct factorisation of its matrix and one to three steps of iterative refinement.

*The end of the iteration.* Going through the groups one after another is a Gauss–Seidel iteration. A change dF of the harmonics 3–5 causes a change dA = T dF of the harmonics 0–2, and this one a change G dF of the harmonics 3–5. T and G are the same linear maps for all 35 solutions, and G is about 0.3 in size. After the last regular step I computed T and G once for the 35 fields dF_i. On their span G is a 35 × 35 matrix g up to a small rest, and the series 1 + g + g² + … can be summed there (`extrap.py`). This took one solve per group. It lowered the contribution of harmonic 2 to R by a factor of 14.

*A damping term in the solver.* The system for the steady part is nearly singular. Far out and away from the wake vorticity is only carried along by the stream, so streaks ω = f(y) that enter at the upstream end solve the equation almost exactly. The solver therefore has an additional term σω, σ = 15/r. It is switched on between r = 3·10⁴ and 10⁵, upstream and at distances from the axis above 12,000 (more where the wake is wider). The true solution has practically no vorticity there. This term only helps to find x_i. The residual below is the one of the true equation, without it.

*The end* (`smooth0.py`). The steady part is computed up to r = 2·10¹¹. Beyond r = 10¹⁰ its spline part is 10⁻⁵ of the solution and is mostly noise. So it is multiplied by a cut-off function between r = 8·10⁹ and R_e = 3.366·10¹⁰, and beyond R_e only a_iT_0 is left.

All this is allowed, because any functions x_i may be used. Only their residual counts.

## 3. The estimate from above
Lemma 1 of 913 applies word for word. It only needs the strong form of the residual, here

 ρ_i: g = (linearisation of the orbit's g at ū in the direction x_i) + ikd_iΘ_xW_k(ū) + νr^{−2}Θ_x[…](m_i) with the vorticity χω(m_i),

and its values on the axis. (The localised part of the steady wake enters as a spline out to r = 2.04·10¹¹. For the difference from the flow of 914 see 919 §8. It changes R by at most 5·10⁻⁷.) The linearisation of a quadratic expression is bilinear, so the same kernel computes it from the fields of ū and of x_i (`rgc.c`), with majorants for the interpolation and the rounding. The mesh has 3,168 × 104 cells and contains all knots. On each cell 12 × 12 Gauss points are used, for the steady harmonic 14 × 14.

**Lemma 1.** Let ‖ρ_i‖_{Z′} ≤ R_i. Then (C) holds with R² = Σβ_iR_i².

*Proof.* Σβ_iρ_i(z)² ≤ Σβ_iR_i²‖z‖_Z². ∎

This is crude. It replaces the largest eigenvalue of a 35 × 35 matrix by its trace. But it lets me treat one solution at a time. The weights are those of 916.

**Changes for the steady harmonic.** Three things are different from 913, because the mesh reaches so far. As there, ζ is the stream function of the test field z, ρ = ln r, and the residual is integrated twice along ρ or twice along θ. The second way gives

 ∫∫(R₂ζ_θθ)dθdρ, R₂ = ∂_θS₂,

and in polar coordinates ζ_θθ = r²ζ_ττ − rζ_r (ζ_ττ: the second derivative along the circle). The first term is controlled by ‖D²ζ‖₂ = ‖∇z‖₂. The second one, after an integration by parts ∫∫S₂ζ_θ, is of lower order. In 913 it is estimated with Hardy's inequality, which costs a factor 2(1+ln r). This is 50 at the end of the mesh.

1. The integrals along ρ start at the outer end and not at the cylinder. All splines vanish there. So there are no terms on a circle, and the rounding error at a radius r is relative to what lies outside of r.
2. For r > 10⁶ everything is integrated along θ, with a smooth transition from r = 10⁵ on. In 913 the short waves in ρ are integrated along ρ. This is wasteful in a wake that is much thinner than the cells are long.
3. Hardy's inequality is not used for the angular part. This is the next lemma.

**Lemma 2 (lower order terms of the steady harmonic).** Let ζ = Σ_{n≥1}f_n(ρ)sin nθ and g = f_1/r. Split S₂ = c(ρ)cos θ + S₂^⊥ with S₂^⊥ orthogonal to cos θ on (0,π) for each ρ, and put A(ρ) = ∫_ρ^∞c e^tdt. Then, with all integrals over the half plane y > 0,

 ∫∫S₂ζ_θdθdρ = (π/2)∫A g′dρ + ∫∫S₂^⊥ζ_θdθdρ,
 |(π/2)∫A g′dρ| ≤ (π/8)^{1/2}‖A‖_{L²(dρ)}‖D²ζ‖₂, |∫∫S₂^⊥ζ_θdθdρ| ≤ (2/3)‖rS₂^⊥‖_{L²(dρdθ)}‖D²ζ‖₂.

*Proof.* cos θ is orthogonal to cos nθ for n ≥ 2, so the first part of S₂ sees f_1 only. It gives (π/2)∫c f_1dρ = (π/2)∫c rg dρ = (π/2)∫A g′dρ, since g = 0 on the cylinder. With g_n = f_n/r a computation gives

 ∫∫|D²ζ|²r²dθdρ = (π/2)Σ_n∫{(g_n″+g_n′)² + 2n²g_n′² + (g_n′ − (n²−1)g_n)²}dρ.

ζ and ∇ζ vanish on the cylinder. So ∫(g″+g′)² = ∫g″² + ∫g′², and for n = 1 the sum is at least 2π∫g′². This is the first bound. For n ≥ 2 the mixed product g_n′g_n integrates to zero, and the sum is at least (π/2)(n²−1)²∫g_n². Since n/(n²−1) ≤ 2/3, ‖ζ_θ/r‖² = (π/2)Σn²∫g_n² ≤ (4/9)‖D²ζ‖₂² for the part with n ≥ 2. ∎

The number A(ρ) has a meaning. ζ = y belongs to the field e₁, so A is the momentum in the direction of the stream that the residual contains outside of the radius r. It is what decides far out. The part c cos θ of S₂ (and −c sin θ of R₂) is taken out completely, also from the main part. For x_0 the lower order terms were 0.33 with Hardy's inequality. With the lemma they are 0.0034.

**Lemma 3 (interpolation errors near the axis).** Let |d| ≤ δ_j on the angular cells j with angles up to θ_j ≤ 1, Δ the width of a cell in the angular variable x. Then

 |∫∫dζ dxdρ| ≤ {1.53(∫m²r²(1+ρ)²dρ)^{1/2} + (∫n r²(2^{−1/2}+2(1+ρ))²dρ)^{1/2}}‖∇z‖₂,
 m = Σ_jδ_jΔθ_j, n = ∫(Σ_jδ_jΔ(θ_j−s)_+)²ds.

*Proof.* ζ = 0 on the axis, so ζ = θζ_θ(ρ,0) + ∫_0^θ(θ−s)ζ_θθds. |ζ_θ(ρ,0)| = r|z| on the axis, and Lemma 4 of 914 bounds ∫|z|²(1+ρ)^{−2}dρ by 1.53²‖∇z‖₂². This gives the first term. In the second one |ζ_θθ| ≤ r²|D²ζ| + r|z|, and Hardy's inequality is used for z. ∎

This replaces the estimate of the interpolation error of 914 for θ < 1. It matters in the wake far out, where θ is of the size 10⁻⁵ and ζ is small in proportion.

**Lemma 4 (beyond R_e).** For r > R_e the solution x_i is a_iT_0. This region contributes at most 8.9·10⁻⁴|a_i| to R_i. Since (Σβ_ia_i²)^{1/2} = 6.27, it adds at most 0.0056 to R.

*Proof.* The spline part of the orbit ends at R_∞ = 2.036·10¹¹.
*Between R_e and R_∞* the same program is run once more, for T_0 alone and with 16 × 16 nodes. The integrals along θ need no data from other radii, and A(ρ) of Lemma 2 is constant for r < R_e, so the two regions can be treated separately. The bound 8.9·10⁻⁴ is the one for the interpolation error. The residual itself is about 10⁻¹⁰.
*For r > R_∞* the residual of T_0 is the linearisation of the vorticity equation at the explicit wake W,

 E = A_W∂_sω_T + A_T∂_sω_W − B_W∂_tω_T − B_T∂_tω_W − νΔω_T

in the notation of 914 §5. It is a finite sum of terms s^{−a}ln^j(s)e_aj(t), and the order a = 2 vanishes identically. Lemma 4 of 914 bounds its pairing with a test field; `far9t.py` adds up the terms, and the sum is 3·10⁻¹⁴. The switch of T_0 differs from 1 by less than 10⁻⁶⁰ there.
The oscillating harmonics of x_i and of ū are potential flows of size r^{−2} for r > R_e, and their products with the vorticity of the wake are below 10⁻²⁰. The functionals vanish. ∎

**The harmonics above 11.** The solutions have none, but the residual has: products of a solution with the flow. For harmonics 12 to 17 the kernel is run as for the others, but the splitting into the two integrations uses radial splines with steps of 3 (`coarse` in `rigc.py`). The splines of the solver would be wrong here, since the residual is not orthogonal to them. For the harmonics 18 to 28 the L² norm of the products is enough.

**Checks of the kernel.**
- Against the polarisation [g(ū + sx) − g(ū − sx)]/2s with the kernel of 914, for random smooth x with all explicit parts, at r ≈ 50, 700 and 3,000: relative difference 4·10⁻⁸, the precision in which the values are stored.
- Against theory: for x = ∂_τū, d = 0, m = 0 the residual is exactly ∂_τF(ū). So harmonic k must give k times the bound of 914. It gives 1.2·10⁻⁷, 5.9·10⁻⁸ and 7.2·10⁻⁸ for k = 9, 10, 11. The bounds of 914 are 1.03·10⁻⁸, 4.9·10⁻⁹ and 6.2·10⁻⁹; 9, 10 and 11 times these numbers are 9.3·10⁻⁸, 4.9·10⁻⁸ and 6.8·10⁻⁸.
- Of Lemma 2: for the test fields rg(ln r)sin θ the exact dual norm is a one-dimensional problem. For x_0 it is 1.67·10⁻³, and the bound of the lemma is 1.73·10⁻³ (`modechk.py`).

## 4. Result
**R ≤ 0.1371.** This is 0.1315 from r < R_e and 0.0056 from Lemma 4. The closing inequality of 917 needs R below about 0.26.

By harmonics, always with the weights β_i^{1/2} and all 35 solutions together:

| harmonic | contribution to R | where most of it comes from |
|---|---|---|
| 0 | 0.109 | x_0 near θ = π between r = 150 and 450. The angular cells are half a radian wide there |
| 1 | 0.027 | |
| 2 | 0.009 | |
| 3 | 0.019 | |
| 4 | 0.003 | |
| 5 | 0.064 | r = 10 to 60. The harmonics 6 to 8 were changed once more after this group had been solved |
| 6 – 11 | 0.010 | |
| 12 and higher | 0.0013 | products only, almost all of it from harmonic 12 |

The squares add. The largest single solutions are x_0 (0.103), x_5 (0.029) and x_2 (0.024). `sumR.py` adds everything up; the complete output for each solution is in `run915/final/`, for the harmonics 12 to 17 in `run919/`.

- An earlier version of the solutions, without the end of the iteration and without the tails of the harmonics 4 and 5 (§2), had R ≤ 0.2053. Its output is in `run915/final/first/`.
- The programs carry the tails of the harmonics 3 to 5 up to r = 720. Further out these tails are smaller than 4·10⁻⁸ in velocity. Their products with the vorticity of the wake add less than 10⁻⁶ to R.

## 5. The frequency term
912 §11 lists two small terms that had been left out. One of them, the products with the explicit part far out, is now Lemma 17 of 917. The other one follows here.

**Lemma 5.** Let v = Jz₀ solve Lv = g, and let δ be the change of the frequency. The term δ∂_τṽ of the nonlinear part has the dual norm at most

 (|δ|/Ω){‖g‖_{Z′} + (ην)^{−1/2}(‖ṽ‖₂ + ν‖∇ṽ‖₂ + ‖Ã‖₂)},  Ã = the oscillating part of (ū − e₁)⊗v + v⊗(ū − e₁).

*Proof.* The equation of ṽ is Ω∂_τṽ + ∂₁ṽ − νΔṽ + ∇p = g̃ − div Ã. Solve it for ∂_τṽ and pair with a test field z. The pressure drops out, ∂₁ṽ = div(ṽ⊗e₁) and νΔṽ pair with ∇z. ∎

The point: ∂_τṽ is not small in any norm that is at hand, but the equation trades it for quantities that are. In 917 this term is the entry "delta v" of the closing inequality. It is about 1.5 per cent of the total.

## Files
`scripts/a908/`: `cert9.py` (the solutions), `merge0.py` and `smooth0.py` (the steady part), `rgc.c`, `rigc.py` and `rig9.py` (residual from above), `far9t.py` (Lemma 4), `sumR.py`. `run915/final/`: run scripts and output of the final certificates; `run915/final/solver/`: the last steps of the solver (`extrap.py`: end of the iteration, `addtails.py`: tails of the harmonics 4 and 5).
