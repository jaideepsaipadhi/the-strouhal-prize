# 915 — The 35 approximate solutions once more, bounded from above

**Status.** Lemmas 1–3 are proved by hand. @@STATUS@@

## 1. What was wrong
The closing inequality uses 35 approximate solutions x_i of

 L x_i + d_i ∂_τū = e_i.

Together with the frequency change d_i they undo the 35 dangerous directions of condition (A) (908 §3). Their error is the number R in (C): Σβ_iρ_i(z)² ≤ R²‖z‖_Z², where ρ_i is the residual of x_i. The solutions of 911 had R = 0.033 on test spaces, but two things were not right (912 §11).
- The harmonics ended at r ≈ 650 and 1,750 without their potential part. This adds about 0.015 (912, Lemma 4), and the test fields did not see it.
- R was only a lower bound.

## 2. The new solutions
They now have the same form as the orbit (914 §2).
- Harmonics 0, 1, 2 on the radial mesh of the orbit's harmonics 1 and 2, continued to r = 3·10⁶; harmonics 3 to 11 on the mesh of the orbit; 52 angular intervals, degree 11.
- *Explicit parts.* For the steady part the nine tangent vectors of the explicit wake, that is, its derivatives with respect to the constants p₀, c₂, d₂, …, d₈. For harmonics 1 to 3 the potential tails. The coefficients are unknowns of the linear system. They are fixed by the requirement that the spline part dies out far from the cylinder.
- *Functionals.* e_i(z) = ν∫χω(m_i)ω(z) as in 909, where m_i is the i-th mode, now one spline per harmonic on the meshes above, and χ a cut-off in ln r between r = 3,000 and 10,147.

`cert9.py` solves the four groups of harmonics (0–2, 3–5, 6–8, 9–11) one after another: @@SOLVE@@

## 3. The estimate from above
Lemma 1 of 913 applies word for word. It only needs the strong form of the residual, here

 ρ_i: g = (linearisation of the orbit's g at ū in the direction x_i) + ikd_iΘ_xW_k(ū) + νr^{−2}Θ_x[…](m_i) with the vorticity χω(m_i),

and its values on the axis. The linearisation of a quadratic expression is bilinear, so the same kernel computes it from the fields of ū and of x_i (`rgc.c`), with majorants for the interpolation and the rounding.

**Lemma 1.** Let ‖ρ_i‖_{Z′} ≤ R_i. Then (C) holds with R² = Σβ_iR_i².

*Proof.* Σβ_iρ_i(z)² ≤ Σβ_iR_i²‖z‖_Z². ∎

This is crude. It replaces the largest eigenvalue of a 35 × 35 matrix by its trace. But it lets me treat one solution at a time.

**Checks of the kernel.**
- Against the polarisation [g(ū + sx) − g(ū − sx)]/2s with the kernel of 914, for random smooth x with all explicit parts, at r ≈ 50, 700 and 3,000: relative difference 4·10⁻⁸, the precision in which the values are stored.
- Against theory: for x = ∂_τū, d = 0, m = 0 the residual is exactly ∂_τF(ū). So harmonic k must give k times the bound of 914. It gives 1.2·10⁻⁷, 5.9·10⁻⁸ and 7.2·10⁻⁸ for k = 9, 10, 11. The bounds of 914 are @@K9@@.

## 4. Result
@@RESULT@@

## 5. Two small terms, by hand
912 §11 lists two small terms that had been left out. Both can be bounded with constants that are known already.

**Lemma 2 (the frequency term).** Let v = Jz₀ solve Lv = g, and let δ be the change of the frequency. The term δ∂_τṽ of the nonlinear part has the dual norm at most

 (|δ|/Ω){‖g‖_{Z′} + (ην)^{−1/2}(‖ṽ‖₂ + ν‖∇ṽ‖₂ + ‖Ã‖₂)},  Ã = the oscillating part of (ū − e₁)⊗v + v⊗(ū − e₁).

*Proof.* The equation of ṽ is Ω∂_τṽ + ∂₁ṽ − νΔṽ + ∇p = g̃ − div Ã. Solve it for ∂_τṽ and pair with a test field z. The pressure drops out, ∂₁ṽ = div(ṽ⊗e₁) and νΔṽ pair with ∇z. ∎

The point: ∂_τṽ is not small in any norm that is at hand, but the equation trades it for quantities that are. @@DELTA@@

**Lemma 3 (products of v₀ with the explicit part far out).** Let X = (A,B) be the steady part of 2Σβ_i^{1/2}c_ix_i, and |A| ≤ C_A r^{−1/2}, |B| ≤ C_B r^{−1} for r > ρ. For the steady part v₀ = (a,b) of v let ‖a(x,·)‖₂ ≤ α and (∫sup_y b²dx)^{1/2} ≤ γ. Then the part of v₀⊗X + X⊗v₀ in r > ρ contributes to the dual norm of 911 at most

 2αC_A(∫_ρ^∞dx/(δε̂x))^{1/2} + (ην)^{−1/2}{αC_Bρ^{−1/2} + γ sup_{x>ρ}‖A(x,·)‖₂ + …},

where the dots stand for the product of b and B, which is smaller still.

*Proof.* The diagonal entries 2(aA − bB) are paired with ∂₁s₁ only, and for r > 170 the test norm controls ∂₁s₁ with the weight δε̂ (912 §6). By Cauchy–Schwarz on each line ∫a²A²dy ≤ α²C_A²/x. The other entries aB + bA are paired with ∇s. ∎

With δε̂ = 0.033r^{0.8} and ρ = 3·10⁴ the first factor is 2·0.099αC_A. @@FARPROD@@

## Files
`scripts/a908/`: `cert9.py` (the solutions), `rgc.c` and `rigc.py` (residual from above), `run915/` (run scripts).
