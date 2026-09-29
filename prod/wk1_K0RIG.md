# wk1_K0RIG — k=0 wake remainder: f2 monotonicity, closed forms for β, C and φ3, x0 as an unknown, arc bound, the dipole

Labels: [P] proved here (given the cited inputs), [P-sym] exact symbolic evaluation (sympy, seconds), [E] estimate, [E-num] numerical value without an interval enclosure, [open].
Units are those of wk0_K0 and wkl_FARFIELD: ν=0.04, a=F/√(4πν)=1.975 (F≈1.4 [E]), a²=3.90, a³=7.70, W=√((1+r)(1+s)), s=r−x.
Checks run: sympy integrals and a Hermite-series solve of the f3 ODE, each a few seconds. No MORNING_RUNS entry.
Inputs taken from wk0_K0 without re-deriving them: the S3 forcing formula (item 6) and the f2 ODE.

## 1. sup|f2| = f2(0) = 1/2  [P]
f2(η) = ½e^{−2η²} + (√π/2) η erf(η) e^{−η²}. Both terms are ≥ 0 and even, so f2 > 0 and it is enough to take η ≥ 0.
Write f2' = e^{−η²} q(η), with q(η) = −η e^{−η²} + (√π/2)(1−2η²) erf η.
- q(0) = 0.
- q'(η) = −e^{−η²} + 2η²e^{−η²} − 2√π η erf η + (1−2η²)e^{−η²} = **−2√π η erf η ≤ 0**.
Hence q(η) = −2√π ∫_0^η s erf s ds < 0 for η > 0, so f2 is strictly decreasing on (0,∞) and sup|f2| = f2(0) = 1/2. **κ2 = 1/2 is now [P].** ∎
Corollary [P]: |f2'(η)| = 2√π e^{−η²} ∫_0^η s erf s ds. Using erf s ≤ 2s/√π gives |f2'| ≤ (4/3)η³e^{−η²} ≤ (4/3)(3/2)^{3/2}e^{−3/2} = **0.5466**. Using erf ≤ 1 gives ≤ √π/e = 0.652. So κ2' ≤ 0.5466/0.85776 = **0.637 [P]**. The grid value 0.501 is [E-num].
Also [P]: F2(η) := ∫_0^η f2 = ½[√(π/2) erf(√2 η) − f2' − 2η f2]. This follows by integrating the f2 ODE once, and it is used in S3.

## 2. Closed forms: β, C, φ3, ∫f3; x0 as a Newton unknown
2.1 **β [P-sym].** ∫_R S3 H2 dη = **2√(π/3)** exactly (sympy, term by term; it agrees with a 30-digit mpmath quadrature to 1e-30).
The resonant Hermite coefficient of S3/g is c2 = 1/(4√3). The solvability condition gives c2 + 4β = 0, so **|β| = 1/(16√3) = 0.0360843918…**. This is exact: no quadrature error. Its sign is −, relative to the S3 sign convention of wk0 item 6.
2.2 **∫f3 = ∫S3/4 = √(3π)/2 = 1.534990… [P-sym].**
2.3 **C [P].** Deficit flux Q2(x) = a²√(4ν)·√(π/2)·x^{−1/2}. Continuity gives v(x,0±) = ±Q2'/2, and φ2 = C r^{−1/2} sin(θ/2) with θ ∈ (0,2π) matches it exactly for **C = −a²√(νπ/2)**, which is −0.97741 for F=1.4. This is an exact algebraic function of F with no approximation. Its error is dC = 2C dF/F.
2.4 **New: the third-order potential companion φ3 [P].** The f3 flux is Q3 = a³√(3πν) x^{−1}; the log mode carries zero flux because ∫g''=0. The degree −1 harmonic with a cut is not r^{−1} sin θ, which would give no jump (the resonant case). It is the log-type potential
 **w3(z) = B z^{−1}(log z − iπ), with arg z ∈ (0,2π) and B = (a³/2)√(3ν/π) = 0.752**, φ3 = Re w3.
 Check: w3' = B z^{−2}(1 − log z + iπ). This gives v(0±) = ∓πB x^{−2} = ±Q3'/2, and u is even and equal to B x^{−2}(1 − ln x) on the axis, i.e. O(x^{−2}ln x), which is fourth order for the inner problem. [P]
 Size: |∇φ3| = B r^{−2} √((ln r − 1)² + (θ−π)²) ≤ B r^{−2} √((ln r−1)²+π²) [P]. At R=100 this is 3.6e-4.
 The regularisation at ξ→0 (and likewise for φ2) only adds multipoles that are regular at ∞; they are absorbed into the source strength and into d (§4).
2.5 **f3 [E-num].** p = f3/g solves the Hermite equation p''−2ηp'+4p = S3/g + 4βH2, which is diagonal in H_m with eigenvalue 4−2m. Taking the normalisation ⟨f3,H2⟩=0 (so the g'' part lives in γ):
 **sup|f3| = f3(0) = 0.8884**, sup|f3'| = 0.772, ∫f3 = 1.5352 (which reproduces 2.2). The Hermite tail at m=88 is ~3e-12. This is not interval-enclosed.
 An interval version is a routine 1-D enclosure, but it is not needed for the verdict. f3 is an explicit series, so it can go straight into U_app.
2.6 **x0 as a Newton unknown [P algebra].** Centre the whole wake (f1,f2,f3,log mode) and the potentials (source, φ2, φ3) at x0.
 Then ∂_{x0}[a(x−x0)^{−1/2} g(η)] = −(a/4)(x−x0)^{−3/2} g''(η), because g + ηg' = −g''/2. So a shift in x0 is exactly the γ mode, with a³γ = −a x0/4, i.e. **γ = −x0/(4a²)**. (This corrects "γ = x0/2 + …" in wk0 item 6. The numerical coefficient 0.99 = a/2 in wk0 item 7 is nevertheless right.)
 Bordering row: N_x0 := ∫_{|θ|≤θ*} (u − u_app)(R,θ) H2(η(θ)) dη = 0, i.e. the Galerkin projection of the r=R deficit residual onto the γ mode.
 ∂N_x0/∂x0 = (a/4)R^{−3/2}·8√π·(1+O(θ*²)) ≠ 0, so the bordered Jacobian is nonsingular in this direction [P structural; the number is E].
 In the source term, the x0 shift is a dipole of moment F x0/(2π) = 0.223 x0 (§3B).

## 3. Bound for W|U − U_app| on r=R, k=0 [P conditional on H; numbers at R=100]
**Hypothesis H [open]:** U − U_app equals the next unmodelled term of the formal expansion plus a remainder of higher order. This is the formal boundary-layer and multipole expansion; the a-posteriori enclosure is still the open item of wkl §2. Everything below is [P] *as a bound on the named terms*; H itself is not proved.
δx0 = x0 − x0_app and δd = d − d_app. θ* is fixed by η*² = 36 (θ* ≈ 0.24, c* = cos θ* = 0.971).

Lemma W [P]. In the wake sector, s = R(1−cosθ) = 4νη² cosθ/(1+cosθ) ≤ 2νη², so W ≤ √(1+R)·√(1+2νη²).
Upstream, W ≤ √((1+R)(1+2R)).
Lemma g'' [P]. sup_η √(1+2νη²)|g''(η)| = 2, attained at η=0. For η²<1, use |4η²−2| ≤ 2 and e^{−2t}(1+0.08t) ≤ 1. For η² ≥ 1, the quantity is ≤ 4te^{−t}(1+0.04t) ≤ 1.6.

**Sector A (wake, |θ| ≤ θ*):**
- A1, x0 error [P, mean-value theorem]: ≤ (a/2)|δx0| √(1+R)(Rc*−|x0|)^{−3/2}(1−|x0|/(Rc*))^{−1/2}. This is **0.0128|δx0|** at R=100, |x0| ≤ 10.
- A2, third order, if it is NOT in U_app [E-num via sup f3]: ≤ a³√(1+R)(Rc*)^{−3/2}(0.889 + 2|β| ln R) = **0.099** at R=100.
  **wk0 item 7 (0.026) omitted f3 and so underestimated this by ~4×.**
- A2', if f3 + β ln x g'' ARE in U_app: fourth order, a⁴√R x^{−2}κ4 ≈ 0.015κ4, with κ4 = O(1) [E, not computed].
- A3, potential terms inside A: the dipole gives ≤ √(1+R)√(1+2.88)|δd|/R² = 0.0020|δd| [P]. φ3, if absent from U_app, gives ≤ 0.0072 [P].
**Sector B (upstream and lateral arc):** the vorticity is ≤ e^{−36}-small (wk0 item 12, [C/E]). So U − U_app = ∇(potential) up to O(e^{−36}R) terms.
- B1, dipole [P]: |∇(d cosθ/r)| = |d|/r², so the term is ≤ √((1+R)(1+2R))|δd|/R² = **0.01425|δd|**.
- B2, x0 error [P, first order]: the source shift gives (F/2π)|δx0| × 0.01425 = 0.0032|δx0|. The φ2 shift gives (3/4)|C|R^{−5/2}√((1+R)(1+2R))|δx0| = 0.0010|δx0|. Total **0.0043|δx0|**.
- B3, φ3 if absent from U_app [P]: ≤ 0.01425 × 0.752 × 4.78 = **0.051**. It is zero if φ3 is in U_app.
- B4, next multipoles O(R^{−3}) and the RS mean correction: [E/open], as in wk0 item 10.
**Totals.** The sup over the circle is the MAX of the two sectors, not their sum; wk0's verdict added them.
- Option I (U_app = f1, f2, φ2; x0 bordered): δ0 ≈ max(0.099 + 0.0128|δx0|, 0.051 + 0.014|δd| + 0.004|δx0|) ≈ 0.10. With b0 = 18.2: **b0δ0 ≈ 1.8 > 1 at R=100 [E]**. It decays like (ln R)R^{−1}.
- Option II (U_app also has f3 + β ln x g'' and φ3, all explicit; x0 and d bordered): δ0 ≈ max(0.013|δx0| + 0.015κ4 + 0.002|δd|, 0.014|δd| + 0.004|δx0|) + B4. With |δx0|, |δd| ≤ 1: **δ0 ≈ 0.03 and b0δ0 ≈ 0.55 [E]**. With d not bordered but |d| ~ 1: about the same.
- So **Option II is needed to get k=0 below 1 at R=100**. Everything it adds is closed form (β, B, C exact; f3 a Hermite series).

## 4. The dipole d [P negative result + recipe]
4.1 [P] The momentum and energy balances are blind to d. Off the wake, take the complex potential w = z + m log z + D/z + … (Γ0 = 0 by symmetry, NIGHT_LOG line 292).
 - Blasius: X − iY = (iρ/2)∮w'²dz. Since w'² = 1 + 2m/z + (m² + 2D)/z² + …, the residue is 2m, so the force is independent of D exactly, at every order.
 - Bernoulli: the energy flux ∮(p + ½|u|²)u·n = const·∮u·n = const·2πm is also independent of D.
 - At linear order around e1, the dipole's contribution to the momentum flux, −∮u'·n, is 0.
 **So the momentum and energy balances determine F (m) but give no bound on d.** Task item (4) as posed cannot be done; this is a structural fact, not a missing estimate.
4.2 Recipe [P structural]. Make d = (d1, 0) a bordered unknown (by symmetry d2 = 0 for k=0). Its row is the cos θ Fourier mode of ψ − ψ_app on r=R, off the wake: N_d := (1/π)∫_B (ψ − ψ_app)(R,θ) sinθ dθ-type projection, with ∂N_d/∂d1 = O(R^{−1}) ≠ 0.
 After NK, |δd| is part of the Newton enclosure radius, so B1 costs 0.014·|δd|, which is negligible.
 An a-priori size comes from the regularised impulse, d1 ≈ 1 + (1/2π)[∫_{r<R} y ω dA − (wake flux part already in m)] [E]. For the bare cylinder, d = 1.
4.3 Cheap estimate of d from the existing orbit file (the cos θ mode of ψ0 on the outer ring): this is possible, but it only gives [E], so it is not proposed.

## Verified vs estimated
[P]: f2 monotone and κ2 = 1/2; κ2' ≤ 0.637; closed-form F2; β = −1/(16√3) exactly (sign relative to wk0's S3); ∫f3 = √(3π)/2; C = −a²√(νπ/2); φ3 = Re B z^{−1}(log z − iπ) with B = (a³/2)√(3ν/π); γ = −x0/(4a²); the Lemma W and Lemma g'' weight bounds; the term-by-term W-bounds (A1, A3, B1–B3); momentum and energy are blind to d.
[E-num]: sup|f3| = 0.888 and sup|f3'| = 0.772 (Hermite, not interval-enclosed). [E]: F = 1.4, κ4, b0 = 18.2 (at Re_c), |d| ~ 1, the multipole and RS tails.
[open]: hypothesis H (a rigorous a-posteriori enclosure of U − U_app beyond the named terms), which is still what blocks a genuine [P] for δ0. Also wkl open item 1 (certified inverse of T_R').
