# 919 — A second program for condition (A)

**Status.** Condition (A) has now been computed by two programs that share no code. The second one works from both sides:
- *from below:* the form is evaluated on a space of 196,229 smooth test fields, directly from its definition;
- *from above:* the form is bounded for all fields, with a new derivation of the integrand, other cells and other penalties.

Both sides give the same answer as the first program: **34 negative directions, and none left with the 35 functionals.** The second program uses ordinary floating point without error bounds. It is a check, not a replacement for 916.

The check also found two gaps in the other documents. Both are closed, and no stated bound had to be changed.
- *In 915* a part of the residuals of the 35 solutions had not been counted (§6). R goes from 0.13709 to 0.13710, so R ≤ 0.1371 stays. (A later correction in 922 makes it 0.1372.)
- *Between 914 and 915–917:* they use two versions of the flow that differ by about 10⁻¹⁴ far out (§8). A lemma shows that this does not matter.

(Document 920, written on the same day, found a third mistake: a wrong factor in the evaluation of b. The values of b below are the corrected ones.)

In addition the residuals themselves have been compared at 2,360 single points. The two programs agree there to between 4 and 11 digits (§7).

## 1. The question
Condition (A) (908, 916) says for all test fields z

 ⟨L*z, Jz⟩ + Σ_{i≤35}β_ie_i(z)² ≥ ‖z‖_+².

918 named it as the only large computation without a second program. Everything below was written from the text of 908, 909, 914 and 916. None of the new programs imports anything from the first one. They read the same data files: the spline coefficients of the flow and of the 35 modes, 25 constants of the explicit wake, and the weights β_i.

## 2. The second program

| part | first program | second program |
|---|---|---|
| flow | formulas for all derivatives up to third order, on the curved angular mesh | only the *values* of the stream function are computed. Derivatives come from polynomials that interpolate them (`flow2.py`) |
| form on test fields | — | from the definition, by an identity for ⟨z, LJz⟩ (`form2.py`) |
| form at a point | Lemma 1 of 909 | derived again (`point2.py`) |
| cells | 543 strips, 9,789 cells, penalties by a fixed rule | 296 strips, 16,337 cells, penalties found by a search on each cell (`cell2nd.py`) |
| elimination | cell by cell, pairs of doubles | whole strips, ordinary doubles (`cells2nd.py`) |

*The identity.* With z = ∇^⊥ψ, v = ∇^⊥χ, U = ∇^⊥Ψ and U·∇v + v·∇U = ∇(U·v) − U×ω_v − v×ω_U one gets

 ⟨L*z, v⟩ = ⟨z, Lv⟩ = ∫{∇ψ·∇∂_tχ + Δχ U·∇ψ + ΔΨ(ψ_xχ_y − ψ_yχ_x) + νΔψΔχ}.

For v = Jz the stream function is χ = ψ + 𝓗ψ − T(εφ) − P₀(ε₀φ₀). Nothing else is needed: no partial integration, no Lemma 1.

*The test space.* Quintic splines in ln r and θ on 496 × (37 to 58) intervals, out to r = 10⁷. The time harmonics go up to 21 at the cylinder, 11 at r = 2.5, 6 from r = 14 to 48, 5 up to 250, 4 up to 400 and 3 up to 1,050. Further out only the steady harmonic is kept. Net swirl is included.

*The cells.* They reach out to r = 1.05·10⁹. The theory is that of 909 §4 (Lemma 2). So this part is not independent of the *mathematics* of 909. It is independent of the program, of the formulas for the integrand and of all numerical choices.

One choice turned out to matter. The penalty for φ = D_tψ_T costs a fixed fraction of ε|∇φ|², however small the cells are. My first version used 5 per cent everywhere, and two directions were left. The program now takes the smallest penalty from a list that keeps the form positive on the cell. This is mostly 0.02 per cent, and 0.001 per cent far out. Any choice with a positive form is allowed.

*Far out* the mesh has to be chosen with care, because ε₀/ν grows to 10⁸. If the cells are too wide, the fields ψ = f(y), which are carried along by the stream, are not represented well enough. If they are too small, the rounding errors of the cell matrices, which grow like ε₀/h³, are larger than the viscous terms. In both cases weakly negative directions appear that do not exist. With cells between 0.016 and 0.033 in θ away from the axis there are none.

## 3. How two such programs can be compared
Counting negative directions compares one integer. There is a much sharper comparison.

Let q be a quadratic form with N negative directions and e = (e_1,…,e_n) the functionals. Eliminate all fields from q(z) + 2t·e(z). What remains is a form in t, with a symmetric n × n matrix W. (For an invertible matrix q it is W = −e q^{-1}e^T.) Condition (A) holds if and only if N + n₋(W − (1/β)) = n, where n₋ counts negative eigenvalues.

**Lemma 1.** Let q₁(Dz) + 2t·e₁(Dz) ≤ q₂(z) + 2t·e(z) for all z and t, with a linear map D, and let both sides have N negative directions at t = 0. Then W₁ ≤ W₂.

*Proof.* Add t^TΛt on both sides. If the right side is negative on a k-dimensional space of pairs (z,t), then the left side is negative on its image under (z,t) ↦ (Dz,t), and this map is injective there. So N + n₋(W₁ + Λ) ≥ N + n₋(W₂ + Λ) for every symmetric Λ. Take Λ = −W₁ + δ with δ > 0. Then n₋(W₂ − W₁ + δ) = 0, hence W₂ ≥ W₁ − δ. ∎

- For the cells D maps a field to its data on the edges of the cells, and the left side is the bound of 909.
- For the test fields D is the inclusion.

So the exact matrix W lies between the two: **W_cells ≤ W ≤ W_test**, as matrices. That is a comparison in 35 dimensions, and it can be made for every radius R separately, with fields that vanish beyond R. An error in the first program that makes its bound too large, by more than the gap, would violate the inequality.

A single number is also useful: the smallest factor s for which (A) still holds with the weights sβ_i. It must be below 1, and it has to be ordered in the same way.

## 4. Result

| fields that vanish for r > | first program (916) | second program, all fields | second program, test fields |
|---|---|---|---|
| 14 | | 14, 0.685 | 14, 0.675 |
| 48 | 22, 0.747 | 21, 0.740 | 21, 0.725 |
| 120 | 27, 0.775 | 27, 0.766 | 26, 0.739 |
| 400 | 34, 0.853 | 34, 0.793 | 33, 0.744 |
| 1,050 | 34, 0.934 | 34, 0.794 | 33, 0.744 |
| 10⁴ to 10⁷ | | 34, 0.846 | 34, 0.774 |
| 1.05·10⁹ | | 34, 0.846 | |
| no restriction | 34, 0.968 | 34, 0.846 | |

Each entry: number of negative directions without functionals, and the factor s. The first two columns are upper bounds, the last one is a lower bound. (The test fields were run twice with different meshes; the table has the larger number.)

- The comparison was made at all 287 lines of the cells beyond the first negative direction. The counts never cross, and wherever they are equal the matrix inequality holds.
- **The matrix inequality holds for the whole domain.** The smallest eigenvalue of W_test − W_cells, scaled with the weights, is 0.017 for the first program and 0.005 for the second one.
- The total count is 34 from above and from below. So it is exactly 34.
- With the 35 functionals no negative direction is left at any of these radii, in both programs.
- The second cell bound is sharper than the first one: it needs only 85 per cent of the weights. The first program carries all error terms of 916.
- *The last line of the table.* Beyond r = 1.05·10⁹ there are no cells. The region outside is estimated by hand, as in the first program (909 §7). With free data on the last line one weakly negative direction is left, a uniform translation of the fluid far away. The terms of Lemma 6 of 909 remove it.

## 5. Checks of the parts
1. *The flow.* Values and three derivatives against the first program at ten places between r = 1 and 10⁵: differences below 10⁻⁹ for the velocity, its gradient and the vorticity, and below 10⁻⁷ for the gradient of the vorticity. With the new program alone the flow satisfies the vorticity equation, with residuals between 10⁻¹⁷ and 10⁻⁶ at 13 places. So the signs, the frequency and the time functions are what they should be.
2. *The form.* The definition, with the vectors L*z and Jz multiplied at every point and every time, against `form2.py`: seven digits for random spline fields, limited by the quadrature (`check_form2.py`).
3. *The form at a point.* `point2.py` against `form2.py` for random fields: nine to ten digits. Against the matrices of the first program at eight places between r = 1 and 2,000: 10⁻⁹ or better in every entry.
4. *High harmonics.* The number of harmonics that must be coupled was found with the new program at 27 radii. It is everywhere at or below the number used in 916. Keeping five or six more harmonics at the points changes the entries of the cell matrices by less than 10⁻¹² (`scan_K1.py`, `tail_km.py`).
5. *The bound of a cell.* For random fields, with all harmonics, on ten cells from the cylinder to r = 8·10⁸: the integral is above the bound in all 200 cases (`check_cell2nd.py`).

## 6. A gap in 915, and its repair
With the same tools I looked at the other two computed inputs of the proof, the residual F(ū) and the residuals ρ_i of the 35 solutions (`dual2.py`). Test fields give lower bounds for their dual norms. These must lie below the upper bounds of 914 and 915.

For one part they did not. The solutions x_i have the harmonics 0 to 11. Their residual also has harmonics above 11, from products with the flow. 915 said that these contribute 4·10⁻⁵ to R. The test fields gave 9·10⁻⁴ for the harmonic 12 alone.

*The reason.* `rigc.py` adds the products of harmonic k ≤ 17 only for r > R_k, because the main kernel is meant to cover r < R_k. But the main kernel had been run for the harmonics 1 to 11 only. So **the harmonics 12 to 17 of the residuals were missing for r < R_k** (R_k between 78 and 115). For k ≥ 18 the products are counted everywhere.

*The repair.* The kernel has now been run for the harmonics 12 to 17 as well, for all 35 solutions. One thing had to be changed. The residual is split into a slowly varying part, which is integrated along θ, and a rest, which is integrated along r. 913 does this with the splines of the solver, since the residual is nearly orthogonal to them. For a harmonic that was not solved for it is not orthogonal, and the bound comes out 50 times too large. Now the split uses radial splines with steps of 3 for these harmonics. They take out the slowly varying part only. Any splines are allowed here (913, Remark 3).

| harmonic | 12 | 13 | 14 | 15 | 16 | 17 |
|---|---|---|---|---|---|---|
| contribution to R, upper bound | 1.3·10⁻³ | 1.4·10⁻⁴ | 3.3·10⁻⁵ | 6.2·10⁻⁶ | 9.4·10⁻⁷ | 3.9·10⁻⁷ |
| lower bound from test fields | 9.4·10⁻⁴ | 9.1·10⁻⁵ | 2.6·10⁻⁵ | 3.4·10⁻⁶ | 6.6·10⁻⁷ | 1.3·10⁻⁷ |

The squares add. So the sum for r < R_e is 0.13151 as before (it changes in the sixth decimal), and R ≤ 0.1371 remains true.

*The other harmonics.* Here the test fields agree with the bounds (radial cells of 0.4 to 7, 51 to 92 angular cells):

| harmonic | 0 | 1 | 2 | 3 | 4 | 5 | 6–8 |
|---|---|---|---|---|---|---|---|
| ‖F(ū)‖, upper bound (914) | 3.4·10⁻⁸ | 1.2·10⁻⁷ | 7.4·10⁻⁸ | 7.5·10⁻⁸ | 7.7·10⁻⁸ | 6.4·10⁻⁸ | 6.4·10⁻⁸ |
| lower bound | (noise) | 2.1·10⁻⁸ | 3.0·10⁻⁸ | 2.8·10⁻⁸ | 2.9·10⁻⁸ | 2.8·10⁻⁸ | 3.0·10⁻⁸ |
| contribution to R, upper bound (915) | 0.109 | 0.027 | 0.009 | 0.019 | 0.003 | 0.064 | 0.008 |
| lower bound | 0.0084 | 0.0018 | 0.0008 | 0.0003 | 0.0002 | 0.0011 | 0.0003 |

*(Corrected on 30 December.)* The table had the lower bound 1.9·10⁻⁸ for harmonic 0 of the flow. That was rounding noise of the test program: the number grows like 1/h² if the mesh is refined, and the true norm is 4.4·10⁻¹⁰ (921 §6).

The bounds for R are far from sharp; 921 §4 explains why. What is left in the harmonics 1 to 8 are mainly smooth waves from the last steps of the iteration in 915 §2. They vary along r, but they are integrated along θ, because the splines of the solver represent them. This is allowed, and it is good enough: 917 needs R below about 0.26.

## 7. The residuals at single points
§6 compares norms. The function under the norm can be compared directly. The programs of 914 and 915 evaluate the residual of the vorticity equation at their Gauss nodes, from formulas with derivatives of the splines and of the angular map. `check_residual.py` evaluates the same equations at the same nodes in a different way: it takes only values of the stream functions, in extended precision, on the cell around the node, and differentiates the interpolating polynomial.

- *The orbit:* harmonics 0, 1, 2, 3, 5, 8, 12 and 16, 40 random nodes each, r < 126. (Harmonic 0 between r = 8 and 60, where its residual is largest. Elsewhere it is below the rounding errors of this check.)
- *The solutions* x_0, x_2, x_5, x_9 and x_28: harmonics 0 to 5, 7, 11 and 13, 40 nodes each, r < 388. For x_0 and x_5 also the harmonic 0 out to r = 9·10⁷.

The difference is measured against the largest residual at the same radius. For each harmonic the median is between 2·10⁻¹² and 4·10⁻⁵, and nine out of ten nodes are below 1.1·10⁻³ (`run/residual_points.txt`). The larger numbers belong to harmonic 0 and to places near the cylinder where the residual is of the size of the rounding errors.

So the functions that 914 and 915 integrate are right. What was left with one program only is the estimate of their dual norms (913). It is bracketed from below by §6, and 921 has now done it a second time from above.

## 8. One flow in two versions
> **Note (30 December, see 923 §1).** The maxima below were taken over sample points. `a923/twoflows923.py` bounds them between the points as well. The form of (A) changes by at most 4.2·10⁻⁴‖z‖_+². And R₀ is 199,297, not 201,300.

In every step ū must be the same function. While reading the data files I noticed that this is not literally so. The difference is in the localised part of the steady wake.
- *914* uses a spline for r < R₀ = 201,300 and the explicit formula beyond.
- *915, 916 and 917* use a spline out to r = 2.04·10¹¹.

For r < R₀ the two velocities agree to 10⁻¹⁷. Beyond R₀ the difference d is the interpolation error of the longer spline. It is at most 2.5·10⁻¹⁴, but it extends over a very large region: its L² norm is 4·10⁻⁶. So the residual of the longer spline could be much larger than the bound of 914. **Therefore ū is the flow of 914**, and the other steps need a lemma.

**Lemma 2.** If the flow of 915–917 is replaced by that of 914, then
1. the form of (A) and the forms M of 917 §4 change by at most 5·10⁻⁴‖z‖_+²;
2. R changes by at most 5·10⁻⁷.

*Proof.* 1. d is steady and lives in r > R₀. There the oscillating harmonics of z are positive at every point, and d is too small to matter for them (916, Lemma 9). For the steady part put E = ε + ε₀, a² = ν∫|∇²ψ|², b² = ∫E|∇φ|² and ρ² = x² + |y|^{10/3}, all over r > R₀. Then ‖z‖_+² contains 0.3a² + 0.2b². As in 909 §7,

 ‖r^{0.4}ψ_xy‖ ≤ 2.75b, ‖ρ^{−0.6}ψ_y‖ ≤ 13.75b + 15a, ‖E^{1/2}φ/r‖ ≤ b, ‖E^{1/2}ψ_x/r‖ ≤ 1.02b.

The second one is Lemma 4 of 909, which holds for r > R₀ as well. The form at a point is quadratic in the derivatives of ψ and in φ = U·∇ψ (Lemma 1 of 909). So the change is a sum of products of two of these norms. The coefficients are maxima of d, of its strain s, its vorticity w and ∇w, with weights in r and ρ. `twoflows.py` computes them at 196 points of every cell of the spline and adds everything up, including the exact divergence of 909 §7. For r < 9.57·10⁸, where the cells end, the sum is at most 3.1·10⁻⁴(0.3a² + 0.2b²). Two thirds of it come from the term −2∫s₁₂ψ_xψ_y, with sup|s₁₂|rρ^{0.6}E^{−1/2} = 8.7·10⁻⁷. Beyond r = 9.57·10⁸ the estimates of 909, 916 and 917 use the explicit formula anyway. The forms of 917 contain two more kinds of terms, κ_S∫v·Sv and the weighted squares of v = Jz. There d enters through E|s| ≤ 9·10⁻¹¹ and through E^{1/2}∇(d·∇ψ), and both are smaller than the terms above.
2. The residual of a combination X = Σβ_i^{1/2}c_ix_i with |c| ≤ 1 changes by div(d⊗X + X⊗d). This costs at most 2(ην)^{−1/2}‖d⊗X‖₂. For r > R₀ the steady part of X satisfies ‖X(x,·)‖₂ ≤ 1.7 (917 §3), so its norm up to r = 2.04·10¹¹ is at most 1.1·10⁶. The oscillating part decays like r^{−2} and is negligible. And |d| ≤ 2.5·10⁻¹⁴. ∎

*Consequences.* 917 has to pay for a loss of 2·10⁻³‖z‖_+² in (A) and in the forms M already. Now it is 2.5·10⁻³, and b changes from 9.08·10⁵ to 9.09·10⁵. The stated bound b ≤ 9.13·10⁵ covers both. R is at most 0.137096 + 5·10⁻⁷ < 0.1371. So **the two versions do not change any stated bound.** (922 has new constants. They contain a loss of 3·10⁻³; the additional part comes from 922 §1 (7).)

(The maxima are taken over the 196 points of each cell and not proved between them. There is room: b ≤ 9.13·10⁵ holds for a loss of up to 4·10⁻³, so the change of the forms could be six times larger.)

## 9. What this does and does not show
- Condition (A) and its count have been reproduced by a second program, for smooth fields from the definition and for all fields by a second cell computation.
- The second program has no error bounds. The rigorous statement is still that of 916.
- The mathematics of the cell bound (909 §4) is the same in both programs. The test fields do not use it, and they agree.
- The region r > 1.05·10⁹ is treated by hand (909 §7). Both programs use that part.
- Nobody else has checked the lemmas or the programs yet.

## Files
`scripts/a919/`: `flow2.py` (values of the flow and of the functionals), `wakepot.npz` (constants of the explicit wake), `form2.py`, `mesh2.py`, `strips.py`, `count2.py` (test fields), `point2.py`, `cell2nd.py`, `cells2nd.py` (cells), `compare.py` (table and matrix inequality), `dual2.py` (dual norms of the residuals), `check_residual.py` (§7), `against_first/twoflows.py` (§8), `check_flow2.py`, `check_form2.py`, `check_cell2nd.py`, `scan_K1.py`, `tail_km.py` (checks), `against_first/` (comparison with the first program; only these scripts import it), `run/` (output). `scripts/a908/run919/`: the harmonics 12 to 17 of the residuals.

The programs read the unpacked data files from two folders, given by the variables ORBIT919 (the orbit, `data/re50/run915/orbit914b.tar.xz`) and MODES919 (modes and solutions, `data/re50/final/` and `data/re50/run915/`).
