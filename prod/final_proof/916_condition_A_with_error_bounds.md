# 916 — Condition (A) with every error bounded

**Status.** Lemmas 1–9 are proved by hand. With them the computation of §7 shows that **condition (A) holds for Re = 50**, for the orbit of 914 and 35 functionals, with the errors of the flow, of the integrals, of the functionals and of rounding included. The programs have not been checked by a second person. (922 §1 (7) adds a small correction: in φ = D_t(Tψ) a slightly smoothed flow has to be used. It costs 3·10⁻⁴‖z‖_+².)

## 1. The task
Condition (A) says: for all test fields z

 ⟨L*z, Jz⟩ + Σβ_ie_i(z)² ≥ ‖z‖_+².

Document 909 proved it up to rounding and quadrature. The proof cuts the exterior into cells. On each cell the form is u^TC̃(x)u with u = (ψ_ρρ, ψ_ρθ, ψ_θθ, ψ_ρ, ψ_θ, ψ) ⊗ (time functions), and the best lower bound for given data of the cell comes from the matrix

 𝒢 = ∫p C̃^{−1}p^T  (p: the polynomials that enter the moments of u).

An upper bound for 𝒢 gives a lower bound for the form. In 909 the integral was a Gauss sum. Three things were missing: the error of this sum, the error of the flow, and rounding. This document supplies them. The code is `cell3.py`.

## 2. The flow on a cell
On each cell the seven quantities

 u_r/r, u_θ/r, Ψ_rr, (Ψ_θ/r)_r, Ψ_θθ/r² + Ψ_r/r, rW_r, rW_θ

of the orbit are replaced by polynomials in (ρ,θ) of degree 9, 13 or 17 in each variable, for each time harmonic. The coefficients are those of the interpolation at Gauss points, but this does not matter: any polynomials are allowed. (Far out the localised part of the steady wake is taken from a spline that differs from the flow of 914 by about 10⁻¹⁴. This costs at most 4·10⁻⁴ of ‖z‖_+²; see 919 §8.)

**Lemma 1 (distance).** `flowerr.py` returns numbers e₁,…,e₇ for each cell such that, at every point of the cell, the sum over all time harmonics of the amplitudes of the difference is at most e_j.

*Proof.* The radial edges of the cells are knots of the common mesh of 914. So a cell is covered by pieces on which every spline is one polynomial and all other functions are analytic. On a piece the difference D is computed at m × m Gauss nodes (m = 10, far out 14) with the formulas of 914. Let K(d,m) be the largest value on [−1,1] of a polynomial of degree d that is at most 1 at the m Gauss nodes. If a polynomial of degree d has distance δ_d from D, then

 sup|D| ≤ K(d,m)² max_nodes|D| + (1 + K(d,m)²)δ_d.

δ_d is bounded by the majorants of 914 on Bernstein ellipses. The best d is used. K(d,m) is the value of a linear programme; for example K(9,14) < 2. ∎

The multiplication by a function of time with amplitudes a_k is an operator in L²(time) with norm at most Σ|a_k|. So e_j bounds the norm of the j-th difference as an operator.

*Far out* the largest part of the flow is the uniform stream, and its distance from a polynomial must be about 10⁻¹⁴ there, because the cells are long: a velocity error δ costs δr/ν compared with the viscosity. The majorants above give only 10⁻¹¹ for 14 nodes. So for r > 3·10⁵ the uniform stream is compared with its own polynomial, where the error of the interpolation is known, and only the rest is treated as above.

**Lemma 2 (price).** For suitable numbers E_ij ≥ 0 that are computed from the e_j (`formerr.py`),

 form(orbit) ≥ form(polynomials) − K_Gε(|G_r|² + |G_θ|²) − K_Pε|∇φ|² − K_F|φ|² − Σ_ijE_ij|u_i||u_j|.

*Proof.* Every term of the form is a product of two linear maps of u, and each map is a sum of blocks with a norm and an error. A product changes by |P||δQ| + |δP||Q| + |δP||δQ|. The squares ε|G|², ε|∇φ|² and |φ|² have large coefficients. There 2|a||δa| ≤ κ|a|² + |δa|²/κ is used, so that their price is quadratic in the error. The parts κ are K_G = K_P = 2·10⁻⁴; the reserve of 909 pays for them. ∎

The last sum is estimated by Σ_iD_i|u_i|² with weights s_i: E_ij|u_i||u_j| ≤ ½E_ij(s_j|u_i|²/s_i + s_i|u_j|²/s_j). The D_i are subtracted from the diagonal of C̃. They are at most a few per cent of the reserve, mostly much less.

## 3. The integral of the inverse
**Lemma 3.** Let C̃ > 0 on a box, Y(x) any symmetric matrix function and S = 1 − C̃Y. If |S| ≤ σ < 1 on the box, then

 ∫pC̃^{−1}p^T ≤ ∫p{Y + ½(YS + S^TY)}p^T + κ∫pp^T,  κ = σ² sup|Y|/(1 − σ).

If |S| < 1 on the box and Y > 0 at one point, then C̃ > 0 on the whole box.

*Proof.* C̃^{−1} = Y + YS + S^TC̃^{−1}S, since S^TC̃^{−1}S = (1 − YC̃)C̃^{−1}(1 − C̃Y) = C̃^{−1} − 2Y + YC̃Y. And |C̃^{−1}| = |Y(1−S)^{−1}| ≤ |Y|/(1−σ). If |S| < 1 then C̃Y is invertible, so C̃ and Y are invertible on the box and keep the number of their negative eigenvalues. At the one point C̃Y = 1 − S with |S| < 1 and Y > 0 gives C̃ > 0: Y^{1/2}C̃Y^{1/2} is similar to C̃Y, whose spectrum lies in |λ − 1| < 1. ∎

The cell is cut into boxes. On a box:
- C̃ (scaled to unit diagonal) is replaced by the polynomial that interpolates it at n × n Gauss points (n = 14, 18 or 22), minus a number e_C times the unit matrix.
- Y is the polynomial that interpolates C̃^{−1} at 7 × 7, 9 × 9 or 11 × 11 points.
- The integral is a Gauss sum with 24 × 24 nodes.

**Lemma 4 (interpolation).** Let V_i(R) bound |C̃| if the i-th variable runs through the Bernstein ellipse E_R and the other is real. Let Λ be the Lebesgue constant of the n Gauss points. Then the interpolation error is at most

 e_C = (1+Λ)·2V₁R^{−(n−1)}/(R−1) + Λ(1+Λ)·2V₂R^{−(n−1)}/(R−1).

*Proof.* As Lemma 2 of 914, with the maximum norm. ∎

V_i comes from the coefficients of the polynomials (|P_k| ≤ R^k on E_R) and from ball arithmetic for ε and ν/r². The parts of C̃ that do not depend on x do not matter. The bound is computed for the steady and the oscillating time functions separately, since their diagonals differ by many orders far out.

*Cartesian components.* For r > 5·10⁶ the form is extremely anisotropic. In polar variables the scaled C̃^{−1} is of size 10⁷ at some angles, because the direction of the stream is not one of the axes. So there the bounds are made for M^TC̃M, where u = Mw and w = (r²ψ_xx, r²ψ_xy, r²ψ_yy, rψ_x, rψ_y, ψ). M depends on θ only and is a trigonometric polynomial. Then the scaled inverse is at most 4 in almost all cells, and one box per cell is enough. The integrals are transformed back at the nodes of the Gauss rule.

**Lemma 5 (from the nodes to the box).** Let S have distance δ_d from matrix polynomials of degree d in each variable. Then sup|S| ≤ K(d,24)² max_nodes|S| + (1 + K(d,24)²)δ_d. Here δ_d follows from the Legendre coefficients of C̃ and Y in the same way as in Lemma 4.

**The Gauss sums.** Let f be analytic in E_R and |f| ≤ M there. Then the error of the Gauss rule with N ≥ 2 nodes on [−1,1] is at most (64/15)MR^{−2N}/(1−R^{−2}): the Chebyshev coefficients of f are at most 2MR^{−k}, odd ones do not contribute, for even k ≥ 2N the integral of T_k is at most 2/(k²−1) and the sum at most 2, and polynomials of degree 2N − 1 are integrated exactly. This is used entry by entry. An entry of the integrand is bounded by (a_ia_j)^{1/2} with a_i from the majorants, so the error matrix is at most (Σ_ia_i)-times its diagonal, and that is added to the diagonal. With N = 24 it never matters.

**Lemma 6 (the harmonics beyond K_M).** Lemma K of 909 needs, at each point, the maxima over the time of |U|, |S|, |∇U| and of their oscillating parts. A box is divided into 12 × 16 patches. On each patch these maxima are bounded by their values on a grid plus ((πn₁/N₁)² + (πn₂/N₂)²)F/8, F the maximum over the box.

*Proof.* Each quantity is a supremum of linear functionals of polynomials f of degree n. In x = cos φ, f is a trigonometric polynomial, and |f″| ≤ n²F by Bernstein's inequality. So linear interpolation between grid points π/N apart in φ has an error of at most (πn/N)²F/8. F itself is at most the grid maximum divided by cosines (Ehlich and Zeller). The velocity is r times a polynomial; r is a polynomial of degree 6 in ρ up to 10⁻⁷. ∎

## 4. Rounding
Double precision is not enough. In the data of a cell a slowly varying field is a sum of terms that cancel to about 10⁻⁷ of their size, because one diagonal entry is of the size h₁⁻⁴ (h₁ the length of the cell). A bound of the rounding errors is relative to the size of the terms, so it has to be far below that. With double precision it costs up to 0.3|v|² per cell for a uniform velocity v, which is more than the form itself. Therefore the condensed matrix of each cell and the whole elimination are computed with pairs of doubles (`ddla.c`).

**Lemma 7.** Let u = 2⁻⁵³. One step s ← s + ab of `ddla.c` has an error of at most 8u²(|s| + |ab|). Let F be a symmetric matrix with N rows and let |F_ij| ≤ (D_iD_j)^{1/2}. Then the matrix product, the Cholesky factorisation of a block and the triangular solution give the exact result for a matrix F + ΔF with |ΔF_ij| ≤ γ(D_iD_j)^{1/2}, γ = 16(N+2)u². So it is enough to subtract NγD_i from the diagonal before and after the step.

*Proof.* The first statement: a_hb_h is split exactly, a_lb_l is dropped, and the additions are the usual error-free ones. The others are the standard backward error bounds with this step in place of the usual one. The rows of the Cholesky factor have the norm F_ii^{1/2}, so |L||L^T|_ij ≤ (F_iiF_jj)^{1/2} by Cauchy–Schwarz; the same holds for the triangular solution and the product Y^TY, if the squares of the columns of Y are added to D. And Σ_ijγ(D_iD_j)^{1/2}|x_i||x_j| ≤ Nγ ΣD_ix_i². ∎

For a positive matrix D_i = F_ii will do. The matrices of the elimination are not positive (see below), and there an off-diagonal entry can be larger than the diagonal ones. So D comes from a scaling of the matrix that makes all entries at most 1 (`equil`). I subtract four times as much as the lemma asks for. For the largest matrices, N ≈ 10⁴, this is 10⁻²² of the diagonal.

The sums over the Gauss points are still made with doubles. For n points the error of an entry is at most 4(n+50)u(D_iD_j)^{1/2}, and this holds for all entries of the joint Gram matrix of the moments, of φ and of the functionals. It is covered by a shift of the diagonal of this matrix. The maps from the data of the cell to the moments are computed with balls of 200 bits.

*A test.* For the field ψ = y, a uniform stream, and for smooth fields the bound of a cell agrees with the exact value of the form to one or two per cent, mostly much better.

**Negative directions.** The form of the first strips has negative directions; only the functionals remove them, and these are known at the very end. Lemma 7 needs positive pivots. So if the block A that is to be eliminated is not positive, its approximate negative eigenvectors v_q are computed in double precision, and the squares (v_q·x)² are added to the block. This is exact for any vectors v_q, because it is undone by new unknowns:

 −(v·x)² = min_s[s² − 2s(v·x)].

The numbers s are carried along in the last rows of the matrix. All pivots are positive then.

**Lemma 8 (counting).** After the elimination of all fields of a strip let G be the block of the numbers s, in a basis in which it is nearly diagonal.
(i) The directions in which G is positive can be eliminated, with positive pivots.
(ii) If G is negative definite on n of the others, these can be eliminated as well: the number of negative eigenvalues of the whole matrix is n plus that of the Schur complement. The errors are treated as in Lemma 7, with −F in place of F.

*Proof.* The value of the form is the minimum over all fields and all numbers s, and the order of the minimisations does not matter. This gives (i). (ii) is the additivity of the inertia (Haynsworth). A lower bound of S − W^TG^{−1}W is an upper bound of the Schur complement of −F, so all shifts are reversed. ∎

Step (ii) is essential. Without it the numbers in the matrix grow by a constant factor from strip to strip, because the same negative direction is met again in every strip. After 340 strips they were 10³⁰⁰. With it a new square is needed only when a new negative direction appears, and the total is counted along the way.

What is left at the end is one matrix with 35 multipliers of the functionals. (A) holds if the count together with the negative eigenvalues of this matrix is at most 35.

## 5. The functionals
e_i(z) = ν∫χω_iω(z). The densities νχω_i are splines on another mesh, so on a cell they are not analytic. They are replaced by polynomials of degree 17, the interpolation at 18 × 18 Gauss points. (The modes are those of 909, made smooth and written as splines of degree 11 on meshes whose knots belong to the common mesh.)

**Harmonics that are eliminated at each point.** For r > 123 the cells carry fewer harmonics than the functionals have. The others may not simply be dropped: for harmonic 3 between r = 123 and 250 this would cost a thousand times more than what is allowed below. But they can be eliminated at each point together with the fields. Lemma 2 of 909 needs the Gram matrix of all linear functions of u that are prescribed or that enter linearly. The densities of the functionals are such linear functions, with components in all harmonics up to 5. So 𝒢 is computed with these components included.

**The error.** Let q_i be the largest value of |νχω_i − polynomial| on a cell, amplitudes summed over the harmonics, with the harmonics that are left out. By Cauchy–Schwarz the change of Σβ_ie_i² is paid by a part κ of the weights β_i and a part κ′ of ην∫|ω|², if

 S := 2Σ_iβ_iΣ_cellsq_i²r²|cell| ≤ κκ′ην.

I use κ = 2·10⁻² and κ′ = 10⁻³, so S ≤ 2.4·10⁻⁷ is needed. q_i is bounded like the distance in Lemma 1, by the same program without the explicit parts (`mode8.py`).

*Where the cut-off falls* (3,000 < r < 10,147), χ is a polynomial of degree 5 in ln r on every strip. Let I be the interpolation at the 18 × 18 Gauss points and P a polynomial of degree 12 in ln r and 17 in θ. Then I(χP) = χP, so χω_i − I(χω_i) = f − If with f = χ(ω_i − P). The mean square of If over the cell is a Gauss sum of |f|², because the Gauss rule is exact for |If|². So the square root of the mean square of the error is at most 2 sup|f|, and only mean squares enter S.

**The result is S ≤ 1.93·10⁻⁷** (`sumS.py`).

| r | S |
|---|---|
| 1 – 8.4 | 1.6·10⁻⁸ |
| 8.4 – 48 | 1.69·10⁻⁷ (almost all of it from three strips with 8.4 < r < 15) |
| 48 – 400 | 3·10⁻¹⁰ |
| 400 – 1,050 | 7.0·10⁻⁹ |
| 1,050 – 10,147 | 6·10⁻¹⁰ |

## 6. Far out
For r > 2,600 only the steady harmonic is kept in the cells, and the flow is replaced by its steady part.

**Lemma 9.** (i) *The oscillating part of the flow.* For r > 2,600 it is a potential flow Ũ, the sum of the tails of the harmonics 1 to 3, and |Ũ| ≤ 3.1·10⁻⁹(2600/r)². If the orbit is replaced there by its steady part U₀, the two sides of (A) change together by at most 2·10⁻³(ην‖∇z‖² + C₀‖z̃‖²).
(ii) *The steady flow.* Then the harmonics of z decouple. For each k ≥ 1 the form at a point is at least L_k|z_k|², with

 L_k = A′B(kΩ)²/(A′+B|U|²) + γ_k(kΩ − |∇U|) − γ_k²|U|²/(cA) − C₀ − |S| − c₁ − c₂,
 A = ν(1 − η − ετ_k²(4|S| + 0.71|∇W|)), B = (1 − δ − κ)ετ_k², κ = 0.05,
 c₁ = 0.71νετ_k²|∇W|, c₂ = ετ_k²((|S| + δ|∇U|)²/κ + (1+δ)|∇U|²).

Here A′ = A if γ_k = 0 (k ≤ 2). For k = 3, 4, 5 A′ = A/2 and c = 2. For k ≥ 6 the first term is absent, and c = 4.

*Proof.* (i) Beyond 2,600 the vorticity of Ũ is zero and ε is constant. Every term of the form that is linear in Ũ connects two different harmonics of z, so at least one of its two factors belongs to z̃. For the other one, if it is the steady part z₀ itself, use ∫|z₀|²/(4r²(1+ln r)²) ≤ ∫|∂_rz₀|², which holds because z₀ = 0 on the wall. So every term is a product of two of the numbers ‖∇z‖₂ and ‖z̃‖₂ with a coefficient that decreases with r. The largest one is (ε+ε₀)|∇U₀||Ũ|·2r(1+ln r). `osctail.py` adds all of them.
(ii) Write z = z_k, D = D_tz = ikΩz + U·∇z. The terms of Lemma 1 of 909 are, at a point:
1. ν(1−η)|∇z|² − (C₀ + |S|)|z|² at least.
2. With 𝓗: γ_kkΩ|z|² − γ_k(|U||∇z||z| + |∇U||z|²) at least.
3. With ε: G = D − Sz and 𝓛z = D − z·∇U give ε(|G|² − ¼W²|z|² − δ|𝓛z|²) ≥ ε{(1−δ)|D|² − 2(|S|+δ|∇U|)|D||z| − (δ+1)|∇U|²|z|²}. Young's inequality with κ gives B|D|² − c₂|z|² after multiplication with τ_k².
4. The viscous part with ε is at most ντ_k²ε(4|S||∇z|² + √2|∇W||z||∇z|), since |S:∇²ψ| ≤ √2|S||∇z| and |Δψ| ≤ √2|∇z|.
Now ikΩz = D − U·∇z, so kΩ|z| ≤ |D| + |U||∇z| ≤ (1/B + |U|²/A′)^{1/2}(B|D|² + A′|∇z|²)^{1/2}. The rest of A|∇z|² pays for γ_k|U||∇z||z|. ∎

`osc8.py` evaluates L_k with bounds of |U|, |S|, |∇U| on 192 patches of each cell (Lemma 6) and of |∇W|. The smallest values for k = 1,…,6 are 0.00088, 0.012, 0.027, 0.055, 0.065 and 0.12. For larger k they grow, since γ_k does not decrease and τ_k = 0. So all oscillating harmonics are positive at every point with r > 2,600.

So only the steady harmonic is left, and its cells are cheap. They go up to R = 9.57·10⁸. Beyond, the lemmas of 909 §7 apply.

The matrix C̃ is extreme there: ε̂ ≈ 2·10⁶ stands next to ν/r² ≈ 4·10⁻²⁰, and the cells are 10³ times longer than high. What makes the bounds work are three observations. The commutator of 907 vanishes for a steady flow and the steady harmonic, so its price does not have to be paid. In the exact divergence of 909 §7 the terms with sin θ are small, because the wake is thin. And the two penalties of a cell are chosen after the price of the flow has been subtracted, not before.

## 7. Result
**The weights.** With the weights β_i of 909 the count is 39 instead of 35: the reserve of the functionals was too small for the errors. So I use larger ones (`beta916.npz`). This is allowed, since (A) may hold with any β_i ≥ 0. The weights then enter the constants of 915 and 917. Most of the β_i^{1/2} are at most 14 per cent larger than before. The first one is 39 per cent larger (6.64), and i = 9, 28, 31, 32, 33, 34 are 15 to 75 per cent larger.

| r | strips | cells | negative directions counted at the end |
|---|---|---|---|
| 1 – 48 | 29 | 387 | 22 |
| 48 – 120 | 23 | 340 | 27 |
| 120 – 400 | 55 | 692 | 34 |
| 400 – 1,050 | 92 | 1,257 | 34 |
| 1,050 – 9.57·10⁸ | 344 | 7,113 | 34 |

After the last strip a matrix with 83 rows is left. It belongs to the multipliers of the 35 functionals and to the free data at r = R. The two terms of Lemma 6 of 909 are added with the factors 0.7 and 0.3. Their constants are now upper bounds for all r ≥ R (`tail17.py`, with the majorants of 917 §4): the lower bound in Lemma 5 of 909 is 0.073(a² + b²), and the numbers of Lemma 6 are 55.7 and 1,130.

The last matrix has exactly one negative eigenvalue; the next ones are 0.017, 0.22, 0.32. (They are for κ = 0.02 in §5. For κ = 0.01 the first one is 0.030, for κ = 0.03 it is 0.003.) So the count is 34 + 1 = 35, as many as there are functionals. **Therefore (A) holds**, with the factor 1 − 2·10⁻³ in front of ‖z‖_+² because of Lemma 9 (i).

## 8. What is still missing
1. An independent check of the programs by another person. (A second program for (A), written from scratch, gives the same count from both sides: document 919.)
2. The other constants of the closing inequality (912 §6). They are the subject of 917.

## Files
`scripts/a909/`: `cell3.py` (cells, elimination, last step), `formerr.py` (Lemma 2), `flowerr.py` and `fa.c` (Lemma 1), `flow9.py` (orbit of 914 at arbitrary points), `tailk.py` (Lemma K), `mode8.py` (the error of the functionals), `osctail.py` and `osc8.py` (Lemma 9), `tail17.py` and `maj17.py` (the region r > R), `ddla.c` and `ddla.py` (pairs of doubles). `run916/`: run scripts and output.
