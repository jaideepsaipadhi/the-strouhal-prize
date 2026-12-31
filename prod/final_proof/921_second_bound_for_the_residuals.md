# 921 — A second upper bound for the residuals

**Status.** 914 and 915 turn the pointwise residuals into upper bounds of their dual norms. This step has now been done a second time, in a different way and with a different program. The old bounds are confirmed, and the new ones are smaller.

| | first bound | second bound |
|---|---|---|
| ‖F(ū)‖, the residual of the flow | 2.04·10⁻⁷ | **1.55·10⁻⁷** |
| R, the residuals of the 35 solutions | 0.1372 | **0.0196** |

The second method is nearly exact: for functionals with a known norm it is right to nine digits (§5). So the numbers in the last column are not only bounds, they are close to the true values. For the 35 solutions the first method had lost a large factor. §4 explains why.

The second program uses ordinary floating point without error bounds. The proof uses the first bounds. They are larger, so nothing has to be changed. With the second bounds the last inequality would read 4b‖F(ū)‖ ≈ 0.42 instead of 0.716.

One statement in 919 was wrong and is corrected here (§6).

## 1. The question
The residual of harmonic k acts on test fields z = ∇^⊥ζ. On the half plane y > 0, with ρ = ln r and the angular variable x of 914,

 F⁺(z) = ∫∫g ζ dxdρ + (terms on the axis) + (products for r > R_k),

and the norm of a test field is ‖z‖² = ην‖∇z‖² + C₀‖z‖² (without C₀ for k = 0). What is the largest value of F⁺(z)/‖z‖?

913 integrates g twice, once along r and once along θ, and pairs the result with ∇z. That is an upper bound for any choice of the splitting. Here the problem is solved instead.

The input is the same: the values of g at the Gauss nodes, from the first program. They have been compared with a second program at 2,360 points (919 §7). This document is about what happens after that.

## 2. Separation of variables
The norm does not change under rotations. So the angular modes separate. For even k write ζ = Σ_{n≥1}f_n(ρ) sin nθ, for odd k ζ = Σ_{n≥0}f_n(ρ) cos nθ. On the cylinder f_n = f_n′ = 0, except that f_0 may be a constant there.

**Lemma 1.** On the half plane

 ‖z‖² = (π/2)Σ_n∫{ην e^{−2ρ}(f_n″ − n²f_n)² + C₀(f_n′² + n²f_n²)}dρ (with π instead of π/2 for n = 0).

*Proof.* z vanishes on the cylinder and is divergence-free, so ‖∇z‖₂ = ‖ω_z‖₂ with ω_z = −Δζ = −r^{−2}Σ(f_n″ − n²f_n) sin nθ. The rest is Parseval's identity. ∎

Let G_n(ρ) be the load of mode n: the integral of g against sin nΘ or cos nΘ over x, together with the terms on the axis. Then F⁺(z) = Σ_n∫G_nf_ndρ, and the square of the dual norm is the sum over n of the squares of one-dimensional dual norms.

**Lemma 2.** Let n ≥ 1, and let W, H be functions on ρ > 0 with W″ − n²W = G_n + H. Let φ solve −φ″ + n²φ = H/C₀, φ(0) = 0. Then for all f with f(0) = f′(0) = 0

 |∫G_nf dρ|² ≤ {(ην)^{−1}∫e^{2ρ}|W|²dρ + ∫H̄φdρ}·∫{ην e^{−2ρ}(f″−n²f)² + C₀(f′²+n²f²)}dρ.

For k = 0 the same holds with H = 0 and without the C₀-term. For n = 0 put P(ρ) = ∫_ρ^∞G_0. Then for every W

 |∫Pf′dρ|² ≤ {(ην)^{−1}∫e^{2ρ}|W|² + C₀^{−1}∫|P + W′|²}·∫{ην e^{−2ρ}f″² + C₀f′²}dρ.

*Proof.* ∫G_nf = ∫(W″−n²W)f − ∫Hf = ∫W(f″−n²f) − ∫Hf. There are no boundary terms at ρ = 0. The first integral is paired with the viscous part of the norm. For the second one, ∫Hf = C₀∫(φ′f′ + n²φf) ≤ (∫H̄φ)^{1/2}(C₀∫(f′²+n²f²))^{1/2}. The two parts of the norm are different, so the squares add. For n = 0: ∫Pf′ = ∫(P+W′)f′ + ∫Wf″. ∎

Every choice of W gives an upper bound. The best one is known up to small corrections: if e^{ρ} were constant, H = κ²r²W with κ² = C₀/(ην) would be optimal. So the program takes H = κ²r_e²W on every radial cell, with r_e the radius of its middle, solves the equation for W, and chooses the one free constant (the multiple of the decaying solution) such that the bound is smallest. For k = 0 this is the exact minimum.

**Lemma 3 (high modes).** Σ_{n>N}∫G_nf_ndρ is at most the norm of z times the square root of

 (2/π)∫min{r²/(ην)·Σ_{n>N}|G_n|²/(n²−1)², C₀^{−1}Σ_{n>N}|G_n|²/n²}dρ.

*Proof.* Put f = e^{ρ}g. Then e^{−ρ}(f″−n²f) = g″ + 2g′ − (n²−1)g, and since g = g′ = 0 at both ends the mixed terms with g′ integrate to zero. Hence ∫e^{−2ρ}(f″−n²f)² ≥ (n²−1)²∫e^{−2ρ}f². On the radii where the first entry is smaller use this, on the others ∫(f′²+n²f²) ≥ n²∫f². The two sets of radii use different parts of the norm. ∎

The sums over n > N need no modes at all. If ∂_θ²𝓡 = g/Θ_x with the right boundary values, then Σ_{n≥1}|G_n|²/n⁴ = (π/2)∫|𝓡|²dθ, and the first N terms are subtracted.

**Outside of r = R_k.** Harmonic k of the flow ends there, and the residual consists of products f_k = Σ_lu_lω_{k−l}. They act by ∫∫(Pζ_ρ + Sζ_θ)dρdθ with P = r^{−2}[ΔΨ Ψ_θ]_k, S = −r^{−2}[ΔΨ Ψ_ρ]_k (Δ = ∂_ρ²+∂_θ² here). These have been computed by the second program from the stream functions, and go into the loads as G_n = S_n − P_n′. The term on the circle r = R_k cancels, because vorticity k and its first derivative vanish there (checked: below 3·10⁻¹³). Far out, where the products are tiny, 2C₀^{−1/2}‖f_k‖₂ is used, and also for the harmonics 18 to 34.

## 3. The result for the flow
1,000 angular modes (1,500 for harmonic 1). All numbers in units of 10⁻⁸.

| harmonic | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9–17 | 18–34 | **all** |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| first bound (914) | 3.42 | 12.0 | 7.40 | 7.49 | 7.69 | 6.42 | 5.06 | 3.40 | 1.91 | 2.27 | 1.18 | **20.4** |
| second bound | 0.044 | 6.60 | 6.87 | 6.77 | 6.53 | 5.58 | 4.31 | 2.78 | 1.58 | 0.91 | 1.18 | **15.5** |

- For the harmonics 2 to 8 the first bound is 8 to 22 per cent larger. That is what its two integrations cost.
- Harmonic 1: the first bound adds the term on the circle, the products outside and the bound for the interpolation error with the triangle inequality. Here the first two are paired together with the rest.
- Harmonic 0: the first bound is almost entirely due to its lower order term S₂, which was estimated crudely.
- The products beyond R_k, computed by the second program, agree with those of 914 in all digits that are printed there.

*The interpolation error* is not included here. In 914 it is bounded by majorants and costs up to 2.5·10⁻⁸ in harmonic 1. The part of g that has degree 14 or 15 in one of the variables on the cells has the norm 4·10⁻¹⁶. So in truth it does not matter.

## 4. The result for the 35 solutions
1,000 angular modes. The weights β_i^{1/2} are included, and the squares of all 35 solutions are added. All numbers in units of 10⁻³.

| harmonic | 0 | 1 | 2 | 3 | 4 | 5 | 6–11 | ≥ 12 | r > R_e | **R** |
|---|---|---|---|---|---|---|---|---|---|---|
| first bound (915) | 109 | 27 | 8.5 | 19 | 2.9 | 64 | 10 | 1.3 | 5.6 | **137** |
| second bound | 13.7 | 1.93 | 0.86 | 0.49 | 0.35 | 1.11 | 0.36 | (1.3) | (5.6) | **19.6** |
| lower bound from test fields (919) | 8.4 | 1.8 | 0.8 | 0.3 | 0.2 | 1.1 | 0.3 | | | |

The numbers in brackets are the first bounds. They have not been computed again. The squares of the columns up to 12 add, and the region r > R_e is added with the triangle inequality. In both rows the terms on the circle r = 719.9 are not included; they are at most 1.1·10⁻⁵ (922 §1 (6)).

The first and the second upper bound start from the same values g. The lower bounds come from another program and from the weak form. They lie below the second bounds for every harmonic, and for the harmonics 1, 2 and 5 they reach more than 90 per cent of them.

**Why the first bound was so far off.** The residuals of the x_i are mostly long smooth waves; they come from the last steps of an iteration (915 §2). For a wave with n periods around the circle of radius r the norm of the test field is dominated by C₀‖z‖² if n < κr, κ = 0.41. 913 uses only ην‖∇z‖² for its main part. This loses a factor κr/n. For the residual of the flow, with n between 100 and 300 and r between 10 and 40, nothing is lost. For the solutions the factor is 10 to 80.

## 5. Checks
1. *Functionals with a known norm* (`test_full.py`). For Z* that vanishes near the cylinder the functional ζ ↦ ⟨z*,z⟩ has the density ηνΔ²Z* − C₀ΔZ*, and its norm is ‖z*‖. Seven such functionals, for k = 0, 1, 2, 3 and 5 with waves of different lengths between r = 6 and 300, went through the whole chain on the real mesh. The largest relative error is 2·10⁻⁹. The radial problems alone: 10⁻⁸ or better (`test_radial.py`).
2. *The weak form* (`check_weak.py`). For test fields B(ln r) sin nθ or cos nθ the pairing was computed twice: from the loads G_n, and from the original weak form with values of the stream functions only, in extended precision. For the harmonics 1 to 7 and n between 50 and 131 the two agree to between 3·10⁻⁷ and 10⁻⁵. In several of these cases the terms on the axis are as large as the result or much larger. So the signs and factors of these terms are right.
3. *The number of modes.* With 300 instead of 1,000 modes the bounds of the harmonics 2 to 5 change by less than 5 per cent and that of harmonic 0 by 13 per cent, always upwards. Harmonic 1 needs more modes than κR_1 = 1,060.

## 6. A correction to 919
919 §6 has a table with lower bounds from test fields. For harmonic 0 of the flow it says 1.9·10⁻⁸. That cannot be right, since the norm is 4.4·10⁻¹⁰. The residual of harmonic 0 is so small that the test program, which works in double precision, sees its own rounding errors. This is how one can tell (`lower0.py`):

| test fields in | radial cells | "lower bound" |
|---|---|---|
| r < 150 | 180 | 5.1·10⁻¹⁰ |
| r < 150 | 407 | 2.3·10⁻⁹ |
| r < 2,700 | 232 | 7.9·10⁻¹⁰ |
| r < 2,700 | 1,053 (919) | 1.9·10⁻⁸ |

A true lower bound converges if the mesh is refined. This one grows like 1/h² (4.5 times for 2.3 times more cells, 24 times for 4.5 times more). That is how rounding errors behave in second derivatives. The other lower bounds in the table are all below the numbers of §3 and §4.

## 7. What this means for the proof
- *For the proof nothing changes.* The first bounds are confirmed, for every harmonic of the flow and for every one of the 35 solutions. They stay the numbers of the proof, because they contain all errors of interpolation and rounding.
- *The margin is larger than it looks.* With the second bounds, 1.55·10⁻⁷ and 0.0196, the constant b would go from 8.8·10⁵ to 6.8·10⁵ and 4b‖F(ū)‖ from 0.716 to 0.42. So the last inequality would survive an error of a factor of two in any single constant.
- *All large computations have now been done twice.* What the two programs for the residuals share is the values of g at the Gauss nodes. These were compared with a second program at single points (919 §7).

## Files
`scripts/a921/`: `modal.py` (one-dimensional problems, loads), `upper.py` (one harmonic), `outside.py` (products outside), `flow_bound.py` (the flow), `test_radial.py`, `test_full.py`, `check_weak.py`, `lower0.py` (checks), `against_first/` (the only scripts that run the first program: `dump_orbit.py` writes the values of g for the flow, `solutions.py` runs stage 1 of `rigc.py` for the solutions and then the second bound in the same process), `run/` (logs).
