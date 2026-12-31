# 923 — The complete paper, and the last places without guaranteed bounds

**Status.** The paper `paper/strouhal.pdf` has been written again from the beginning. It now contains the full proofs of all inequalities, also of those that are proved with a computer (Sections 10 to 14; before, these sections were summaries). The list of computations without bounds for the rounding errors is empty. While the proofs were written out, a few small gaps were found and closed (§3). No constant of the last inequality changes: **‖F(ū)‖ ≤ 2.04·10⁻⁷, b ≤ 8.77·10⁵, 4b‖F(ū)‖ ≤ 0.716 < 1.**

As before, nobody else has checked the lemmas or the programs.

## 1. The five places that had no guaranteed bounds
Section 14 of the first version of the paper listed five auxiliary computations without bounds for the rounding errors. All of them have been done again, in ball arithmetic or with explicit error bounds.

| what | before | now (`scripts/a923/`) | result |
|---|---|---|---|
| the explicit wake for all r ≥ R₂ and all r ≥ R_∞ | `maj17.py`, `farwake22.py`, `tail17.py` | `wakearb.py`, `r2.py`, `rinf.py`, `explicit_far.py`, `farres.py` | all constants of (6.1) and of Lemmas 12.7, 12.8, 13.4 confirmed. The program `far9.py` is replaced by `farres.py`: residual for r > R⁽⁰⁾ at most 3.5·10⁻¹³ |
| a polynomial between Gauss nodes | linear programmes | `nodes.py` | the numbers K(d,n) with proof; all numbers that the programs use are larger |
| ‖∇X_s‖ for r > 12,441 | `dya17.py` | `gradX.py` | 4.748 (the paper uses 5) |
| the tiny jumps of the vorticity | `axis22.py`, `check_explicit.py` | `axis.py`, `axisL.py`, `usharp.py` | the field U♯ costs at most 2.85·10⁻⁴‖z‖_+² |
| the first harmonic of the flow | sampling | `first.py` | L² norm at least 0.405 |

The estimate for the two versions of the far wake (919 §8) had used maxima over sample points. `twoflows923.py` bounds the maxima between the points as well: 4.11·10⁻⁴‖z‖_+². Together with the dipole tails (1.55·10⁻³, `osctail.py`) the losses in (A) are 2.3·10⁻³. The proof allows 3·10⁻³.

`store_wake.py` writes the explicit wake to a file (`data/re50/final/explicit_wake.npz`). Before, it was computed again in every run, and its last digits depended on the linear algebra library. Now the flow is a definite function.

## 2. The paper
- The layout is that of an article of the AMS (`amsart`, 11 pt).
- Sections 1–9: the theorem, the inequalities that are proved with a computer, and the deduction of the theorem from them. Sections 10–14: the proofs of the inequalities. Section 15: the programs and the checks.
- All numbers have been compared with the output of the programs. The formulas of Sections 7 to 9 have been evaluated once more as they are printed (`a922/last_arb.py`).

## 3. What was found while the proofs were written out
**(1) Terms on the circles r = R⁽ᵏ⁾, k ≤ 3 (914 §2 and Lemma 1).** There the splines are joined to explicit formulas. The stream function and its first derivatives are made continuous by a correction outside, but the vorticity keeps a tiny jump. The integration by parts in 914 leaves terms on the circle from this jump. They had been forgotten. In addition the correction outside is estimated in the velocity form div(U⊗w′ + w′⊗U), while the residual is computed in the vorticity form, and the two differ by integrals over the circle. This is now Lemma 10.5 of the paper. `join0.py` (k = 0) and `joink.py` (k = 1, 2, 3) evaluate the jumps in ball arithmetic. They add 1.7·10⁻⁹ to harmonic 0 and less than 10⁻¹¹ to the others. The correction itself costs 3.3·10⁻¹⁰ and not 9.8·10⁻¹⁰, a number that was mostly rounding noise. `total923.py` adds everything up: **‖F(ū)‖ ≤ 2.038·10⁻⁷**, so 2.04·10⁻⁷ stays.

**(2) The same for the 35 solutions (915).** The tails of their harmonics 1 to 5 are joined in the same way (`joinx.py`): 6·10⁻⁷ in R.

**(3) The solutions beyond r = 3.366·10¹⁰.** There x_i is a_iT₀. Until now T₀ was a spline out to 2·10¹¹, and the end of this spline cost 0.0056 in R. Now x_i is *defined* as a_iT₀ with the explicit formula for r > R_e = 3.366·10¹⁰. The price is the join at R_e (`join0.py` with the data of T₀): 6.5·10⁻⁴. With this **R ≤ 0.1324**, and 0.1327 after the weights are divided by 0.997. The proof keeps the weaker number 0.1374.

**(4) Products that were left out (915 §5).** For r > 719.87 the products of the tails of the harmonics 3 to 5 with the vorticity of the wake are not in the computation. The estimate had been made by hand with asymptotic formulas. `wakeprod.py` gives a guaranteed bound from the tables of the flow: 5·10⁻⁶ in R.

**(5) A factor 2^{1/2} (917, Lemma 10; paper, Lemma 7.2).** In the force F₁ of the box two L² norms are added, and the supremum of the sum of the two functions was used. The sum of the norms can be larger by a factor 2^{1/2}. So the last term is 2^{3/2}o₂j₂ and not 2o₂j₂. The bound N of the quadratic term goes from 6.514·10⁵ to 6.516·10⁵, and 6.52·10⁵ stays.

**(6) Smaller things.** R⁽⁰⁾ is 199,297 (the knot 199,296.80 of the mesh) and not 201,300. In the strain term for r > R_∞ the constant 1.75b² in one estimate has to be 3.25b²; the result ≤ 0.0122b² + 0.0252ab + 0.0136a² contains the right one. The wake is |y| ≤ 3.21x^{1/2}. The Strouhal number is 0.121964 with an error of at most 10⁻⁶.

## 4. The numbers of Sections 10 and 11
Residual of the flow, in 10⁻⁸ (`run/total.log`):

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6–8 | 9–11 | 12–14 | 15–17 | 18–34 | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| | 3.529 | 12.011 | 7.401 | 7.492 | 7.688 | 6.417 | 6.392 | 1.298 | 0.368 | 1.830 | 1.182 | **20.38** |

Residuals of the 35 solutions with their weights, in 10⁻³, for r < R_e:

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6–11 | ≥ 12 | all |
|---|---|---|---|---|---|---|---|---|---|
| | 109.4 | 27.0 | 8.5 | 19.2 | 3.0 | 63.8 | 9.8 | 1.3 | **131.6** |

To this 0.65 is added for r > R_e and less than 0.02 for the small terms.

## 5. What is still open
Nothing in the chain of the proof that I know of. Another person should read the paper and run or rewrite the programs.

## 6. The repository (31 December)
All files of the working folders were compared with the repository by their checksums. The following had been missing and is there now.

- Two pieces of the definitions: the localised part of the steady wake for r < 199,297 as a spline (`data/re50/final/i_wake0.npz`, part of the flow), and the same for T₀ (`tan28_absorbed_104.npz.xz`, part of the solutions).
- The compiler options of the C programs (`scripts/build.sh`). They were found again by comparing the machine code of newly compiled libraries with the libraries that the proof had used. No kernel of the proof uses `-ffast-math`.
- The states of the eliminations after every stage, the norms of the solutions on the radial ranges, and 1,168 small files (run scripts, logs, notes, tests).

[`REPRODUCE.md`](REPRODUCE.md) says how to set everything up, how to repeat the short programs with one command (`check_all.py`), and how to run the large ones (`reproduce.sh`).

**Test with a fresh copy.** The repository was cloned from GitHub, and the programs were run with nothing else on the disk.

| repeated from the fresh copy | result |
|---|---|
| the 26 programs of `check_all.py --long` | same output as the stored logs |
| residual of the flow, all harmonics (Proposition 4.1) | same table |
| one of the 35 solutions, x₂₈ | same bounds up to 10⁻¹⁴ |
| last step of (A) and of the six quadratic forms, from the stored states | same output |
| the form `xy` from the beginning | positive; the states after the stages 1 to 4 are identical, after stage 5 they agree up to 2·10⁻⁹ of the largest entry |

Not repeated from the fresh copy: the other 34 solutions, the cells of (A), the other five forms from the beginning, the bounds of the flow on the cells, the functionals, and the second programs.

**One difference was found.** `rig9.py` printed 2.90·10⁻⁸ for harmonic 0 of the flow. The stored log and the paper have 3.33·10⁻⁸. After the run for the flow the program had been improved for the solutions (Section 11 of the paper, the part c cos θ), and the improvement was then also used for the flow. Both numbers are upper bounds. The program now uses for the flow the method of Section 10 again, and the stored log comes out.

## Files
`scripts/a923/`: the programs named above, `geo923.py` (the angular map in ball arithmetic), `circles.py` (the size of the jumps in extended precision), `run/` (output). The programs expect the unpacked data of `data/re50/` (see the guides there); the first lines of each program give its arguments.
