# 918 — The proof for Re = 50 at a glance

This page says what is proved, which document contains which step, and which computation supplies which number. **The whole proof is written out in [`paper/strouhal.pdf`](paper/strouhal.pdf)**, with full proofs of every lemma; the documents contain the history and the checks. It replaces the ledger of the older attempt at Re = 65 (documents 00–905), which was not finished.

## 1. The theorem
Units: the cylinder is |x| ≤ 1, the stream at infinity is e₁. Re = 50 means ν = 0.04 (Re is formed with the diameter).

**Theorem.** There are a number Ω with |Ω − 0.38316| < 10⁻⁵ and a velocity field u that solve the Navier–Stokes equations

 ∂_tu + u·∇u − νΔu + ∇p = 0, div u = 0 for |x| > 1, u = 0 for |x| = 1, u → e₁ for |x| → ∞,

such that u has the period 2π/Ω in time and **does depend on time**. It has the symmetry of the vortex street: a shift by half a period is the reflection at the axis y = 0.

**Status, 30 December 2026.** Every step of the table in §3 is done, and all numbers in it are upper bounds. So this is a complete proof as far as I can tell. But nobody else has checked it yet, neither the lemmas nor the programs. Until that has happened it should be treated as a draft.

## 2. The idea in five lines
- ū is an explicit flow: 17 harmonics in time, each a spline, with explicit formulas far from the cylinder. It satisfies the equations up to a residual F(ū) that is very small in the right norm.
- The linearised operator L has a right inverse G. It is built from one inequality for the adjoint operator, condition (A), and from 35 computed solutions x_i of L x_i ≈ e_i.
- (A) says that a quadratic form with 35 squares added is positive. The form is local. So it is bounded from below cell by cell, and only a finite matrix remains.
- The equation for the correction w = u − ū becomes a fixed point problem for the force f = Lw.
- It has a solution if 4b‖F(ū)‖ < 1, where b bounds the quadratic term.

## 3. The steps

| step | statement | where | computed by |
|---|---|---|---|
| 1 | right inverse from (A), (B), (C) | 908, Theorem D″ | by hand |
| 2 | fixed point | 908, Theorem C; 912 §8 (only a self-map is needed) | by hand |
| 3 | the multiplier J and the form of (A) | 909 §§2–4, 7 | by hand |
| 4 | **(A) holds** with 35 functionals | 916; second program: 919 | `cell3.py`, `osc8.py`, `mode8.py`; `cells2nd.py`, `count2.py` |
| 5 | the flow ū, explicit wake | 910, 912 §9, 914 §2 | `orb9.py` |
| 6 | **‖F(ū)‖ ≤ 2.04·10⁻⁷** | 913, 914, 923 §3 | `rig9.py`, `farres.py`, `join0.py`, `joink.py`, `total923.py` |
| 7 | (B), (C): the 35 solutions, **R ≤ 0.1327** (the proof uses 0.1374) | 915, 922 §1, 923 §3 | `cert9.py`, `rigc.py`, `join0.py`, `joinx.py` |
| 8 | five quadratic forms, one per group of constants | 917 §4; second program: 920 | `cellm.py`; `above1.py`, `aboveV.py` |
| 9 | norms of the explicit part | 917 §3 | `xn17.py`, `modes17.py` |
| 10 | **b ≤ 8.77·10⁵**, so 4b‖F(ū)‖ ≤ 0.716 < 1 | 917 §§5–8, repaired in 922; paper, Sections 5–9 | `last.py`, `last_arb.py` |

## 4. Why the solution depends on time
The oscillating part of ū has ‖ū − (time mean)‖₂ = 3.9 (mean square over a period, whole exterior). The correction w = u − ū satisfies ‖w̃‖₂ ≤ 1.8·10⁻⁴. So u is not steady.

## 5. What has been checked twice
- **Condition (A)** as a whole, by a second program that shares no code with the first one (919). It works from both sides: smooth test fields put into the definition, and a bound for all fields with other cells. Both give 34 negative directions, and none with the 35 functionals. The comparison is sharper than a count: the 35 × 35 matrices that remain are ordered as they must be.
- **The five forms behind b** and the form of Lemma 14 of 917, by a second program (920), again from both sides. All are positive, most of them with a factor of about two to spare. This check found a wrong factor in the evaluation of b. The margin of the last inequality went from 27 to 25 per cent. After the repairs of 922 it is 28 per cent.
- **The two residuals, from above** (steps 6 and 7), by a second program with a different method (921). It confirms both bounds and finds smaller ones: ‖F(ū)‖ ≤ 1.55·10⁻⁷ and R ≤ 0.0196. With these numbers 4b‖F(ū)‖ would be 0.42. The proof uses the first bounds, because only they contain all errors.
- The residuals of ū and of the x_i at 2,360 single points, by a program that uses only values of the stream functions (919 §7): 4 to 11 digits.
- Their dual norms, from below by test fields of the second program (919 §6). This check found a gap: the harmonics 12 to 17 of the residuals of the x_i had been left out for small r. They have been added, and the bound R ≤ 0.1371 did not change.
- The form of (A): the pointwise formula against the definition by spectral differentiation (`identity909.py`), 15 digits.
- The cells: against exact values of the form for smooth fields, one to two per cent apart, always on the right side.
- The residual of ū: guaranteed upper bound against lower bounds from test fields, 14 to 29 per cent apart (913 §4), and against the discrete equations of the solver (914 §6).
- The residual of the x_i: against a polarisation of the kernel for ū, and against the identity Lx = ∂_τF(ū) for x = ∂_τū (915 §3).
- The norms of the explicit part: two programs that share no code (`xn17.py`, `xf17.py`) agree in 13 digits for the final solutions.
- The part of Lemma 2 of 915 against the exact dual norm on the corresponding test fields: 1.73·10⁻³ and 1.67·10⁻³.

## 6. What a referee should know
- Everything numerical is done with floating-point numbers and explicit bounds for the rounding errors, not with interval arithmetic throughout. The bounds assume the IEEE standard. Ball arithmetic (`flint`) is used for the tables of the geometry, for the explicit wake, for the jumps of the vorticity and for the last inequality.
- The few auxiliary computations that had no bounds for the rounding errors have been replaced (923 §1). None is left.
- The second programs have no error bounds. They confirm 914, 915, 916 and 917 §4 but do not replace them. The lemma about the cells (909 §4) and the estimate for r > 10⁹ (909 §7) are used by both programs.
- The second estimate of the residuals from above (921) starts from the values of the residual at the Gauss nodes that the first program computes. These values were compared with a second program at single points only.
- Two versions of the flow are used, which differ by about 10⁻¹⁴ far out. ū is the flow of 914. 919 §8 and 923 §1 show that the difference does not change any stated bound.
- The last inequality is evaluated twice, in double precision (`last.py`) and in ball arithmetic from the text of the paper (`last_arb.py`). Its margin is 28 per cent. (`close18.py` is the first version, with the old form of two lemmas.)
- The lemmas have been derived a second time (922). Seven gaps in 917 and 909 were found and repaired, all of them small. When the paper was written out in full, a few more were found and repaired (923 §3), again without a change of the constants. But the second derivation was made with the same AI system as the first.
- The programs have not been checked by a second person.
