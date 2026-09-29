# 92 — A-priori rounding bounds for the double-double defect evaluation

Answers REFEREE "82" §3.4 items (i)–(vi): dd_mul variant, dd_recip/dd_const, twiddles, Ozaki exactness, rounded Gauss nodes, test fields. Helper: `scripts/gal/dd_bounds.py`. Log: `cert/dd_bounds.log` (`python3 dd_bounds.py all`, 130 s; the v22 rerun adds all three nodepert rows, the `runtime` section and the `tables` section).

**v22 update (B12 part 1).** The fixes of §7 items 1, 2, 3 and 5 are now implemented: `dd_tables.py` (new), `defect_dd.py` (rewritten) and `dd_bounds.runtime_bound`. Tests: `scripts/gal/tests/test_defect_dd.py`, 21/21 passed, `cert/test_defect_dd.log`. The new material is §9 (implementation), §10 (run-time bound) and §11 (sync). The consolidated status table and the v22 self-referee are at the end (§12, §13). The v21 text below is kept, with in-place corrections marked [v22].

Notation: u = 2⁻⁵³, u² = 2⁻¹⁰⁶ ≈ 1.23e-32. Production: K = 25, M = 600, n = 200, n_q ≈ 520; product grids 128×2048 (G2) and 256×4096 (tail, 82 §3.6). All bound evaluations are done in arb (`.upper()`).

## 0. Headline

1. **The arithmetic bounds are all closed.** This covers every dd op, twiddles, reciprocals and constants, the FFT convolution and the Ozaki GEMMs. Combined, they give |R̂_dd − R^{Gauss}| ≤ **1.8e-22** at the calibrated production T_R, and 2.0e-19 at a pessimistic T_R = 1e10. The margin is ≥ ×5e2 against ρ_stop = 1e-16.
2. **NEW BLOCKER: float64 Gauss nodes and weights are not admissible.** This is the answer to referee item (v).
   - `numpy.polynomial.legendre.leggauss` weights carry relative errors of **3.5e-14 to 3e-13** (p = 6–12, i.e. 300–2700 u). The mapped nodes are off by 1.6–1.9 u.
   - Measured first-order effect on R: **40–230 · u · T_R**, growing with size.
   - At production that is ≈ **4e-8 to 2e-7**, which is 9 orders above ρ_stop. It is a floor that no dd refinement removes, because the refinement converges to the zero of the *perturbed* rule.
   - This hits gal_core's float64 Galerkin rows too: at production they sit at the ~1e-9 Newton floor, as residuals of the wrong quadrature rule.
   - **Fix (required):** build nodes, weights, W_q = 2π w_q r_q, all r-power tables and the basis/test-field tables in arb, round them to dd, and carry them as dd inputs (§4).
3. **Item (vi) has the same answer:** float64 test-field tables contribute ~p·u·T_R. They must be arb→dd tables (§5).
4. **Side finding for G10's sync.** `DDResidual.residual` forms `kk = 1j*Omega*kvec` in float64, from Ω_hi only. That is an error of ≈ u·|kΩ|·|u| + |Ω_lo·k·u|, i.e. u·T_R-level, and it must become `dd_mul(k, Ω_h, Ω_l)` (exact for |k| ≤ 2²⁶). Likewise `W = twopi ⊗ fl(wq*r)` is a float64 product and falls under the fix in item 2.

## 1. Status table

| # | source | result | status |
|---|---|---|---|
| (i) | dd_add = JMP Alg. 6 (AccurateDWPlusDW) | ≤ 3u²/(1−4u) relative; measured 1.43u² | PROVED (literature) + test |
| (i) | dd_mul = JMP Alg. 10 (DWTimesDW1, Dekker TwoProd is an EFT, no FMA needed) | ≤ 7u² relative (the constant 82 quotes); measured 3.07u² | PROVED (literature; constant to re-verify against the paper, §8 R1) + test |
| (i) | complex dd mult (4 mul + 2 add) | modulus ≤ √2(7 + 3)u²·\|x\|\|y\| = 14.14u²; measured 3.49u² | PROVED (Lemma P) + test |
| (ii) | dd_recip, float input r ∈ [1,100] | ≤ 2u²(1+2u)/(1−2u) relative; measured 0.49u² | PROVED (Lemma R) + test |
| (ii) | dd_const (ν = 2/65, 2π, twiddles) | ≤ u²(1+2⁻³⁰) relative, canonical double-word; mpmath `float()` is RN (context rounding 'n', asserted) | PROVED (Lemma C) + test |
| (iii) | twiddles N ≤ 4096 | ε_tw ≤ u²(1+2⁻³⁰) in modulus (measured max 0.34u²), canonical | PROVED (Lemma T) + arb check |
| (iii) | FFT propagation | ‖ŷ − y‖₂ ≤ ((1+η)^t − 1)√N‖x‖₂ with η = 18.56u²; E_N = 334u² (N = 2¹⁸) and 371u² (N = 2²⁰) | PROVED (Lemma F); the bound is 100× above measured |
| (iii) | truncated product via FFT | conv_bound (Lemma F′); ≥ 4000× above measured at 16×32 | PROVED + test |
| (iv) | Ozaki GEMM exactness | exact **if** 2ρ + ⌈log₂ n⌉ ≤ 53 (real GEMMs; sufficient, and sharp in the worst case) [v22 wording]: ρ ≤ 22 at n = 200, ρ ≤ 21 at n = 520 and 1040; ρ+1 fails on the worst-case data (int64 oracle) | PROVED (Lemma O) + test |
| (iv) | Ozaki dd×dd assembly | 6×5 slices (ρ = 22), measured err/bound 0.26, relative bound 6e-29 | PROVED + test |
| (v) | float64 Gauss nodes/weights | **inadmissible**: ΔR ≈ 40–230 u T_R | DISPROVED as-is; fix = dd rule (Lemma Q) |
| (v) | dd-rounded arb Gauss rule | nodes ≤ 0.49u² relative (measured); perturbation ≤ u²(2 + D²·max_e r/h_e)·T_R | PROVED (Lemma Q); run-time evaluation OPEN |
| (vi) | test fields | float64 tables inadmissible (~p u T_R); arb→dd tables enter as depth-1 inputs of γ_L | PROVED in form; implementation OPEN (G10) |
| — | combined bound (§6) | 1.8e-22 (T_R = 9e6) / 2.0e-19 (T_R = 1e10) | PROVED formula; T_R at production is **calibrated, not computed**: OPEN (§6.3) |

## 2. Primitives (items i, ii)

**Lemma P.** `defect_dd.dd_add` is JMP Alg. 6: TwoSum(hi), TwoSum(lo), c = e + t, Fast2Sum, w = f + w, Fast2Sum. `dd_mul` is JMP Alg. 10: TwoProd(hi), then cl3 = cl1 + (xh·yl + xl·yh), then Fast2Sum. The reading is line by line. TwoProd uses the Veltkamp split with 2²⁷+1, which is error-free for all |a| < 2⁹⁹⁶ (no overflow). The relative bounds are 3u²/(1−4u) and 7u² for canonical inputs, which requires xh = RN(xh + xl).

- **Canonicity** holds for every dd the pipeline produces (Fast2Sum outputs, CD.of with lo = 0, and dd_const per Lemma C).
- **Complex product.** Re = RN_dd(a′ − b′), where a′ = x_r y_r(1+δ₁) and b′ = x_i y_i(1+δ₂) with |δ| ≤ 7u². So |Re err| ≤ 7u²Σ + 3u²(1+7u²)Σ with Σ = |x_r||y_r| + |x_i||y_i| ≤ |x||y|. The same holds for Im, and in modulus the error is ≤ √2·10u²·|x||y|.
- **Complex add** is ≤ 3u²/(1−4u)·|x+y| in modulus.
- **Underflow precondition:** no lo part may go subnormal. The fix of §4 removes the only candidate (r^{±600} lives in the arb moments, not in dd).

**Lemma R (dd_recip, float r > 0).** Let q = RN(1/r) = (1+ε)/r with |ε| ≤ u. TwoProd gives rq = p + e exactly. Since p ∈ [1−u, 1+u], 1 − p is exact (Sterbenz). Then fl(fl(1−p) − e) = (1 − rq)(1+θ₁), and dividing by r gives lo = δ(1+θ₁)(1+θ₂) with δ = (1 − rq)/r and |δ| ≤ u/r. Fast2Sum(q, lo) is exact (|lo| ≤ |q|). Hence |q + lo − 1/r| ≤ γ₂·u/r and the relative error is ≤ 2u²/(1−2u). Measured: 0.49u² on 2.2e4 samples, including r = 1 + ku and r near 100.

**Lemma C (dd_const).** x_mp is a 140-bit RN of x, so its error is ≤ 2⁻¹⁴⁰|x|. h = RN(x_mp). x_mp − h is exact at 140 bits because it needs ≤ 88 bits. l = RN(x_mp − h). The total is ≤ u·|x_mp − h| + 2⁻¹⁴⁰|x| ≤ u²|x|(1 + 2⁻³⁴), and the result is canonical because h = RN(x_mp) = RN(h + l). This requires mpmath rounding 'n'; `float(mpf)` uses the context rounding, which is asserted.

**Lemma T (twiddles).** Each component of w_j = e^{−2πij/N} is dd_const of a 140-bit `cospi/sinpi` value, so the error is ≤ u²(1+2⁻³⁴)·|component| and the modulus error is ≤ u²(1+2⁻³⁴). j = 0 and N/4 are exact. Checked in arb (200 bits) for every N ≤ 4096: max 0.34u², all canonical. In Lemma F I use ε_tw = √2u², which is conservative.

## 3. FFT propagation (item iii)

**Lemma F.** `fft_dd` is a radix-2 DIF with t = log₂N stages; bit reversal and the 2⁻ᵗ scaling are exact. One stage maps (a, b) ↦ (a+b, (a−b)w), which is √2 × unitary. The computed stage satisfies

  |fl(a+b) − (a+b)| ≤ 3u²|a+b|,
  |fl((a−b)ŵ) − (a−b)w| ≤ |a−b|·[3u²|ŵ| + ε_tw + 14.14u²|ŵ|(1+3u²)].

So each stage has relative 2-norm error ≤ η := 3u² + (1+3u²)(ε_tw + 14.14u²(1+ε_tw)) = 18.56u². The standard composition (Higham, *ASNA* 2nd ed. Thm 24.2) gives ‖ŷ − y‖₂ ≤ ((1+η)^t − 1)·√N‖x‖₂ =: E_N√N‖x‖₂.

- The 2-D transform is two 1-D passes, so t = log₂(N_t N_m). E_N = 4.12e-30 at 2¹⁸ and 4.57e-30 at 2²⁰.
- Test: dd FFT vs arb DFT at N = 64 and 256, measured/bound = 0.01.

**Lemma F′ (alias-free truncated product).** Let a, b be the coefficient arrays at one radial point, with ‖·‖₁ and ‖·‖₂ norms a₁, a₂, b₁, b₂, and N = N_t N_m. Then

- ‖Â − A‖₂ ≤ E√N a₂ and ‖Â‖_∞ ≤ a₁ + E√N a₂ (and likewise for B);
- ‖P̂ − P‖₂ ≤ dA·‖B̂‖_∞ + a₁·dB + 14.14u²‖Â‖_∞(√N b₂ + dB);
- ‖ĉ − c‖_∞ ≤ ‖ĉ − c‖₂ ≤ N⁻¹[E√N(√N a₁b₂ + ‖P̂−P‖₂) + √N‖P̂−P‖₂].

Zero-padding and truncation add no error. This is `conv_bound`. Test at K = 3, M = 9 (grid 16×32) against arb direct convolution: the bound holds with ratio < 1e-3.

## 4. Quadrature nodes and weights (item v)

### Float64 rule: inadmissible (measured)

82 treats gal_core's float64 (r̂_q, ŵ_q) as "exact by fiat". That makes the quadrature a perturbed rule, and the perturbation is **first order in u**:

- numpy `leggauss` weights at n = 18–30 have relative error 8.4e-14, 6.4e-14, 3.5e-14 and 3.0e-13 against arb `legendre_p_root`. Its nodes are off by ≤ 8e-17.
- The affine map adds up to 1.9u on r̂.
- The effect on R is first-order: ΔR = 2π Σ_q[(Ŵ_q − W_q)H(x_q) + W_q H′(x_q)(x̂_q − x_q)], with H′ from a central difference (a size estimate, not a bound). Measured on random states:

| size | max\|ΔR\| | weights / nodes part | T_R | ΔR/(u T_R) |
|---|---|---|---|---|
| K=2 M=12 E=8 p=8 | 4.5e-12 | 4.8e-12 / 3.7e-13 | 1.1e3 | 37 |
| K=2 M=24 E=12 p=10 | 2.1e-10 | 9.1e-11 / 2.3e-10 | 4.8e4 | 40 |
| K=3 M=32 E=16 p=12 | 5.9e-9 | 4.5e-9 / 2.0e-9 | 2.3e5 | 232 |

[v22] All three rows are now in `cert/dd_bounds.log` (ratios 37.25, 39.71 and 232.36; the v21 log had only the first). At production (T_R ≈ 9e6, calibrated in §6.3) this gives 4e-8 to 2e-7. The consequence is **not** a precision issue: the Galerkin system being refined is the wrong one at relative 1e-13. The same applies to the float64 gal_jac blocks entering certinv (76-D).

### Lemma Q (dd rule)

**Setting.** The element endpoints a_e, b_e are the float64 mesh values; they define the mesh, so they are exact. For each element, compute in arb (200 bits):

- x_i and w_i (`arb.legendre_p_root`, weight=True);
- r_q = (a+b)/2 + (b−a)x_i/2;
- W_q = 2π·(b−a)/2·w_i·r_q;
- r_q^{−1}, r_q^{−2}, r_q^{−3} and the base-flow values f^{(d)}(r_q);
- φ_j^{(d)}(r_q), d ≤ 3, from the basis' float64 polynomial coefficients, which define the basis exactly. This includes the bubble (1−ξ²)³P̂_n.

**Rounding.** Round each quantity to dd with `to_dd` (RN hi, then RN lo). The result is within u²|·| + rad of the exact value; the radius is ≤ 1e-55, which is negligible.

**Error split.** R^{dd-rule} − R^{Gauss} splits into:

- (a) **the node shift.** |r̂_q − r_q| ≤ u²r_q (measured 0.49u²). The dd pipeline evaluates everything at the exact dd node value r̂_q, because the tables are those of r̂_q to u², so the shift acts through H. Its effect is ≤ Σ_q W_q u² r_q sup|H′|.
  - H is a polynomial of degree D ≤ 4p+11 times r^{−a}.
  - For the polynomial part, Markov's inequality on the element gives sup|H′| ≤ D²/h_e·sup|H|.
  - For the Laurent factor, its derivative on [a_e, b_e] is ≤ a/a_e ≤ a.
  - Result: (a) ≤ u²·(D² max_e r/h_e + a_max)·T_R^∞, where T_R^∞ is the sup-form of T_R, bounded by the element Bernstein-ellipse M_ρ of 82 §3.3.
- (b) **the weight rounding**, ≤ u²·T_R.

With D ≈ 50 and max r/h_e ≲ 500, the factor is ≲ 1.3e6·u² ≈ 1.6e-26 relative. That is 1.4e-19 at T_R = 9e6.

**Status.** The form is PROVED. Evaluating sup|H| per element at run time (or bounding it by ℓ¹ coefficient norms, as in 82 §3.3) is OPEN.

**[v22] Superseded by the implementation (§9): term (a) does not arise.** Every table the dd pipeline reads is the arb value **at the exact node r_q**, rounded once to dd. This covers the basis values, the r-powers, the base flow and the test fields. The rounded node r̂_q itself is never an input. So there is no node shift acting through H′. Each table entry is an input with relative error ≤ 1.5u² (measured ≤ 0.50u² on all tables), and it is booked as one op of depth 1 inside γ_L. The Markov factor D² max r/h_e drops out of the bound. That factor was the dominant 1.4e-19 term of §6.3. The Gauss-vs-continuum error itself is 82 §3.3 (ATAP 19.3), which now applies verbatim because the rule is Gauss to u².

## 5. Test fields (item vi)

- The dd pairing uses only the Stokes part of Ay (z, z′ from the tables P₀…P₃ and the r-powers). The pressure part a_j(r/R)^{|m|} + b_j r^{−|m|} goes through 82 §3.3's arb moments, with a_j and b_j solved **in arb** (gal_core's float64 2×2 solve for `pa, pb` must not be reused).
- With arb→dd tables, each table entry is an input with relative error ≤ u²(1+ε), and Ay costs 8 dd ops in its longest chain. Both are inside γ_L below.
- With float64 tables, P̂ has Horner error ≤ γ_{2p}Σ|c_i||ξ|^i, which is not relative to |entry|. That gives an O(p·u·T_R) contribution: **inadmissible**, same class as §4.

## 6. Combined a-priori bound

### 6.1 Ozaki exactness (Lemma O, item iv)

**Slicing.** Take a float matrix X and use a row-wise shared exponent: |X_{i·}| < 2^{e_i}. The Rump ExtractVector split uses σ_t = 1.5·2⁵²·2^{e_i − tρ}.

- Each slice S_t is 2^{e_i − tρ}·(an integer of absolute value ≤ 2^ρ).
- The remainder is exact (Rump–Ogita–Oishi 2008, Lemma 3.3). The requirement is |x| ≤ 2⁵¹ unit, which holds for ρ ≤ 51.
- dd matrices are split as hi and lo separately.

**Exactness.** For a real GEMM with contraction length n, every product is 2^{e_i+f_k−(s+t)ρ}·(an integer ≤ 2^{2ρ}). Every partial sum, in any order, blocking, or with FMA, is that unit times an integer ≤ n·2^{2ρ}. So all operations are exact **if** n·2^{2ρ} ≤ 2⁵³, i.e. **2ρ + ⌈log₂ n⌉ ≤ 53**. [v22, REFEREE v21-92] The condition is sufficient. It is necessary only in the worst case: the int64 oracle below exhibits data (all slices at 2^ρ − 1) for which ρ+1 is inexact. For particular data a larger ρ may happen to be exact, so the earlier "iff" was overstated.

**Admissible sizes:**

| contraction | n | ρ |
|---|---|---|
| fields | 200 | ≤ 22 |
| pairing (per component) | 520 | ≤ 21 |
| Fr/Ft stacked, or the tail n_q | 1040 | ≤ 21 |

**Conditions to assert at run time:**

- (1) complex contractions are done as 4 real GEMMs, not zgemm with 2n-term sums. If zgemm is used, n → 2n, which still gives ρ ≤ 21 at 520;
- (2) the BLAS is a classical O(n³) GEMM (no Strassen or Winograd, no TF32/bf16 paths); OpenBLAS and MKL CPU dgemm qualify;
- (3) no overflow: 2^{e_i+f_k} ≪ 2^{1000}.

Test: the int64 oracle passes at ρ and fails at ρ+1 in the worst case for all listed n.

**Truncation.** Slices are stopped at tρ > 112 bits below each row maximum. The dropped remainder is known exactly and bounded by ‖rem‖·|B| (a float upper GEMM with a (1+nu) factor). The slice products are summed in dd, contributing γ_{S_A S_B}^{add}·Σ|S||S|. Test on 12×200×9: error/bound 0.26, relative bound 6e-29.

### 6.2 The formula

Let T_R be the |·|-evaluated residual: every input replaced by its modulus, every op by its |·|-version, and conv by conv(|Z|,|U|). For every row (k, m, j):

  |R̂_dd − R^{Gauss}| ≤ γ_L·T_R + 2·max_q E_conv(q)·T_Ay·(1+γ_L) + 2·2⁻¹¹⁰·T_R + u²(2 + D² max_e r/h_e)·T_R^∞

with:

- γ_L = L·14.14u²/(1 − L·14.14u²), L = 64;
- T_Ay = 2π max_row Σ_q W_q(|Ar|+|At|);
- E_conv from Lemma F′.

The depth count L = 64 is: Ozaki dd-sum ≤ 15, derive 8, F assembly 6, W 1, pairing dd-sum ≤ 16, Ay 8, table inputs 1, and 9 slack. Using the complex constant for every op is conservative, since real adds cost only 3u².

Then |R^{Gauss} − R^{cont}| is 82 §3.3 (ATAP), and the pressure part is 82's moments.

### 6.3 Evaluation at production (`dd_bounds.py prod`)

Norm inputs: per-point a₁ = ‖Z‖₁ = 30, a₂ = 10, b₁ = ‖U‖₁ = 300, b₂ = 100. These are generous: the base U_θ is ≤ 1 and u_r, u_θ are O(1).

**T_R calibration (heuristic):** gal_core's float64 Newton floor ‖R‖ ≈ 1e-9 is ≥ u·T_R, so T_R ≲ 1e-9/u = 9.0e6.

| T_R | γ_L T_R | conv | Ozaki trunc | node/weight (dd rule) | **total** |
|---|---|---|---|---|---|
| 9.0e6 (calibrated) | 1.0e-22 | 8.3e-23 | 1.4e-26 | ≲ 1.4e-19 | **≲ 1.5e-19** |
| 1e10 (pessimistic) | 1.1e-19 | 9.3e-20 | 1.5e-23 | ≲ 1.6e-16 | **≲ 1.6e-16** |

- The arithmetic-only total is 1.8e-22 at T_R = 9e6. The node term's crude Markov factor dominates.
- At T_R = 1e10 the node term reaches ρ_stop. So **the run-time T_R, and sup|H′| per element (not Markov), are required** if T_R turns out large.
- Against the exterior slot 2.6e-12 and the 78-§8 targets (≥ 3.5e-12), the margin is ≥ 1e4 in every case.
- **OPEN: compute T_R at production.** Run a float64 |·|-pipeline with upward inflation (1+γ^{f64}_{L}), and bound the abs-conv by a float FFT plus Lemma F′ at unit u. About 1 float64 residual (45 s). The helper `sec_nodepert` computes T_R's pairing form at small sizes. The production version belongs with defect_dd, which is G10's to write.

## 7. Required changes (for G10 / defect_dd, not made here)

1. **Tables.** Gauss nodes and weights, W_q, r-power tables, base-flow values, P₀…P₃ and the Stokes-part test fields: arb → dd tables (Lemma Q), replacing `core.rq, core.wq, basis.eval, test_fields, dd_recip(r)`. dd_recip and `_rpow` then drop out.
2. **Frequency factor.** `kk = 1j*Omega*kvec` → dd_mul(k, Ω_h, Ω_l).
3. **Pressure harmonics.** Use arb a_j, b_j and moments (82 §3.3); do not reuse float `pa, pb`.
4. **Ozaki GEMMs.** Real GEMMs with ρ = 21 (22 for the j-contraction); assert the slice grid and the 2ρ + ⌈log₂n⌉ ≤ 53 condition at run time.
5. **Run-time T_R** and per-element sup|H′|, feeding `prod_bound`.
6. **gal_core/gal_jac (float64).** The weight error of 3e-13 relative also biases the float Galerkin matrix given to certinv (entrywise radius 76-D/Lrad). Book it, or use arb weights there too.

## 8. Self-referee

- **R1 (citation).** The C_MUL = 7 constant for JMP Alg. 10 is taken as quoted in 82; I could not re-read the paper offline. Literature after 2017 (Muller–Rideau's formalisation) is believed to give ≤ 5u², so 7 is conservative *if* the Alg. 10 identification is right. That identification was checked line by line. Measured: 3.07u². Minor risk.
- **R2.** Lemma F is a 2-norm bound, used as an ∞-norm bound. That is valid but loose (100–4000× measured), which is harmless.
- **R3 (circular calibration).** T_R = 1e-9/u uses the float Newton floor, and that floor is itself the float-rule residual. §6.3 is therefore INDICATIVE; the certificate must use run-time T_R. The pessimistic row shows the conclusion survives up to T_R ≈ 1e10 *only* with sup|H′| replacing Markov.
- **R4.** The node-perturbation table is a first-order finite-difference *estimate*, not a bound. It is used only to disprove admissibility, and the effect is 1e4× above any plausible O(u²) error, so it is robust.
- **R5 (depth).** L = 64 is a hand count over the planned pipeline, not over the future production code. Re-count once G10's code is final. γ_L is linear in L, so ×2 is irrelevant to the margins.
- **R6 (under/overflow).** The no-subnormal and no-overflow preconditions are asserted in the helpers only. The production code must assert them, e.g. |lo| ≥ 2⁻⁹⁶⁰ or lo = 0.
- **R7 (not tested here).** The closure/border rows (arb → dd, 82 table) and the full-band tail run: the same lemmas apply with n_q → 1040 (ρ = 21 ✓) and N = 2²⁰ (E_N computed ✓).

Verdict: items (i)–(iv) are CLOSED. Items (v) and (vi) are CLOSED as bounds, **conditional on the dd-table fix**. The as-is float tables are DISPROVED as admissible and are a blocker for 82's refinement plan. The combined formula is PROVED; its production value is INDICATIVE pending run-time T_R.

## 9. [v22] Implementation of the fix (B12 part 1)

Files (owner B12): `scripts/gal/dd_tables.py` (new), `scripts/gal/defect_dd.py` (rewritten), `scripts/gal/dd_bounds.py` (runtime sections added), `scripts/gal/tests/test_defect_dd.py` (new). gal_core.py and gal_bc.py were only read.

### 9.1 Tables (arb → dd, `dd_tables.py`)

All tables are computed in arb at 200 bits and rounded once with to_dd: hi = RN(mid), lo = RN(mid − hi), then canonicalised. The bound |hi + lo − v| is stored per table and includes the arb radius. Entries with |v| < 2⁻⁵⁰⁰ are flushed to 0, and their |v| is stored as an absolute error.

| table | content | exactness source |
|---|---|---|
| quadrature r, ri, W | exact Gauss–Legendre roots and weights (`arb.legendre_p_root`) on each float64 element [a_e, b_e]; W = 2π(b−a)/2·w·r | the mesh endpoints define the mesh |
| Pr, P1, S0, S1, T0, T1, SR0, SR1 | basis combinations: ζ = S0 + m²S1, ζ′ = T0 + m²T1, u_r = i m Pr, u_θ = −P1, (Ay)_r Stokes part = i m(SR0 + m²SR1) | exact C² basis: the quintic Hermite coefficients are exact rationals, because gal_basis._HC is a float solve (1.7e-16 off); the fac (h_e/2)^q/hnode^q is in arb; the bubbles (1−ξ²)³P̂_n use the exact normalisation and a three-term Jacobi recurrence |
| pa, pb | pressure harmonics of 72 P0, 2×2 system solved **in arb** (gal_core's float solve is 1.2e-14 relative off) | arb |
| Q1, Q2 | (r/R)^{\|m\|}/r and r^{−\|m\|}/r at the nodes | arb |
| base | (u_r, u_θ, ζ, ζ′) of ψ_base = (r − 2 + 1/r) sinθ at m = ±1, with ζ_base = −2 sinθ/r² | arb |
| PR, P3one, FR | φ_j^{(d)}(R), φ_j‴(1), f^{(d)}(R) | arb |
| constants | ν = 2/Re, νπ, R^{−1,−2,−3}, R | arb |
| closure (built per Ω) | ring matrices e^{±imθ_b} (with 1/N), and gal_bc's q2, tsin, rs, Rm, from the exact Ω = Ω_h + Ω_l and λ = Re/4 | arb |

- **Measured rounding** (`tables` section of the log, and the tests): every table is ≤ 0.50u² relative (modulus). The run-time assertion is ≤ 1.5u².
- **Cache:** `_ddcache/ddtab_<sha1>.npz`, keyed on the mesh (hex), p, npts, M, Re, prec, FLUSH, hnode and VERSION. Round-trip is bit-identical (tested).
- **Cost:** E = 6, p = 16, M = 40 (n = 85, n_q = 228) builds in 1.3 s arb + 2.5 s rounding. The nonzero entries scale as n_q(p+1) per basis table plus (M+1)n_q per Q table, so the doc80 production build is estimated at 5–15 min on one core, one-time. This estimate is not measured.

### 9.2 defect_dd.py (sync with gal_core)

- **One graph, three backends.** The pipeline (`galerkin_rows`, `closure_rows`, `phase_row_g`, `full_residual`) is written once, over three backends:
  - DDB: double-double `CD`;
  - ARB: acb object arrays, the reference;
  - ABS: float, |·|-monotone, giving T_R.
- **Galerkin rows = gal_core.Core.momentum/residual.**
  - The TOTAL vorticity Z = ζ + ζ_base enters both N = ±Z*U and ν curl(Zẑ). This fixes the v21 prototype, which used the perturbation ζ only.
  - U = u + U_base.
  - F_r = ikΩu_r + ν i m Z/r − Z*U_θ and F_θ = ikΩu_θ − νZ′ + Z*U_r.
  - The pairing uses the test fields with the arb pressure harmonic.
- **(2) kΩ is `dd_mul(k, Ω_h, Ω_l)`** through the backend (`kk = i·(k ⊗ Ω)`). The old defect_dd.py:327 float form is gone. Test: R(Ω_h + Ω_l) − R(Ω_h) = 2.5e-18 is reproduced to 8.2e-34 against arb.
- **Closure rows = gal_bc.boundary_rows.** Row A (q = 0 trace dof, m ≠ 0 only; the m = 0 flux row keeps its Galerkin row) is R T₁ + |m|T₀ − δ_{k0}(2R sin̂ + R·ssrc·D). Row B (q = 1, all m) is from_ring(rs ⊙ [R ring(ω_r) − q2 ring(ω) − tsin ring(imω) − ring(Rm ω)]) on the TOTAL trace. D = νπ Im(p‴₊₁ − p‴₋₁) at r = 1, with the base f‴(1) = −6.
- **Border:** phase row Im⟨ref₁, c₁⟩ with a dd tree sum. `residual_vec` returns gal_core.residual's layout [pack(R, −1), phase] as (hi, lo).
- **Sums** are balanced tree sums (depth ⌈log₂ n⌉), no longer the v21 sequential loops of depth n.
- **Precondition asserted:** every nonzero dd product has |hi| ∈ [2⁻⁹⁰⁰, 2⁹⁰⁰] (`RangeError`). Under that condition, any subnormal rounding inside TwoProd or the cross terms is ≤ 2⁻¹⁰⁷⁴ ≤ 2⁻¹⁵⁹|p|, which is absorbed into the JMP constants.

## 10. [v22] Run-time T_R and the combined a-priori bound (`dd_bounds.runtime_bound`)

### 10.1 The bound per row (k, m, j) and for the phase row

  |R̂_dd − R^{Gauss}| ≤ infl·[γ_L·T + (1+γ_L)·T_conv + T_flush]

**T** is the ABS backend on the same graph. Its inputs are |c| = |c_h| + |c_l|, |Ω| and |table| + flush error. Every op is replaced by its |·| form (a − b → |a| + |b|; conj and ·i → identity), and conv by conv(|Z|, |U|).

**Why γ_L·T bounds the arithmetic error.** Each dd op is exact·(1+δ) with complex |δ| ≤ C_CMUL u² = 14.14u²:
- complex mult: modulus bound |x||y| = |xy|;
- dd add: componentwise 3u², so modulus ≤ 3u²|x+y|;
- table rounding: ≤ 1.5u² relative in modulus.

Expanding the graph, each monomial carries at most L factors (1+δ). Hence |R̂ − R| ≤ ((1+ε)^L − 1)·Σ|monomials| ≤ γ_L·T.

**Depth L.** L is counted on the implemented code (`depth_count`), with multiplications adding the depths of both factors:
- L_gal = 22 + 2⌈log₂n⌉ + ⌈log₂n_q⌉ + L_c, with L_c = (2K+1)(2M+1) for the direct product and 0 for the FFT product (its error is in T_conv);
- L_closure = 20 + ⌈log₂n⌉ + 2⌈log₂(2M+1)⌉;
- L_phase = 1 + ⌈log₂n⌉ + ⌈log₂(2M+1)⌉;
- L = max + 4.

At the doc80 production size (n = 1452, n_q = 3886, N = 1207, FFT) L = 60 and γ_L = 1.05e-29. At 82's sizes (n = 200, n_q = 520) L = 54.

**T_conv (FFT path).** For each radial point, Lemma F′ is applied with the **run-time** ℓ¹/ℓ² norms of the ABS inputs Z and U; these are recorded by the ABS conv. Those per-point errors are propagated through W and |Ay| by the ABS pairing. This replaces the guessed a₁ = 30, b₁ = 300 of §6.3.

**T_flush.** Flushed entries are allowed only in tables that enter every monomial at most once: Q1, Q2, pa, pb and the closure tables. This is asserted. P is then affine in each such table, so P(t + d) − P(t) ≤ |d|_max·P(t := 1), summed over the flushed tables with the others at |t| + ε. (A first version replaced t by ε without removing the t-free monomials and gave a vacuous bound; it was caught by the test and fixed.)

**infl = 1/(1 − L_f u).** Every ABS op is monotone, and a float op on nonneg data loses at most a factor (1−u). L_f = 4(n + n_q + N + (2K+1)(2M+1)) + 1000 bounds the longest float chain, including sums. The ABS FFT conv (for |Z|*|U|) is a float radix-2 FFT with our own twiddles (the hi parts of the dd twiddles, |ŵ − w| ≤ u(1+3u)). It is given its own additive Lemma F′ bound at unit roundoff (`conv_bound_f64`: η = u + (1+u)(ε_tw + √2γ₂(1+ε_tw))). Upper bound: Re ĉ + e.

### 10.2 Verified (test size K = 2, M = 4, E = 2, p = 6, n = 9, n_q = 36; Ω_lo = Ω·2⁻⁵⁵; `cert/dd_bounds.log` runtime, `cert/test_defect_dd.log`)

| check | measured | bound | measured/bound |
|---|---|---|---|
| dd (FFT product) vs arb, all rows | 7.4e-31 (8.0e-31 of max\|R\| = 0.92; T_R = 199) | 1.39e-27 (L = 40) | ≤ 1.0e-3 elementwise |
| dd (direct product) vs arb | 7.4e-31 | 2.95e-27 (L = 85) | ≤ 5.2e-4 |
| phase row | 8.1e-35 | 2.7e-30 | 3e-5 |
| flush path (FLUSH forced to 2⁻⁶⁰, M = 10: Q1, Q2, pa, pb, Rm flushed) | 3.4e-21 | T_flush = 3.2e-16 | ≤ 2.0e-2 |
| refinement regime (δ ~ 2⁻⁷⁰ relative in lo only) | error 3.1e-31 on \|ΔR\| = 8.1e-23 | — | — |

### 10.3 Production

- **The number is not computed here.** There is no converged production x̄ in the sandbox.
- **Pod command** (ABS path chunked: BLAS contractions, m-chunk 8, q-chunked float FFT; estimated ≤ 30 GB and ≈ 0.5–2 h including the per-flushed-table reruns and the one-time table build):

      python3 scripts/gal/dd_bounds.py runtime-prod CKPT.npz E p M K

- **What the formula implies.** With the node term gone (§4 [v22]), the §6.3 model gives total ≈ 2.0e-29·T_R. So the bound stays ≤ ρ_stop = 1e-16 for T_R ≲ 5e12, and at the calibrated T_R = 9e6 it is ≈ 2e-22.
- The model's conv part uses the old guessed norms. The run-time T_conv replaces it.

## 11. [v22] Sync verification: float gal_core vs arb

`arb_reference(rule="float")` takes gal_core's own float nodes and weights as exact numbers. It is compared with `gal_core.Core.residual` (use_bc_rows = True; gal_bc closure rows included), which is independent code. The metric is |R_f − R_arb| / (u·T_R) per row.

| size | max err/(u T_R) | max err / max\|R\| | phase row |
|---|---|---|---|
| K=2 M=4 E=2 p=6 | 15.0 | 3.8e-15 | 4.5e-18 abs |
| K=1 M=6 E=3 p=8 | 40.0 | 6.6e-15 | 2.6e-18 abs |

- The 15–40 u·T_R is gal_core's float noise: float Hermite solve, gammaln bubble normalisation, the 1.2e-14-relative float pa/pb solve, float products and the einsum. So the agreement is ~1e-16 **relative to T_R**, and 4–7e-15 relative to max|R| at these sizes.
- An O(1) mismatch would appear if any term were missing, e.g. ζ_base or the Ω in row B. None appears.
- `residual_vec` equals `gal_core.residual(x, size)` to 3.7e-15 relative.
- The exact-rule and float-rule residuals, both in arb, differ by 1.8e-15 at T_R = 199, i.e. ~8u·T_R here. This confirms again that the float rule is a different discrete problem.

## 12. [v22] Status table

| item | status | evidence |
|---|---|---|
| (1) Gauss nodes/weights + all basis/test-field/base/closure tables in arb → dd, stored bounds, .npz cache | **CLOSED** | dd_tables.py; tables ≤ 0.50u²; cache round-trip; tests 1–6 |
| (2) kΩ via dd_mul (old defect_dd.py:327) | **CLOSED** | Ω_lo effect 2.5e-18 reproduced to 8.2e-34 |
| (3) defect_dd + arb reference synced with gal_core (total vorticity, base flow, closure rows A/B with drag elimination, flux row, phase border, packing) | **CLOSED** at test sizes | float gal_core vs arb ≤ 40u·T_R (§11); dd vs arb 8.0e-31 relative (§10.2) |
| (4a) run-time T_R (\|·\|-evaluated residual, all rows) | **CLOSED** (implemented, tested); production value **OPEN** | §10; minimal missing input: one pod run of `runtime-prod` on a converged x̄ |
| (4b) combined a-priori bound (γ_L T + T_conv + T_flush, inflated) | **CLOSED** as a rigorous run-time bound | holds elementwise, measured/bound ≤ 1e-3; flush path ≤ 2e-2 |
| Lemma Q node-shift term | **REMOVED** (no longer arises) | §4 [v22] |
| Ozaki "iff" wording | **FIXED** ("if; sharp in the worst case") | §1 row (iv), §6.1 |
| missing nodepert log rows | **FIXED** (37.25 / 39.71 / 232.36 logged) | cert/dd_bounds.log |
| dd evaluation at production scale (chunked Ozaki GEMMs; the prototype broadcasts are O((2K+1)(2M+1)n_q n) memory) | **OPEN** (not part 1) | §7 item 4 |
| ssrc (Oseen wake source) is a float64 input declared exact | **REDUCED** | exact in the dd bound by definition. Its accuracy as the Oseen integral (scipy quadrature at 1e-11/1e-9 plus an asymptotic tail beyond u = 200) is a closure-model item; missing input: an arb evaluation of that integral, or a bound on it, from the closure owner |
| pressure harmonics: Gauss→continuum at large \|m\| | **OPEN** (82 §3.3, unchanged) | the tables give the Gauss-rule discrete problem exactly; the exact-moment continuum step is not built |
| gal_core/gal_jac float rule and basis for certinv (§7.6) | **OPEN** (not owned) | the float matrix is of a problem 1e-13 away; book it in Lrad or rebuild on these tables |

## 13. [v22] Self-referee

- **S1 (common mode).** The arb reference and the dd evaluation share the graph code, by design, so that T_R is the same graph. Their agreement therefore tests the arithmetic, not the formulas. The formula check is §11, which is independent code (gal_core, gal_bc) and agrees to ≤ 40u·T_R. A formula error shared by gal_core itself is outside this item (test_core MMS).
- **S2 (depth count).** L was counted by hand on the implemented code (§10.1). A miscount by a factor of 2 changes γ_L by a factor of 2; measured/bound is ≤ 1e-3, but that ratio is not a proof. Recount whenever the pipeline changes (the Ozaki path).
- **S3 (ABS underflow inside BLAS).** numpy's errstate traps underflow in elementwise ABS ops (asserted), but not inside BLAS matmul/einsum. A lost product is < 2^-1022 absolute. After at most three further multiplications by factors ≤ 1e4 and ≤ 1e8 terms it is < 1e-280. This is negligible, but it is argued rather than asserted.
- **S4 (not ~1e-16 of |R|).** The float-sync target is met relative to T_R (15–40u·T_R), not relative to max|R| (4–7e-15). That is the expected float noise of gal_core, not a sync defect. An omitted term would show as O(1).
- **S5 (production untested).** The table-build time (5–15 min) and the ABS memory and time (≤ 30 GB, 0.5–2 h) are estimates; nothing was run at production size. The dd backend is not production-capable (S-row "dd at production scale" OPEN).
- **S6 (basis change).** The certified discrete problem now uses the exact C² basis (rational Hermite, exact bubble normalisation). gal_basis's float basis differs from it by ~1e-15 relative. So a float Newton x̄ is only a starting point for the G2 refinement. gal_jac's matrix for certinv is that of the float basis and rule, and must be booked (§7.6).
- **S7 (flush design).** FLUSH = 2⁻⁵⁰⁰ is only safe because every table that can underflow is multilinear, which is asserted. If a future table that is not multilinear needs flushing, runtime_bound raises instead of giving a wrong bound.

Verdict: B12 part 1 is **CLOSED** for items (1)–(3) and for the implementation of (4); the v21 wording and log defects are fixed. The production value of the bound is **OPEN**, pending one pod run of `runtime-prod`. The formula shows it is < ρ_stop for any T_R ≲ 5e12.
