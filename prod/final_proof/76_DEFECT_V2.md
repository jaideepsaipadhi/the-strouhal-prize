# 76 — Defect certificate v2: rigor fixes, the double-precision question, energy-route target, sandbox assembly

2026-09-28. Follow-up to 65, answering the referee "of 55, 60, 63–65" (65: three rigor bugs, C1 target, C2 precision). **02_LEAF_LEDGER.md was not edited.** Only `scripts/defect_cert.py` was changed. The v1 file is kept in the scratchpad only; its behaviour is recorded in §1. The new output file is `scripts/defect_cert_sandbox_v2.json`.

Inputs read: 65, `defect_cert.py` v1, REFEREE_LOG (referee of 55/60/63–65), 59, 63, 64, `z0z2_assemble.py` with its JSON, and 02 v14–v16.

Labels: PROVED, COMPUTED-RIGOROUS (C-R), INDICATIVE (IND), OPEN, DISPROVED.

```
python3 scripts/defect_cert.py selftest                     # 40-50 s, all v1 + v2 tests
cd <scratch with rdeal-patched spec_core.py, omann.py, spec_pc.py> && \
python3 /root/cyl/prod/final_proof/scripts/defect_cert.py sandbox /root/cyl/prod/orbit65_N24_Np25_K2.npy 24 25 2 out.json   # 1-2.5 min
```

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | B1: Ehlich–Zeller node count | Fixed. The Lobatto grid of nr points gives n = nr−1, so the factor is sec(πd/(2(nr−1))) with d < nr−1 asserted. v1's factor was smaller, so v1's bound was not a theorem | PROVED + test |
| 2 | B2: `|Re V|` | Fixed. v2 uses |V| and takes complex coefficients (`Ci`). EZ and the trig bound are applied to Re(e^{−iφ}P) for every φ. Test: for P = i, v1 gives a bound ≈ 0, v2 gives a bound ≥ 1 | PROVED + test |
| 3 | B3: float error term | Fixed. v2 uses γ_{N+16} (N = number of terms, valid for any summation order). It also closes a second hole the referee did not name: v1's basis cos(n·arccos x) has absolute error ~n·u. v2 builds its basis tables from exact rational `arb.cos_pi`, correctly rounded, so no libm call enters | PROVED + test |
| 4 | B4 (latent, NEW): `product_cheb_fourier` | Fixed. It assumed both factors had the same Chebyshev degree (Laurent centre 2p, not p_a + p_b), and v1 only ever called it that way. The field algebra multiplies unequal degrees | PROVED + test |
| 5 | Double precision for the tail term | **Evaluation: certified** (exact integers plus a priori bounds; §2.1). **Size: DISPROVED at the energy-route design target.** Double-level noise in x̄/y gives ‖(I−Q)LJy‖ ≈ 1.5e-10 already on the N24 sandbox under white noise, against a 9.9e-12 budget. Required: x̄ and y accurate to about 2^-62 (design target) or 2^-69 (as-is target), i.e. **dd storage (Q = 110) plus 1–2 exact-residual Galerkin refinement steps** (§2.3) | evaluation PROVED; size DISPROVED (IND numbers) |
| 6 | Energy-route target | Y_tgt = (1−Z₀)²/(2Z₂) from 64's script: **7.2e-9** in the consistent GP-E scenario, 1.5e-9 with the bridge off, 7.3e-11 as-is. Against 65's 3.5e-7(1−Z₀)², this is 2.3× to 230× tighter at 64's Z₀. The tail slot budget is ‖F_T‖ + ‖(I−Q)LCF_S‖ ≤ 9.9e-12 (design) or 7.5e-14 (as-is) (§3) | algebra PROVED; numbers IND (64 plug-ins) |
| 7 | Assembly (TODO-3, TODO-2 analogue, part of TODO-5/6) | The exact cleared rows of the sandbox global core were built, validated against independently composed continuum operators (rel. 2e-13 / 4e-12). Also built: the certified e^{2ξ} model (η = 2.4e-26), exact λ = 2/ln 100 handling, the exact linearisation L_x̄, certified sup/ℓ¹/Gram norms, and a physical Q-split (IND). Sandbox run takes 1–2.5 min (§4) | C-R kernels; physical split IND |
| 8 | NEW finding: band split ≠ Q split | The top band of the *cleared* row is not F_T. On the sandbox the cleared core and tail pieces are each 5.4e3 in physical L², while the full F is 1.7e2 (cancellation). 65 §3.2(a) "F_T is computed exactly as the top band" is **wrong**. Use ‖(I−Q)F‖² = ‖F‖² − ‖QF‖² with exact moments (§4.3) | PROVED (counterexample) |
| 9 | NEW finding: collocation ≠ continuum on the global core | spec_core's nodal rows differ from the continuum rows of the same interpolant by 87 % (G) and 48 % (F) of the maximum, because of aliasing of 1/Th and c in the sine-map metric. The collocation |R| is no proxy for F(x̄) on that core | C-R (sandbox) |
| 10 | Still OPEN | TODO-1 (exact wall/C¹/Fix(S) projection: the wall traces are 1.5e-13 / 1.6e-11, not 0), TODO-4 (pressure / D1-b), the SE-element version of the rows, TODO-6 certinv norm, exterior rows, and 65 R1 (w-frame vs physical tail, which still BLOCKS) | OPEN |

## 1. The rigor bugs (and one latent one)

**B1 (Ehlich–Zeller).** `sup_bound_tensor` samples at x_j = cos(πj/(nr−1)), j = 0…nr−1. The EZ theorem for the extrema grid {cos(jπ/n)}_{j=0..n} with deg d < n gives ‖P‖ ≤ sec(dπ/(2n))·max_j|P(x_j)|. Here n = nr−1, but v1 used n = nr. Since sec(πd/(2nr)) < sec(πd/(2(nr−1))), v1 multiplied by a factor below the theorem's.

At v1's call parameters (nr = 2(p+1)+1, d = p−1) the gap is small (1–3 %). I found no polynomial that actually beats v1's factor (a Nelder–Mead search at n ≤ 5 reached ratios below both factors). So this was a proof gap, not an observed failure. v1 also accepted d = nr−1, where the theorem gives nothing. v2 asserts d < nr−1.

Tests: the formula at three sizes, strict inequality against v1's formula, and rejection of d = nr−1.

**B2 (|Re V|).** max|Re V| equals the grid maximum of |P| only when P is real, i.e. for Hermitian coefficients. The residual pieces used by the certificate include complex ones, such as single-harmonic slices and the complex-coefficient CF arrays of §4, and any non-Hermitian input was under-bounded. v2 bounds |V|. For complex P, the EZ and trig inequalities are applied to the real polynomial Re(e^{−iφ}P) of the same degree, for every φ; the sup over φ gives |P|.

Tests: P ≡ i (v1 bound ≈ 0; v2 ≥ 1), and 3T₁(x)e^{iθ} (v2 ≥ 3).

**B3 (float error).** v1's term u(log₂n + 3)‖C‖₁ assumes pairwise summation, and `einsum` (with or without `optimize`) does not guarantee that. v2 uses γ_{N+16}·2 for the complex sums (N = number of coefficients, which is valid for any order) plus 3·1.5·BASIS_ERR for the three basis factors, all relative to ‖C‖₁ (+1 % margin).

v1 also computed T_n(x_j) as cos(n·arccos x_j). Its absolute error grows like n·u, which neither version of the error term covered. v2 reduces the argument exactly in integers (T_n(x_j) = cos(π·(nj mod 2(nr−1))/(nr−1))) and reads cos/sin from a table built by `arb.cos_pi` of the exact rational, at 200 bits, correctly rounded, so BASIS_ERR = 2u. The Fourier bases use the same table.

Tests: table entries at n ≤ 400 agree with arb to ≤ 2u, and γ_N exceeds v1's term at N = 11 070.

**B4 (latent, NEW).** `product_cheb_fourier` unpacked the Laurent product at centre 2p_a. That is correct only when p_a = p_b, which was the only case in the v1 selftest. v2 uses p_a + p_b. Test: degree 2 × degree 6, checked against float evaluation.

Also changed: `_pack`/`_unpack` are now vectorised (Fortran-order ravel = Kronecker exponent order), with the same exact semantics. A new `l1_bound` (exact integer Σ|c|) gives the trivially rigorous sup bound used for remainders.

## 2. Is the tail term certified in double precision?

The question splits into two parts: (a) is the *evaluation* of ‖(I−Q)L C F_S‖ (and ‖F_T‖) rigorous? (b) is its *size* below budget when x̄ and y are double?

### 2.1 (a) Evaluation: PROVED
- (I−Q)LJy_q is computed from exact integer objects. x̄ and the quantised y_q are integers·2^-Q. L_x̄ is exact: `Rows.F_lin`, and the selftest checks that F(x+d) − F(x) − B(d,d) − L_x d = 0 **exactly in integers**. The metric a(s) is exact dyadic (DCHEB). λ = 2/ln 100 is carried as an exact polynomial variable and substituted at the end with a 2^-200 dyadic, plus the error bound |λ^p − λ_q^p|·‖A_p‖₁ (3.6e-54 on the sandbox). e^{2ξ} is a Chebyshev model with arb coefficients and a rigorous tail (I_n(x) ≤ (x/2)ⁿ/n!·I₀(x)), η = 2.4e-26.
- The true C F_S = J y_true differs from J y_q by (QLJ)⁻¹r_y, with r_y = Q(F + LJy_q) exact. It enters as ‖(I−Q)LJ‖·‖(QLJ)⁻¹‖·‖r_y‖ (65 §4.1). ‖(I−Q)LJ‖ ≤ ‖LJ‖ is an ℓ¹ coefficient bound, computable exactly.
- Norms: sup through `sup_bound_tensor` (after B1–B3); Gram L² through `l2sq_ds_dphi`, which is float with the a priori term γ_{N+8}·8π‖C‖₁² (an upper bound). All float errors are *relative to ‖C‖₁ of the small residual*, not to the cancelled O(1) terms, because the cancellation happens in exact integers.
- **No step needs directed rounding.** The a priori γ bounds play that role. The only transcendental inputs (π-multiples in the basis, ln 100, e^{2ξ}) come from arb.

### 2.2 (b) Size: DISPROVED at the design target (measured on the sandbox)
In the direct route, y = C F_S is the Newton step. Once x̄ is converged in double, y is at least x̄'s own error δ. Collocation solvers leave that error white in coefficient space, at about u·max|x̄| or worse; v16's GMRES floor |R| = 9.6e-9 shows it is worse in practice.

I measured the linear map δ ↦ (I−Q)L_x̄δ exactly on the sandbox (N24/Np25/K2 x̄, Re = 50). Two δ models were used, both with amplitude u = 2^-53:

| quantity (physical L²(r dr dθ), time-avg; the Q-split is IND quadrature) | white: \|δ_c\| = u·max\|c\| (1.8e-15) | relative: \|δ_c\| = u·\|c\| |
|---|---|---|
| ‖(I−Q)Lδ‖, vorticity row | **1.5e-10** | 2.4e-12 |
| ‖(I−Q)Lδ‖, Poisson row | 3.0e-11 | 3.8e-13 |
| ‖QLδ‖, vorticity row (goes into Y_S through C) | 1.4e-10 | 3.9e-12 |
| sup\|δω\|, sup\|λ∂_sδω\|, sup\|∂_φδω\| (C-R sup bounds) | 2.0e-14, **2.5e-12**, 1.5e-13 | 1.6e-15, 8.2e-14, 1.3e-14 |

Comparison with the tail-slot budget of §3 (design target, 9.9e-12):
- The white model is **×15 over** even at sandbox resolution.
- The relative model fits at 0.25× the budget. But the sandbox's derivative scale (λN² ≈ 250 per ∂_ξ) is ×4.6 below the production wall element (p²/a = 17²/0.25 ≈ 1.2e3), and the rows carry two derivatives. So production should be about 5–20× above the sandbox, and even the relative model lands at 1–5× the budget.
- The X-side makes it worse. The weighted derivative slot gives W²·sup|∇δω| ≈ 2e4 × 2.5e-12 = 5e-8, against Y_S ≤ 2.9e-9. **The referee's C2 is confirmed:** the "x̄ stays in double" design point of 65 §4.3 is false for the energy route.

### 2.3 Required extended precision (specification)
- Per unit of absolute white coefficient noise ε, the sandbox gives ‖(I−Q)Lδ‖ ≈ 8.2e4·ε. With the production factor 20 and half the tail budget, **ε ≤ 3e-18, i.e. ≈ 2^-62 relative to max|x̄| (≈ 16)** for the design target. For the as-is target (7.5e-14) it is **2^-69**. The Y_S slot gives a similar requirement (2^-58 to 2^-65).
- **Specification:**
  - Store x̄ at Q = 110 (dd, as 65 already provisions). Do not round it back to double.
  - Then run **k = 1–2 refinement steps**: x̄ ← x̄ + y_q, where y solves the *Galerkin* system QLJ y = −QF(x̄) in double with the production solver, and QF(x̄) is evaluated **exactly** by `defect_cert` (Stage 1).
  - Each step contracts the error by about κ(QLJ)·u. Two steps reach ≤ 2^-70 for κ ≤ 1e10.
  - This also removes the collocation/aliasing part of QF (65 R2), which is a separate and larger contribution on the global core (§4.4).
- **Cost:** one extra Stage-1 evaluation per step (≈ 13–35 CPU-h at 65's floor) plus one production solve. Memory is unchanged (≤ 30 GB).
- **dd is not needed** anywhere in the certificate arithmetic itself. The products are exact, and the norms carry a priori bounds.

## 3. Defect target on the energy route (C1)

NK (64 §4): Y₀ < (1−Z₀)²/(2Z₂). Rerun of `z0z2_assemble.py --indicative --set=Ep_X=0 --set=eps_round=0` (scratch copies of the JSON; the bridge row was deactivated in the copy):

| scenario (referee 64 C1 rows) | θ_T* | Z₀ | Z₂ | **Y_tgt** | Y_tgt/(1−Z₀)², vs 65's 3.5e-7 |
|---|---|---|---|---|---|
| as-is | 4.22 | 0.719 | 5.43e8 | **7.3e-11** | 9.2e-10 (×380 tighter) |
| bridge row off | 4.22 | 0.719 | 2.66e7 | 1.49e-9 | 1.9e-8 (×19) |
| **bridge off, A_ext = 3880, sup-wall blocks removed (consistent GP-E): design point** | 3.16 | 0.783 | 3.27e6 | **7.2e-9** | 1.5e-7 (×2.3) |
| same, z_gg = 0.1 | 4.22 | 0.624 | 4.25e6 | 1.66e-8 | 1.2e-7 |

Budgets (65's shares; direct route, so A_TT enters only as θ_T/(ν(1−q₂)), which is 46.4θ_T at q₂ = 0.3 and 58θ_T at q₂ = 0.45):

| slot | design (7.2e-9, θ_T = 3.16) | bridge off (1.49e-9) | as-is (7.3e-11) |
|---|---|---|---|
| Y_S = ‖Jy‖_X (0.4) | 2.9e-9 | 6.0e-10 | 2.9e-11 |
| **‖F_T‖ + ‖(I−Q)LCF_S‖ (0.2·Y_tgt/(46.4θ_T))** | **9.9e-12** (7.9e-12 at q₂ = 0.45) | 1.5e-12 | 7.5e-14 |
| Y_ext + Y_Γ (0.3) | 2.2e-9 | 4.5e-10 | 2.2e-11 |
| E_coef (0.05·Y_tgt/‖C‖, ‖C‖ ≈ 3e3) | 1.2e-13 | 2.5e-14 | 1.2e-15 |
| enclosure (0.01) | 7e-11 | 1.5e-11 | 7e-13 |

- 65's C4 (the time degree of L C F_S) is closed by 59: 3K_x̄ = 75 < K_E ≥ 130 at every G in 59. The GP tail content is exactly 0.
- The 65 §4.4 resolution rule (ε_top ≈ 1e-12 giving ‖F_T‖ ≈ 1e-10 to 1e-9) **misses the design tail slot by 10–100×**. Plan on the ×1.33 resolution step (ε_top ≈ 1e-14) from the start, and measure.

## 4. Assembly implemented and the sandbox test

### 4.1 Cleared rows (sandbox global core; derivation)
With s the Chebyshev variable (ξ = L(1−s)/2, λ := 2/L, ∂_ξ = −λ∂_s), Th = 1 − a(s)cos φ, and c = a′ sin φ/Th:

- Ñ(f) := Th f_s + a_s sin φ f_φ, so that D_ξ|θ f = −λÑ/Th.
- Th³D_ξ²f = λ²X(f), with X = Th²Ñ_s + ThÑa_s cos φ + a_s sin φ(ThÑ_φ − Ña sin φ).
- Th³D_θ²f = Y(f) := Th f_φφ − a sin φ f_φ.

This gives:
- G_c = Th³G = λ²X(ψ) + Y(ψ) + Th³e^{2ξ}ω
- F_c = Re·Th³e^{2ξ}F = 2λ²X(ω) + 2Y(ω) + Re·λ·Th(ψ_φÑ(ω) − Ñ(ψ)ω_φ) − Re·Ω·Th³e^{2ξ}ω_τ

These are polynomials in λ with exact integer coefficient arrays (`Rows`). They are validated at random points against the continuum operators composed pointwise from exact derivatives: rel. err. **2.1e-13 (G), 4.2e-12 (F)** on the orbit and 1.9e-12 on random fields (selftest).

### 4.2 Sandbox run (orbit65_N24_Np25_K2, rdeal core in scratch; 1.0–2.5 min, < 1 GB)
The orbit is **not** a zero (|R| = 27, as in 34) and it carries **Re = 50**, not 65 (x[−1] = 50.0). This is a mechanics test only.

| row | piece (cleared, band split) | sup (C-R) | ℓ¹ (C-R) | L²(ds dφ) | physical L² (IND) |
|---|---|---|---|---|---|
| G | full / core / tail | 4.2e5 / 3.8e5 / 5.0e4 | 2.6e5 / 2.3e5 / 3.1e4 | 8.0e3 / 8.1e3 / 2.9e3 | 115 / 5.2e3 / 5.3e3 |
| F | full / core / tail | 9.0e6 / 6.7e6 / 4.5e6 | 2.0e7 / 1.1e7 / 9.4e6 | 1.1e6 / 9.6e5 / 5.6e5 | 174 / 5.4e3 / 5.4e3 |
| physical Q-split (IND) | F: ‖F‖, ‖QF‖, ‖(I−Q)F‖ | 174, 144, 98 | | | |
| | G: same | 115, 64, 95 | | | |

Other quantities from the run:
- Remainders: e^{2ξ} model 5.9e-24 (G) and 5.9e-23 (F); λ substitution ≤ 3.6e-54.
- The time degree of F is 4 = 2K, confirming "tail exactly 0 above 2K".
- Wall traces: sup|ψ(1)| ≤ 1.5e-13 and sup|ψ_ξ(1)| ≤ 1.6e-11. These are non-zero, so TODO-1's exact projection is needed before any δ-layer-free Y bound.

### 4.3 Finding: the cleared-band split is not the Q split
The physical residual is F = F_c/(Re·Th³e^{2ξ}), which is non-polynomial. The cleared core and tail pieces are each 5.4e3 in physical L², while F itself is 174. That is cancellation of a factor 30, so the cleared top band says nothing about F_T.

The same holds for 65's SE rows cleared by Re·a_e²r², with a milder factor, since 1/r² is smooth per element. **Correction to 65 §3.2(a):** F_T must be defined as (I−Q)F with Q L²(r dr dθ)-orthogonal, and evaluated as ‖F_T‖² = ‖F‖² − ‖QF‖²:
- ‖F‖² through exact moments ∫T_mT_n r^{-3}dr (arb, as 65 §3.3);
- ‖QF‖² through the exact core Gram solve.

The subtraction costs log₁₀(‖F‖/‖F_T‖)² digits, which is harmless in arb. `phys_split_IND` implements this with quadrature. It is labelled IND; the arb version is TODO-5.

### 4.4 Finding: collocation residual vs continuum residual
On the global sine-map core, spec_core's nodal G and F differ from the continuum rows of the same interpolant by 87 % and 48 % of the maximum. The cause is aliasing of 1/Th, c and the Th-weighted derivatives at nodes, where Th reaches 0.06.

So a collocation-converged x̄ can have a large *continuum* QF. That is 65 R2 in a much stronger form, and it is another reason why the §2.3 refinement must be Galerkin (on the exact QF). The production SE core with a₀ = 0 (65 §2.1) avoids Th. Re-measure this diagnostic on the SE core.

### 4.5 What `run` still lacks
- TODO-1: the fmpq wall/C¹/Fix(S) projection.
- The SE-element version of `Rows` (the same algebra with a_e, c_e and no Th).
- TODO-4 (the pressure; needs D1-b).
- TODO-5 in arb (moments and the Q-Gram).
- TODO-6: the y solve from the production solver and the certinv norm.
- The exterior and transmission rows.

The building blocks for TODO-6's exact r_y = Q(F + LJy_q) exist (`Rows.F_lin`, `CF.band`, `lam_combine`).

## 5. Self-referee (adversarial)
- **S1. The noise model decides §2.2.** "White at u·max|c|" is pessimistic for a spectrally converged iterate's high modes if the solver works in coefficient space. "Relative" is optimistic for a collocation solver, whose error is white in values. The truth lies between the two, and v16's GMRES floor (9.6e-9 in the r²-weighted rows) suggests nearer the white model or worse. Under either model the production-scaled estimate is at or above the design budget. So the conclusion "double is not proven, and plan on dd plus refinement" stands. The ×5–20 production factor is a derivative-count heuristic (IND).
- **S2. The sandbox is not production.** It is a global core, not SE elements, with a sine map, Re = 50, and unconverged. Only the kernels (exact rows, linearisation, norms, bounds) are C-R. Every magnitude in §2.2 and §4.2 is IND.
- **S3.** `l2_phys_quad` and `phys_split_IND` use quadrature for the non-polynomial weight 1/(Th⁵e^{2ξ}). They are not bounds. The Gram-based `l2sq_ds_dphi` *is* a bound, but it is in the cleared measure.
- **S4.** B1 has no numerical counterexample (EZ is not sharp at v1's parameters). It is a proof gap. The fix only makes the constant correct.
- **S5.** The 2^-200 λ substitution and arb precision are fixed choices, and both come with asserted error terms. `arb.bessel_i` is trusted as arb's certified routine.
- **S6.** The §3 numbers inherit every plug-in of 64 (42 of 48 inputs null), plus the referee's scenario edits. The design point (7.2e-9) assumes the bridge row off and GP-E. If either fails, the as-is 7.3e-11 applies, and the tail slot (7.5e-14) would need about 2^-69 and ε_top ≈ 1e-16.
- **S7.** Not addressed here and still blocking: 65 R1 (the w-frame vs physical tail), the D1-b pressure pairing, and the exterior rows. Nothing in 76 changes their status.
- **Checked:** all v1 tests still pass. The exact linearisation identity holds bit-for-bit. The pointwise continuum validation is ≤ 4e-12. The time-degree count holds.

## 6. Ledger lines proposed (for 02; not edited here)
| leaf | status | file |
|---|---|---|
| N2/Y₀ → DEFECT v2 | B1–B3 fixed plus latent B4, all with tests. Evaluation rigor PROVED. **Double precision DISPROVED for the size of the tail/core terms at the energy target: dd x̄ (Q = 110) plus 1–2 exact-residual Galerkin refinements required.** Y_tgt = 7.2e-9 (design) / 7.3e-11 (as-is); tail slot 9.9e-12 / 7.5e-14. Sandbox rows C-R, 1–2.5 min | 76 |
| 65 §3.2(a) correction | F_T = (I−Q)F via ‖F‖² − ‖QF‖², not the cleared top band (sandbox cancellation ×30) | 76 §4.3 |
| NEW | the global-core collocation residual differs from the continuum residual by O(1) (sine-map aliasing); re-measure on SE | 76 §4.4 |
