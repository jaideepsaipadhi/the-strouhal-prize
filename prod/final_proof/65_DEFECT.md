# 65 — Certifying the defect Y = ‖A·F(x̄)‖_X on the energy route

2026-09-28. This is a specification plus a working kernel. It is x̄-free: no orbit was evaluated. **02_LEAF_LEDGER.md was not edited**, and no other proof file was edited either.

**Inputs read:**
- 02, all versions: the target 1/(2·Lip·‖A‖²), working value 1e-12, current value 4.5e-12 (39, where the m slot binds).
- 19 and 26 (time tail and Fix(S)), 37 (spatial tail), 47 together with its RC-28 box, 35 (demodulation in SE r-elements), 34 (SpecSE).
- `spec_core.resid`, `rdeal_patch.py` and `resprobe_lite.py`.

**New script:** `scripts/defect_cert.py`. It contains the Stage-0/1/3 kernels, and `python3 defect_cert.py selftest` passes in 4 s. The exact 3-D Chebyshev×Fourier×Fourier product agrees with float evaluation to 1e-14 (float-limited). The sup bound, the exact Chebyshev d/dξ and ×ξ, and the exact r-dr Gram are all checked. Stages TODO-1…6 are stubs, and each points to a section below.

Labels are PROVED, COMPUTED-RIGOROUS, INDICATIVE and OPEN, as in 47.

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | Target in the defect form | Y ≤ (1−Z₀)²/(2‖A‖Lip). From 39's numbers (‖A‖ = 7.74e4, 2(L₀E² + L₁BE) = 2.22e11) this gives **Y_tgt = 3.5e-7·(1−Z₀)²**. The working value (1e-12 on ‖F‖) corresponds to 7.7e-8·(1−Z₀)² | algebra PROVED; numbers INDICATIVE (39) |
| 2 | **Main design point** | Certify Y **directly** as ‖A F‖, i.e. as a certified defect-Newton step, and **not** as ‖A‖·‖F‖_Y. Only the direct form is reachable in double precision (§4.3) | PROVED (argument) |
| 3 | Exact evaluation of F(x̄) on D | Quantise x̄ to integers·2^-Q. The rows are cleared to polynomial form (×Re·a_e²·r²). Products are exact integer 3-D convolutions over the full degree (2p+2, 2M, 2K), so there is no aliasing and no rounding (§2) | kernel COMPUTED (selftest); assembly TODO |
| 4 | Radial dealiasing | The rdeal 3/2-rule (M = 3N/2+2) is exact only after truncation back to N. The certificate needs the **full** product up to degree 2p+2, because the high half *is* F_T. `defect_cert` does this, so the rdeal patch matters only for the Newton iterate, not for the certificate (§2.3) | PROVED |
| 5 | Demodulation coefficients g′(r cos θ), g″ | These are not polynomial. Use certified Chebyshev–Fourier models plus box-wise interval remainders. **Risk:** at large r the erf kink at x₁ ≈ 4 is angularly sharp (width ≈ 1.5/r), so a global model is too expensive and box enclosures are needed (§2.4) | method PROVED; size OPEN |
| 6 | Split F = F_S + F_T | F_S = QF (core Galerkin part), F_T = (I−Q)F. With Q L²(r dr dθ)-orthogonal in the **w-frame** basis, C F_T = 0 and A F_T = L_tt⁻¹P_T F_T (§3.1) | algebra PROVED |
| 7 | Tail blocks | ‖A F_T‖_X ≤ θ_T‖F_T‖_{ℓ²L²}/(ν(1−q₂)), which is 46θ_T‖F_T‖ at q₂ = 0.3 (58θ_T with RC-28 C2). Time tail: F has \|k\| ≤ 2K_x̄ = 50 < K_GP = 287, so the GP tail content is **exactly 0** (§3.2) | PROVED given 47 §2 (and its OPEN wall/r=100 items) |
| 8 | Core part | Y_S = ‖J y‖_X with y = (QLJ)⁻¹QF. Compute y in float, then enclose it by ‖(QLJ)⁻¹‖·‖QF − QLJy‖, with the residual in exact arithmetic (§4.1) | method PROVED; ‖(QLJ)⁻¹‖ from certinv (D1-c) OPEN |
| 9 | Norms | Sup/Hölder slots: grid sampling plus an Ehlich–Zeller factor, with float error relative to ‖F‖_ℓ¹, which is small. Y0: exact polynomial antiderivative flux G. L²: exact Gram plus arb 1/r moments (§3.3) | PROVED, except that the EZ trig constant needs re-checking (R3) |
| 10 | Velocity form for Y_T | f = ∂_t ū + ū·∇ū − νΔū + ∇p̄, bounded by ‖P f‖ ≤ ‖f − ∇q‖ for any q. That needs the Stokes-operator pairing of D1-b, and a polynomial pressure p̄ computed with dd refinement (§3.4) | OPEN (depends on D1-b) |
| 11 | Exterior and transmission rows at r = 100 | Specified as an interface to EXT-XBAR. Not certifiable until the exterior x̄ exists (§3.5) | OPEN |
| 12 | Resolution and precision | x̄ can stay in double. Products are exact integers, and norms use double with a priori error. Resolution: 33's 1e-12-relative rule, N_tot ≈ 250, Np ≈ 351, K_x̄ = 25; ×1.33 each if F_T misses its budget. dd is required only for the ‖A‖·‖F‖ route (§4.3) | INDICATIVE |
| 13 | Cost | About 13 CPU-h at the 33 floor (about 35 at ×1.33). Peak about 3–4 GB per worker, **≤ 30 GB with 8 workers** (< 60 GB). The certinv norm comes on top and is budgeted in D1-c (§5) | INDICATIVE (calibrated: 1e6-coefficient 118-bit fmpz_poly product takes 11 s) |

---

## 1. What exactly is certified

NK in the radii form (01, 02 v5) requires

  **Y + Z₀r + ½‖A‖·Lip·r² < r  for some r > 0  ⟸  (1−Z₀)² > 2‖A‖·Lip·Y,**  with Y := ‖A F(x̄)‖_X.

The ledger's "residual ≤ 1/(2·Lip·‖A‖²)" is this condition with Z₀ = 0 and Y ≤ ‖A‖‖F‖_Y. 39's binding pair gives ‖A‖·Lip_eff = (L₀E² + L₁BE)/E = 1.43e6, so

  **Y_tgt = 3.5e-7·(1−Z₀)²**  (at 4.5e-12); **7.7e-8·(1−Z₀)²** (at the working 1e-12).

**Budget, as a fraction of Y_tgt:**

| component | share |
|---|---|
| Y_S (core) | ≤ 0.4 |
| Y_T (energy tail) | ≤ 0.2 |
| Y_ext + Y_Γ (exterior, transmission) | ≤ 0.3 |
| Y_coef (demodulation-model remainder) | ≤ 0.05 |
| enclosure overhead | ≤ 0.01 |
| slack | 0.04 |

Of the NK constants, **only Y** is computed here. Z₀ and Z₂ are covered by 47 §5 and D1-c.

## 2. Rigorous evaluation of F(x̄) on D (Stages 0–1)

### 2.1 x̄ is defined as a finite exact object [PROVED]
Per SE element e (r ∈ [r_a, r_b], r = a_eξ + c_e) and per harmonic |k| ≤ K, x̄ has two parts:
- the demodulated coefficients w̃ = (ψ̃, w) on T_n(ξ)·e^{imθ}, with n ≤ p_e and |m| ≤ M;
- the scalars D, Ω and Re = 65.

All of these are rounded **once** to integers·2^-Q, with Q = 110. The rounded object *is* x̄, so this rounding is not an error term.

Element maps: the 33 breakpoints (1, 1.5, 2.5, 4, 12, …, 100) give dyadic a_e and c_e. The other constants are made exact as follows:
- ν = 2/65 is cleared by multiplying the vorticity row by Re;
- Ω and D are dyadic after quantisation;
- the angular map: use **a₀ = 0** (uniform θ) for the certificate, or clear with ×Th³ (a₀ ≤ ½ costs ≤ ×8 in sup; see R6).

### 2.2 Exact projection before certification (TODO-1)
The Newton iterate satisfies wall, C¹-interface and Fix(S) rows only to about 1e-12. A jump in ψ or ∂ψ puts a δ-layer into F, which has **infinite** Y norm. So before Stage 1, x̄ is projected onto the exact constraint set, in fmpq:
- the wall rows ψ = ∂_rψ = 0 at r = 1;
- C¹ continuity of ψ and ω at the 14 interfaces;
- exact Fix(S) symmetrisation. S acts on coefficients by sign and index flips (26 §1), so this is exact.

Only the top two Chebyshev coefficients per element end are corrected, by exact 2×2 solves: T_n(±1) = (±1)ⁿ and T_n′(±1) = (±1)^{n+1}n². The correction is about 1e-12 and is part of x̄. There is one caveat. ω ∈ C¹ across interfaces is needed for the b slot (sup ϖ²W²|∇ω|). If a slot needs C², extend to C² by the same device.

### 2.3 Cleared rows and the full product (TODO-3) [PROVED]
In polar coordinates with u = ∇^⊥ψ, the rows are:
- **Poisson row, cleared:** P_c := a_e²·(r²ψ_rr + rψ_r + ψ_θθ + r²ω). In ξ, r∂_r = (r/a_e)∂_ξ, and multiplying through by a_e² makes everything polynomial.
- **Vorticity row, cleared:** V_c := Re·a_e²·[r²Ω∂_τω + r(ψ_θω_r − ψ_rω_θ)] − 2a_e²(r²ω_rr + rω_r + ω_θθ). The sign follows spec_core (adv = prod(pst, omx) − prod(psx, omt)).
- **Demodulation terms** (35 §2) add, per pair j + l = k:
  - i·l·w_l·(∇^⊥ψ̃_j·∇S) and i·j·ψ̃_j·(∇^⊥S·∇w_l), which are bilinear;
  - 2ik∇S·∇w, ik(ΔS)w and −k²|∇S|²w, which are linear.

  The index factors l and j are applied exactly before the product. The ∇S factors are coefficient models (§2.4).

**Degrees:**
- r·ψ_θ·ω_r has degree ≤ 1 + p + (p−1) = 2p. With the demodulation models of degree d_c, the maximum is **2p + 2 + d_c** in ξ, **2M + M_c** in θ, and **2K** in τ.
- Every product is computed in full by `product_cheb_fourier`. Each direction is mapped to Laurent form (T_n = (zⁿ + z⁻ⁿ)/2, stored ×2), the three are Kronecker-packed into one `fmpz_poly`, and a single exact multiplication follows.
- There is no truncation, so there is **no aliasing by construction**.
- The rdeal 3/2-rule is irrelevant to the certificate. It only makes the Newton iterate's low modes correct, i.e. makes QF small (§3.1). Without it (pre-rdeal orbits), QF carries the aliased high half and Y_S grows accordingly. That is the resprobe k = 3 wall finding.

### 2.4 Demodulation coefficients (TODO-2)
With ∇S = −g_S g′(x₁)e₁ (g_S = Ω_S/c_s = 0.514), x₁ = r cos θ, g′ = (1 + erf u)/2 and u = (x₁ − 4)/1.5, the coefficient functions are g′(r cos θ)·(cos θ, −sin θ), g″(r cos θ) and g′².

For each element × angular sector box B:
- (a) if |u| ≥ 6.6 on B, replace g′ by 0 or 1 with remainder ≤ erfc(6.6)/2 < 1e-20 (arb erf);
- (b) otherwise, use a Chebyshev(ξ) × Fourier(θ) model of degree (p_c, M_c) with a rigorous remainder (Bernstein-ellipse bound for the entire function g′, enclosed in arb on the ellipse);
- (c) boxes where (b) would need M_c > M are the kink crossings at large r (width ≈ 1.5/r rad). There the coefficient enters as a **pointwise interval** and the term becomes a non-polynomial remainder E_coef, bounded box-wise by |remainder|·sup_B|bilinear or linear factor|.

E_coef enters Y through §3.1 and §4.1 as ‖C‖_{L²→X}‖E_coef‖ + (tail factor)·‖E_coef‖. This is **OPEN in size**: w_k is small off the wake at r ≈ 100, but ψ̃_k carries the algebraic potential tail of the fluctuating lift (∼1/r). Measure it on the rdeal orbit before choosing (b) versus (c). An alternative that removes the issue is to confine the ramp to the wake sector. 35 §1.3 argued against a y-cutoff, so this would be a 35 design change.

## 3. Truncation tails and how A acts on them

### 3.1 The split [PROVED]
Let J be the certified core span, Q its Galerkin projection and C = J(QLJ)⁻¹Q (47 §5.1). Define

  **F_S := QF,  F_T := (I−Q)F,  A F = C F_S + L_tt⁻¹P_T(F_T − L C F_S).**

This uses Q² = Q, so C F_T = 0, together with 47's A = C + L_tt⁻¹P_T(I−LC).

**Requirement (NEW, for 47/D1-c).**
- J, T and Q must be defined in the **w-frame** of 35: J_k = e^{ikS}·(r-elements ⊗ Fourier) and T_k = e^{ikS}·(bubble-high ⊕ angular-high). Q must be L²(r dr dθ)-orthogonal. M_k = e^{ikS} is unitary on L², so orthogonality transfers from the w-frame, and P_T has norm 1, as 47 §2 needs.
- If J is demodulated but T is physical (47 §1 as written), J ⊕ T is not a direct sum, and neither P_T nor C F_T = 0 holds.
- **Cost of the w-frame T:** its Poincaré constant drops, because ‖∇(e^{ikS}v)‖ ≥ ‖∇v‖ − |k|g_S‖v‖. So Λ_P,k ≥ Λ_P − |k|g_S, and |k|g_S = 12.9 at k = 25 exceeds the far-element Λ_P ≈ 4 of 47 §4.2. **This must be resolved in D1** (R1).

### 3.2 The tail pieces, with bounds in x̄'s coefficients
Write x̄ = x̄_lo + x̄_top, where x̄_top is the top band n ∈ (p − b, p] or |m| ∈ (M − b, M], with b ≈ 4. F_T is then made up of:

- **(a) Radial degree p < n ≤ 2p + 2 + d_c.** These are products of the upper halves:

    ‖F_T^{rad}‖ ≤ Re·a_e²·Σ_e sup r²·(‖ψ̄_θ‖_{top}‖ω̄_r‖ + ‖ψ̄_r‖‖ω̄_θ‖_{top} + …)

  This is computed **exactly** (it is part of the exact product), not just bounded. A-priori size: ≲ C·‖x̄‖·ε_top·p²/a_e, where ε_top is the relative size of the top-band coefficients.
- **(b) Angular M < |m| ≤ 2M + M_c.** Same form, with the θ top band.
- **(c) Time K_x̄ < |k| ≤ 2K_x̄ (= 50).** These are exact, finite and part of F. A acts on them through the per-harmonic blocks at k ≤ 50, which exist in the core plan (|k| < K_GP). There is **no** GP time tail: F_k = 0 exactly for |k| > 2K_x̄. The same holds for L C F_S, which has |k| ≤ 3K_x̄ = 75 < K_GP.

**Tail block:**

  **Y_T ≤ θ_T·‖P_T(F_T − L C F_S)‖_{Y_T}/(ν(1−q₂)) ≤ θ_T(‖F_T‖ + ‖(I−Q)L C F_S‖)/(ν(1−q₂)).**

At q₂ = 0.3 and ν = 2/65 the factor is 46.4θ_T. With RC-28 C2 (q₂ ≈ 0.45) it is 58θ_T. So the budget 0.2·Y_tgt gives

  **‖F_T‖_{ℓ²L²} ≤ 1.2e-9·(1−Z₀)²/θ_T**,

or 2.7e-10·(1−Z₀)²/θ_T at the working target. θ_T > κ_ct is expected to be O(1–10). This slot is **unweighted** (no W²), so it is lenient.

The (I−Q)L C F_S term is exact-polynomial as well: L has x̄ coefficients and C F_S = J y is polynomial.

### 3.3 Norm evaluation (Stage 3) [PROVED except R3]
All inputs are exact integer coefficient arrays of a **small** function (it is a residual). So float transforms carry an a priori error ≤ u·(log₂ n + 3)·‖coeffs‖_ℓ¹, which is relative to the small ℓ¹ norm and not to the cancelled O(1) terms.

**Sup slots.**
- For Y1's f slot, sup ϖ²W²|g_k|: take the representation f = g_k, G = m = 0. That is admissible, since Y1 is an infimum over representations. So no Hölder part is needed on the Y side.
- Per element × sub-box: max over a 2×-oversampled grid, times the Ehlich–Zeller factor sec(πd/2n) per direction, plus the float error; times max_box ϖ²W². Here W² reaches about 2e4 at r ≈ 99 upstream.

**Y0 (k = 0, no pointwise slot).**
- Build an **exact** flux G with ∇·G = g₀: G_θ,m = r·g₀,m/(im) for m ≠ 0, and G_r,0 = r⁻¹∫₁^r s·g₀,₀(s)ds (exact polynomial antiderivative, element-cumulative).
- Any net wall flux goes into μm₀.
- Bound sup ϖW²|G|.

**X-side Hölder slots** (for ‖J y‖_X):

  [h]_α ≤ (2‖h‖_∞)^{1−α}(c_geo·‖∇h‖_∞)^α,  c_geo = π/2 (chord–arc on annuli), α = ¾,

with the weights inside h.

**L² (Y_T).** Parseval in θ and τ, and in r:
- exact Gram ∫T_mT_n·r dr (fmpq; `gram_r_element`);
- for the physical F = F_c/(Re·a_e²r²), rigorous moments ∫T_n r⁻³ dr, enclosed in arb.

### 3.4 Velocity form of the tail datum (TODO-4) [OPEN, tied to D1-b]
47 poses T in velocity form with data in ℓ²L². spec_core's rows are ψ–ω, so they do not give f directly. Under the Stokes-operator pairing ⟨f, A_S u⟩ (the D1-b fix of 47 §2.1), the datum is ‖P f‖, and **‖P f‖ ≤ ‖f − ∇q‖ for every q ∈ H¹**. The T functions have u·n = 0 on both circles (RC-28 C1(b)), so P is the Leray projector with u·n = 0.

Take f = ∂_t ū + (ū·∇)ū − νΔū + ∇p̄, computed exactly (cleared by r²). p̄ is a polynomial pressure: it is the float solution of the pressure Poisson problem, refined by 2–3 steps of residual correction in dd, because ∇p̄ must match to about 1e-12. Its error only enlarges the bound; it never invalidates it.

Without D1-b the −Δ pairing leaves a boundary term ∮∂_τq·ω_t. Then **no** choice of q is free, and the datum is not bounded.

### 3.5 Exterior and transmission (interface to EXT-XBAR) [OPEN]
- The exterior rows of F (Option E) need x̄_ext, which is non-polynomial (Oseenlet plus correction). Its residual is EXT-XBAR's deliverable, in the exterior Y slots.
- The transmission rows [u], [ω], [ν∂_nω] at r = 100 are traces. The interior side is an exact Fourier(θ)×Fourier(τ) polynomial, obtained by evaluating T_n(1) = 1. The exterior side comes in EXT-XBAR's representation. The same sup machinery applies in 2-D.
- These enter Y through the interface A-blocks (18 §5, 16).

## 4. The core part and the accuracy needed

### 4.1 Certified defect step (TODO-6)
1. Compute y ≈ (QLJ)⁻¹QF_S in float, using the production per-harmonic solver.
2. Quantise y and compute r_y := QF − QLJy **exactly**. QLJy is linear in y with x̄ coefficients, so the Stage-1 products apply.
3. Then

   **Y_S ≤ ‖J y‖_X + ‖J‖·‖(QLJ)⁻¹‖_{Y_S→X}·‖r_y‖_{Y_S}.**

   ‖(QLJ)⁻¹‖ is certinv's output (D1-c). Since ‖r_y‖ is about 1e-10 × ‖QF‖, the second term is negligible even at ‖(QLJ)⁻¹‖ ≈ ‖A‖ = 7.7e4.
4. Scalar rows (drag, phase, amplitude) go through the 3×3 border exactly as in PcHarmSE. They are exact polynomial functionals: the drag row is a wall integral of exact coefficients.

### 4.2 Required accuracy vs target (at Z₀ = 0.5, so ×0.25)

| quantity | requirement | where it comes from |
|---|---|---|
| Y_S = ‖J y‖_X | ≤ 3.5e-8 (4.5e-12 target); 7.7e-9 (working) | 0.4·Y_tgt |
| ‖F_T‖_ℓ²L² | ≤ 3.0e-10/θ_T (at 58θ_T); 6.6e-11/θ_T (working) | 0.2·Y_tgt |
| enclosure radius of Y | ≤ 1e-9 | 0.01·Y_tgt. Exact products make it essentially 0; the float-norm error is ~1e-16·‖F‖_ℓ¹ |
| demodulation remainder | ‖E_coef‖ ≤ 1e-13 (L² and weighted sup) | 0.05·Y_tgt/‖C‖ |

### 4.3 Double vs double-double [PROVED as an estimate]
Rounding x̄ to double perturbs F_S by about ν·p_e⁴/a_e²·u·|ω|. At the wall element (p ≈ 17, a = 0.25, |ω| ≈ 30) this is ≈ 1.3e-10, which is **×30 above 4.5e-12**.

- So **the ‖A‖·‖F‖_Y route requires dd** for x̄ and the Newton polish: residual in dd, correction solve in double, i.e. iterative refinement.
- The **direct route** does not. y = C F_S is the Newton step, and C inverts that amplification: ‖y‖ ≈ ‖δx‖_X ≈ u·‖x̄‖ ≈ 1e-14, which is far below 3.5e-8.
- Conclusion: **x̄ stays in double; F is computed exactly; norms use double with a priori error.** dd is needed only for p̄ (§3.4). Q = 110 is chosen so that dd iterates can be ingested unchanged if they exist.

### 4.4 Resolution
- The binding quantity is ‖F_T‖, which is set by x̄'s truncation, not by rounding.
- With the a priori form ‖F_T‖ ≲ C·‖x̄‖·ε_top·p²/a and ‖x̄‖ ≈ 30, a relative top-band decay of ε_top ≈ 1e-12 gives ‖F_T‖ ≈ 1e-10 to 1e-9 at the wall element. That is at or above the budget for θ_T ≳ 1.
- **Plan:** use 33's floor (N_tot 250 over 15 elements, Np 351, K_x̄ = 25, counting rule 1e-12) and measure ‖F_T‖ with `defect_cert`. If it is over budget, go to ε_top ≈ 1e-14, which is about ×1.2–1.33 per direction: N_tot ≈ 330, Np ≈ 470, K_x̄ ≈ 33.
- This must stay under 33's stop condition (N_tot > 400 or Np > 500).
- Before any of this, the orbit must satisfy the resprobe pass criteria (k = 3 wall Poisson ≲ 1e-2). The N72 orbit's continuum residual is about 1e-3 to 1e-2 (02 v13), i.e. **10⁷× over**.

## 5. Cost (≤ 60 GB)

Calibration: `fmpz_poly` multiplication of two 1e6-coefficient, 118-bit polynomials takes **11 s** (sandbox, 1 core). Cost scales as n log n.

**Per element at the floor.**
- Output box (2p+3)(4M+1)(4K+1) = 37·701·101 = 2.6e6 slots, so about 35 s per real product.
- Complex products use 3 real products (Gauss).
- The count is about 12 bilinear/coefficient products (vorticity row, demodulation terms, Poisson), about 8 more for velocity-form f, and about 8 more for QLJy.
- That is ≈ 28 × 3 × 35 s ≈ 50 min per element.

| stage | CPU-h (floor / ×1.33) | peak memory |
|---|---|---|
| 0 exact projection (fmpq) | < 0.1 | < 1 GB |
| 1 exact products, 15 elements (Fix(S) halves the harmonics) | 12.5 / 33 | 3–4 GB per worker (packed 2.6e6·256 bit ≈ 85 MB ×2 inputs + FFT workspace + Python-int packing ≈ 1 GB) |
| 2 moments, Gram, demodulation models (arb) | ≈ 0.5 | < 1 GB |
| 3 norms (float FFT sampling, 2× oversampled) | ≈ 0.3 | 2–6 GB |
| 4 float solve y (existing per-harmonic solver) | as in production | ≤ 26 GB (N96 figure, 02) |
| **total** | **≈ 13 / 35** | **≤ 30 GB at 8 workers; ≈ 26 GB serial, set by stage 4** |

- Not included: certinv's ‖(QLJ)⁻¹‖ and κ_ct (D1-c). Those dominate the whole project (47 §4.2: 1.6e3–5.2e3 fine-element h) and are needed anyway for Z₀.
- A faster variant exists: split each 110-bit coefficient into 5 slices (Ozaki scheme) with exact-rounded float FFTs. It needs an error-free rounding proof and is not needed at this cost.

**Run command (pod), once TODO-1…6 are filled in:**
```
cd /root/cyl/prod/final_proof/scripts && python3 -u defect_cert.py run /workspace/<orbit>_dd.npz --Q 110 --out defect.json | tee defect.log
```

## 6. Self-referee (adversarial)

- **R1 (serious, NEW).** w-frame T versus 47's physical T. Pairing 35's demodulated core with 47's physical tail breaks the direct sum and P_T's norm 1. Moving T to the w-frame costs Poincaré |k|g_S (12.9 at k = 25), which is larger than the far-element Λ_P ≈ 4. Two options:
  - the tail uses the physical frame and the core is **not** demodulated (35's resolution gain is lost for J, but kept for storing x̄); then x̄ ∉ J, C F_T ≠ 0, and the κ_T := ‖C‖_{L²→X} term enters Y_T;
  - or re-size Λ_P,k ≥ Λ_P + |k|g_S in the far elements.

  **This must be decided in D1 before TODO-5.**
- **R2.** Collocation vs Galerkin. The production Newton is collocation, so its QF ≠ 0 at about the size of F_T (the aliased half). That is fine here, because Y_S = ‖C QF‖ is computed and not assumed zero. But a Galerkin polish (one exact-residual step in Q form) would make Y_S negligible, and is recommended.
- **R3.** The Ehlich–Zeller constants. The algebraic sec(πd/2n) form is standard. The trig factor 1/cos(πM/n_t) in `sup_bound_tensor` is used as stated and **must be checked against the literature** (or replaced by the provable bound sup ≤ grid max + h·‖∂P‖_ℓ¹·π/2). The selftest only checks that the bound exceeds a dense sample.
- **R4.** The pressure. §3.4's bound needs the Stokes-operator pairing (D1-b). Under the −Δ pairing as written in 47 §2.1, the tail datum is **not** controlled by any computable quantity. This is flagged, not solved.
- **R5.** E_coef size is unmeasured (§2.4 (c)). If ψ̃_k's 1/r potential tail makes it exceed 1e-13 at the kink boxes, 35's ramp needs a sector confinement (a design change to 35).
- **R6.** The angular map. a₀ > 0 makes rows rational in φ. Clearing by Th³ is exact, but it scales sup bounds by up to (1−a₀)⁻³ = 8. Use a₀ = 0 for the certificate if 34's resolution permits; otherwise the ×8 is taken from the Y_S budget.
- **R7.** The budget shares in §1 are choices, not derived. Y_ext + Y_Γ is unknown until EXT-XBAR exists and may dominate.
- **R8.** The cost estimate extrapolates one timing, from 1e6 to 2.6e6 coefficients, and ignores Python packing overhead, which measured ≈ 0.6× of the multiply time. INDICATIVE only.
- **Checked:**
  - the product kernel is exact: integer arithmetic, full degree, Kronecker padding D_i = a_i + b_i − 1 excludes wrap-around;
  - the x4 bookkeeping of the Laurent maps (selftest);
  - the Gram closed form (selftest, 5/8);
  - the time tail is exactly zero above 2K_x̄ (degree count);
  - the Y1 representation f = g_k is admissible (Y1 is an infimum over representations).

## 7. Ledger lines proposed (for 02; not edited here)
| leaf | status | file |
|---|---|---|
| N2/Y₀ → DEFECT | Specified as a direct ‖A F‖ certificate. Double x̄ + exact integer products + certified defect step. Y_tgt = 3.5e-7(1−Z₀)². Kernel selftested. Cost ≈ 13–35 CPU-h, ≤ 30 GB | 65 |
| NEW R1 | w-frame vs physical tail T: decide in D1 (Poincaré loss \|k\|g_S) | 65 §3.1 |
| NEW R4 | the energy-tail datum needs the Stokes pairing (D1-b) and a polynomial pressure | 65 §3.4 |
| NEW R5 | size of the demodulation coefficient remainder at the large-r kink | 65 §2.4 |
