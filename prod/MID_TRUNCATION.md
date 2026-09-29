# MID_TRUNCATION: truncation lemmas, from the finite spectral certificate to the continuum operator (middle item mid-trunc, prefix mid_tr_)

This file is pure mathematics. The only computation was mid_tr_check.py, which ran in a few seconds. It does two things:
- a sympy check that the cleared operators have trig-polynomial coefficients (§2);
- evaluation of closed-form decay constants (§2, §3).

No MORNING_RUNS entry is proposed. No small computation is certain to close a gap here. What remains is a new build of the matrix (§6), not a check.

Tags: PROVED, GIVEN (input from other items), INDICATIVE, MISSING.

The file builds on the following, which it does not redo:
- ASM_SCHUR §1: block inverse; θ = G·d·c; the band P_b.
- ASM_THEOREM §8–9: graph norm; div-form k = 0; Lip(DF) ≤ 1.
- MID_NORMS: algebra constants.
- MID_LEMMA1 and MID_COERCIVE: the tail inverse d.

The discretization is the one in spec_core.py:
- ξ = ln r ∈ [0, L], L = ln R, Chebyshev in ξ;
- φ Fourier, with the wake map θ = φ − a(ξ) sin φ, a = 1 − δ, δ = ¼ e^{−ξ/2} = ¼ r^{−1/2};
- τ = Ωt Fourier, with harmonics |k| ≤ K.

---

## 0. Coefficient spaces (the setting for every lemma)

Write u = Σ u_{k,n,m} e^{ikτ} T_n(x) e^{imφ}, where x ∈ [−1, 1] is the affine image of ξ. Use the weighted ℓ¹ norm

  ‖u‖_ρ = Σ |u_{k,n,m}| ρ_t^{|k|} ρ_x^{n} ρ_φ^{|m|},  with all ρ ≥ 1.

**Lemma 0.1 [PROVED].** ℓ¹_ρ is a Banach algebra with constant 1.

*Proof.* The Fourier case is the weighted Wiener algebra. For Chebyshev, T_nT_m = ½(T_{n+m} + T_{|n−m|}) and ρ^{|n−m|} ≤ ρ^{n+m}. ∎

The embedding ℓ¹_ρ ↪ C⁰ has constant 1, because |T_n| ≤ 1 and |e^{i·}| = 1. It links these spaces to the weighted sup spaces of MID_NORMS in the direction X ↪ sup.

**Lemma 0.2 (interpolation is a contraction) [PROVED].** Let I_N be CGL interpolation in x, or trigonometric interpolation on an odd grid in φ or τ. Then I_N is a projection with ‖I_N‖_{ℓ¹_ρ → ℓ¹_ρ} ≤ 1 for ρ ≥ 1.

*Proof.* By the aliasing identities:
- Fourier: c̃_m = Σ_j c_{m+jN}, and |m| ≤ |m + jN| for the representative.
- Chebyshev on CGL: T_{2jN ± n} ≡ T_n at the nodes.

Each coefficient therefore lands on exactly one lower-or-equal index. ∎

**Corollary 0.3 (aliasing bound).** ‖u − I_N u‖_ρ ≤ 2‖(I − P_N)u‖_ρ, where P_N is the Galerkin (coefficient-truncation) projection.

---

## 1. Harmonic truncation in time (Lemma T1) [PROVED]

Let x̄ have harmonics |k| ≤ K. Its linear part is harmonic-diagonal. The only nonlinearity is the bilinear B(u, v) = J(ψ_u, ω_v), which is a convolution in k. So:

  **F(x̄) = P_K F(x̄) + R_K,  R_K = Σ_{K<|k|≤2K} e^{ikτ} Σ_{j+l=k, |j|,|l|≤K} J(ψ̄_j, ω̄_l).**

R_K has **finitely many** terms (|k| ≤ 2K). Nothing is omitted: the continuum residual is carried exactly by 2K + 1 harmonics. The same holds for the boundary, drag, phase and amplitude rows, which are linear in the harmonics or scalar. They contribute nothing at |k| > K.

In the Wiener norm, with Lemma 0.1 applied harmonic by harmonic:

  ‖R_K‖ ≤ Σ_{K<|j+l|≤2K} ρ_t^{|j+l|} ‖J(ψ̄_j, ω̄_l)‖ ≤ Σ_{K<|j+l|} ρ_t^{|j|+|l|} ‖∇ψ̄_j‖ ‖∇ω̄_l‖.

This is a rigorous, finite, bilinear evaluation of the coefficients. It closes ASM N2d as a *formula*. The number itself is MISSING and needs the spectral x̄.

**Dealiasing check [PROVED].** The spec_ grid has N_T = 2K + 1 points in τ, padded by 3/2 to ⌈3(2K+1)/2⌉ ≥ 3K + 2 points. Quadratic products of degree-K trig polynomials are therefore alias-free on P_K. The computed P_K-part of the τ-convolution is exact, up to the φ/ξ aliasing treated in §2. R_K is discarded by `_trunc`, so it must be computed separately by the residual script.

Indicative size: |ω̄_{K}|/|ω̄_{K−1}| ≈ 0.15 (ROUTE_B_RESIDUAL), so ‖R_K‖ is of order |v̄_{K/2}|². [INDICATIVE]

---

## 2. Clearing the metric: exact φ-bandwidth (Lemma T2) [PROVED; sympy-checked]

Two features stop the problem from being banded:
- the map puts 1/Th in the coefficients, with Th = 1 − a cos φ;
- the metric factor c = a′ sin φ / Th (a₁ in the code) appears.

1/Th is **not** band-limited. Its Fourier series is exact:

  1/Th = (1 − a²)^{−1/2} (1 + 2 Σ_{m≥1} β^m cos mφ),  β = (1 − √(1 − a²))/a = e^{−α},  α = arccosh(1/a).

The decay is slow at large r (mid_tr_check.py):

| r | a | β | strip α | amplitude | m for 1e−10 |
|---|---|---|---|---|---|
| 1 | 0.750 | 0.451 | 0.795 | 1.51 | 30 |
| 25 | 0.950 | 0.724 | 0.323 | 3.20 | 77 |
| 100 | 0.975 | 0.798 | 0.226 | 4.50 | 112 |

1/Th² and 1/Th³ decay at the same rate, with m and m² prefactors. With the pointwise multiplication by 1/Th that spec_core now uses, the φ-aliasing error therefore needs about 110 φ-modes at r = 100 before it reaches 1e−10.

**Lemma T2.** Define the cleared rows:
- F̃_ω = e^{2ξ} Th³ · (ω-equation);
- F̃_ψ = Th³ · (r²(Δψ + ω)).

Then, as operators in φ:
- Th³(D_ξt² + D_θ²) and Th²·J have trig-polynomial coefficients. sympy confirms the denominator is 1 in both cases.
- Th³ J and Th³ e^{2ξ}∂_τ have φ-degree ≤ 3.
- Consequently, the linear part L̃₀ has φ-bandwidth ≤ 3.
- DF̃(x̄) has φ-bandwidth ≤ M̄ + 3, where M̄ is the φ-degree of x̄.

Th ≥ δ(ξ) > 0, so F̃ = 0 ⇔ F = 0 on 1 ≤ r ≤ R. The boundary rows (wall, DtN, drag, phase, amplitude) are not multiplied. NK can be run on F̃ directly:
- Lip(DF̃) ≤ ‖Th³‖·Lip(DF) ≤ (1 + a ρ_φ)³ in ℓ¹_ρ.
- For the ω rows, the r² factor is already part of the Y weight.

**This is a design choice for nk_/spec_.** In the uncleared form, the band P_b of ASM_SCHUR is not exact in φ. The off-band blocks then carry a β^{|m−m′|} tail with β up to 0.80.

**ξ-direction.** The ξ coefficients a(ξ), a′(ξ) and e^{±2ξ} are entire. Their Chebyshev coefficients satisfy |ĉ_n(e^{L(1−x)})| = 2e^L I_n(L) ≤ 2e^L (L/2)^n e^{L²/4}/n!. At L = ln 100:

| n | bound |
|---|---|
| 20 | 2.9e−7 |
| 25 | 2.9e−12 |
| 30 | 1.1e−17 |
| 35 | 1.8e−23 |

The a(ξ) terms have the same form with L/2 in place of L, so they are smaller. Replace each coefficient by its degree-n_c Chebyshev truncation. The remainder E_coef is a multiplication operator with ‖E_coef‖ ≤ ε_c = Σ_{n>n_c} |ĉ_n|. In the graph norm, the derivatives it multiplies are bounded by ‖x‖_X. **[PROVED]**

---

## 3. Galerkin projection of DF and the off-diagonal blocks (Lemma T3, the bandwidth argument)

The spatial cut must be Galerkin in a basis in which differentiation is banded. Plain Chebyshev T_n does not qualify, because ∂_x T_n has components on all lower T_m. The fix is the ultraspherical representation:
- The domain is T-coefficients.
- The range of the second-order rows is C^{(2)}-coefficients.
- The operators are d/dx T_n = n C^{(1)}_{n−1}, d/dx C^{(1)}_n = 2C^{(2)}_{n−1}, with the conversions T_n = ½(C^{(1)}_n − C^{(1)}_{n−2}) and C^{(1)}_n = (C^{(2)}_n − C^{(2)}_{n−2})/(n+1).
- Multiplication by a degree-d polynomial is banded with bandwidth d in C^{(λ)}.

All of these are banded. Differentiation of the Fourier directions (∂_φ, ∂_τ) is diagonal.

Let P be the Galerkin projection onto |k| < k₀, n ≤ N, |m| ≤ M (plus Ω and D), and Q = I − P. Let DF̃_c be DF̃(x̄) with the coefficients truncated at degree n_c.

**Lemma T3 [PROVED].**
1. **Time.** QDF̃P has range only in k₀ ≤ |k| ≤ k₀ − 1 + K. PDF̃Q sees only k₀ ≤ |k| ≤ k₀ − 1 + K in its domain. The bandwidth is exactly K (quadratic F, x̄ of degree K), with no tail.
2. **φ.** After clearing (Lemma T2), the bandwidth is exactly b_φ = M̄ + 3.
3. **ξ.** For DF̃_c, the bandwidth is b_ξ = max(N̄, n_c) + 2 in the (T → C^{(2)}) representation. The +2 accounts for the conversion and differentiation shifts.
4. Hence DF̃ = DF̃_c + E_coef, and for DF̃_c:
   - ℬ = PDF̃_cQ = P_b DF̃_c Q_b;
   - 𝒞 = QDF̃_cP = Q_b DF̃_c P_b.

   Here P_b and Q_b are the bands of width (K, b_φ, b_ξ) on each side of the cut. **Both ℬ and 𝒞 are finite matrices.**
5. **Consequences for ASM_SCHUR.**
   - c = ‖𝒞‖ and b = ‖ℬ‖ (between the weighted spaces) are *finite matrix norms*. They can be computed rigorously from x̄. In ℓ¹-type norms they are the max column sum. They replace the INDICATIVE c ≈ b ≈ 2.4. ASM_SCHUR §2 (c is O(v̄₁), not tail-small) is confirmed, because the band entries are v̄_j coefficients.
   - The band P_b in G = ‖𝒜⁻¹P_bℬ‖ is exact, so g_B = ‖𝒜⁻¹P_b‖ is a finite computation.
   - The entries of ℬ grow like νn (from ∂²) and |k|Ω. They are bounded only when X carries the graph weight (n²ρ^n, |k|ρ^{|k|}). This is consistent with ASM §8.2.

---

## 4. Finite certificate ⇒ continuum operator (Theorem T4) [PROVED, given inputs]

Let A_N := P DF̃_c P be the finite matrix. Suppose the following are verified (interval arithmetic):
- (i) an approximate inverse Ã with ‖I − ÃA_N‖ ≤ δ_fin < 1;
- (ii) g̃ := ‖ÃP_b‖;
- (iii) the band norms b = ‖P_b DF̃_c Q_b‖ and c = ‖Q_b DF̃_c P_b‖.

Take the named inputs:
- ε_c from Lemma T2;
- d ≥ ‖(QDF̃Q)⁻¹‖, GIVEN by MID_LEMMA1 / MID_COERCIVE on the time and space tails, applied to the cleared operator. Multiplying by Th³ rescales their constants by ≤ (1+a)³/δ_min³ **unless** the tail lemmas are re-proved for F̃. This is **MISSING**, see §6.
- η_ext for r > R (ASM_SCHUR §4).

Set

  a_N = ‖Ã‖/(1 − δ_fin),  a = a_N/(1 − a_N(ε_c + η_ext)),  g_B = g̃/(1 − δ_fin)/(1 − a_N(ε_c + η_ext)),
  c′ = c + ε_c,  b′ = b + ε_c,  θ = g_B·b′·d·c′ (for the Q ← P part, use ‖E_coef‖ in place of the band restriction).

If a_N(ε_c + η_ext) < 1 and θ < 1, then DF̃(x̄): X → Y is invertible. Its inverse obeys the ASM_SCHUR §1/§5 master formula, with a, g_B, b′, c′ and d as above.

*Proof.*
1. By Lemma T3, DF̃ = [[A_N + P E P, ℬ + P E Q], [𝒞 + Q E P, QDF̃Q]], with E = E_coef + exterior defect and ‖E‖ ≤ ε_c + η_ext.
2. Neumann on A_N using (i) gives a_N. A second Neumann step for PEP gives a.
3. The band identity ℬ = P_b ℬ gives G ≤ g_B b′.
4. The ASM_SCHUR §1 algebra then yields B₀. The graph-norm lift and Kantorovich give (CLOSE) B²‖F̃(x̄)‖ ≤ ½. ∎

**Residual [PROVED].** F̃(x̄) = F̃_c(x̄) + E_coef(x̄), where:
- F̃_c(x̄) is a *finite* polynomial object, with harmonics ≤ 2K (Lemma T1), φ-degree ≤ 2M̄ + 3 and ξ-degree ≤ 2N̄ + n_c + 2;
- ‖E_coef(x̄)‖ ≤ ε_c(‖x̄‖ + ‖x̄‖²).

So ‖F̃(x̄)‖_Y is a finite interval computation plus ε_c terms. No aliasing estimate is needed. With the uncleared, collocated form, the corresponding aliasing term would be 2‖(I − P)F(x̄)‖ by Corollary 0.3, and it would carry the β^m tail.

---

## 5. Key numbers

| quantity | value | status |
|---|---|---|
| φ-bandwidth, cleared linear part | 3 (DF̃: M̄ + 3) | PROVED, sympy |
| time bandwidth of DF | K (exact) | PROVED |
| 1/Th Fourier decay β at r = 100 | 0.798 (≈ 112 modes to reach 1e−10) | PROVED, closed form |
| Chebyshev tail of e^{2ξ}, L = ln 100, at n = 30 | ≤ 1.1e−17 | PROVED bound |
| ℓ¹_ρ algebra constant; ‖I_N‖ | 1; ≤ 1 | PROVED |
| b, c, g_B, R_K, ε_c at the actual x̄ | — | MISSING (need the new matrix build) |

---

## 6. What remains

1. **Coefficient-space build (forward team).** A_N must be built in the T→C^{(2)} ultraspherical × Fourier Galerkin form of the cleared F̃. The CGL collocation of spec_core is not suitable: its P/Q split is not Galerkin, and the ξ-derivative blocks are not banded. The same build must output ‖Ã‖, δ_fin, g̃, b, c, ‖R_K‖ and ε_c. This is a build, not a small check, so no MORNING_RUNS entry is made.
2. **Tail lemmas for F̃ (middle team).** MID_LEMMA1 and MID_COERCIVE are proved for F, not for Th³-scaled F. The positive weight e^{2ξ}Th³ can be moved into the test function (energy tested with Th^{−3}e^{−2ξ}q), which produces commutator terms |∇(Th³)|/Th³ ≲ 3a/δ ~ 120 at r = 100. That spoils k₀. **Recommended split:** use the cleared form only on P ⊕ band and on the residual, and keep the uncleared F on Q. The two agree as equations but not as operators, so the off-diagonal blocks must then be computed for the mixed scaling DF̃ = diag(S_P, S_Q)·DF. **This is not written out yet: MISSING.**
3. **Norm transfer.** ℓ¹_ρ (certificate) must be linked to the H¹/L² tail norm (d) and the weighted-sup/div k = 0 norms (ASM). These are the constants E_ts and E_st of ASM_SCHUR §3, and they remain MISSING. Only ℓ¹ ↪ sup (constant 1) is proved here.
