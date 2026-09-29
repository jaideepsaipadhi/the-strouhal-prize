# Group A — the exterior / mean-flow block: consolidated statement and proof (Sept 26)
Sources: A_EXTERIOR_DISSOLVE.md, A2_FARWAKE.md. Constants: D = 1.52, ν = 0.0431, Ω = 0.357, free stream 1. [Referee-3 patch: ν = 0.0431 is Re_c ≈ 46.4 (NIGHT_LOG l.33); at Re = 50 with radius 1 the project convention is ν = 2/Re = 0.04 (mid_k0x_OSEEN, frb_BUDGET, GALDI_B, spec_core). Use ν = 0.04, A = 2.14392. Numbers below that use 0.0431 are superseded by the ν = 0.04 values given in Referee report 3.]

## Theorem A
Let R₀ = 200. The k = 0 (time-mean) block of DF(x̄), restricted to the exterior r > R₀ and bordered by the momentum-flux unknown Q, is invertible from the flux-form data space Y₀ to X₀. Its inverse is bounded by
  ‖L₀⁻¹‖ ≤ ‖L_int⁻¹‖ · (1 + C_tr·Γ(R₀)) / (|s|·(1 − ε_ell)),
where:
- Γ(R₀) = exp(A·c_M·C_B/√R₀) ≈ 5.5 is the far-wake amplification (A2);
- ε_ell < 1 is the elliptic-correction norm (A2 step 5);
- s is the border scalar (A1);
- C_tr ≤ 1 is the ring trace constant.

## A1 — bordering by the momentum flux
The unknowns are (v_int, Q), with the equation Q − D − Φ_nl(R₀) = 0. For the block [[L_int, b],[ℓ, 1]], the Schur scalar is s = 1 − ℓ(L_int⁻¹ b). If s ≠ 0, then
  ‖bordered⁻¹‖ ≤ ‖L_int⁻¹‖ + (1 + ‖ℓ‖‖L_int⁻¹‖)(1 + ‖L_int⁻¹‖‖b‖)/|s|   [referee patch: the leading ‖L_int⁻¹‖ term was missing; it comes from the (1,1) entry L⁻¹ + L⁻¹b s⁻¹ ℓL⁻¹].
Input needed: one extra solve L_int⁻¹ b and an interval enclosure of s.

## A3 — flux correction δ_P
Integrating the time-averaged momentum equation over the annulus R₀ < r < R gives, exactly:
  Q(R) = D + Φ_nl(R),  Φ_nl(R) = ∮_{r=R} ⟨ṽ⊗ṽ⟩·n ds.
For ū₀ = e₁ + w, the quadratic part of the flux is ∮ w⊗w. Take the far-wake deficit w₁ = A x^{−1/2} e^{−y²/(4νx)} with A = D/√(4πν) = 2.065, normalized so that ∫w₁ dy = D. Then
  ∫w₁² dy = A²·√(2πνx)/x = D²/(2√(2πνR)).
Values: 0.444 (R = 25), 0.314 (50), 0.222 (100), 0.157 (200).
Φ_nl(R) ≲ A₁(R)²√(νR), and it decays exponentially with length 1/(2νΩ²) ≈ 91.
Hence δ_P(R) ≤ D²/(2√(2πνR)) + Φ_nl(R) + cross terms with w_rem = ū₀ − e₁ − D·E_drag.

## A2 — the far-wake inverse (causality, not smallness)
**Step 1 (why contraction fails).** In the wake, W² ≍ r. The quadratic flux data ≍ W⁻² ≍ r⁻¹, and with an isotropic kernel bound |∇E| ≲ W⁻² the convolution grows like log. This is the 2-D steady-Oseen criticality. The anisotropic bound (∂_xE ≲ W⁻² r^{−1/2}, transverse velocity ≍ r⁻¹) removes the log, but a contraction about Oseen still has factor ≈ 3.1 / 2.1 / 1.2 at R₀ = 25 / 100 / 200 (model quadrature, indicative). The principal part must therefore include the wake.

**Step 2 (parabolic far-wake linearization).** Let u = 1 − U_x (deficit), with continuity V_y = u_x. The boundary-layer part of the steady equations is
  u_x − ν u_yy = u u_x − V u_y   [referee patch: sign of the V-term; = (u²)_x − (Vu)_y, V → 0 as y → −∞].
Linearize about u₀ = A x^{−1/2} G(η), G = e^{−η²/4}, η = y/√(νx):
  u′_x − ν u′_yy = u₀u′_x + u′u₀_x − V₀u′_y − V′u₀_y,  V₀ = −(A√ν/2) x⁻¹ ηG,  V′ = √ν x⁻¹[∫_{−∞}^η ∂_τ f − ηf/2].

**Step 3 (similarity variables).** Set τ = ln x and u′ = x^{−1/2} f(τ, η). The left side becomes ∂_τ f − L f with
  L = ∂_η² + (η/2)∂_η + ½  (Ornstein–Uhlenbeck, on H = L²(e^{η²/4}dη)).
- The eigenfunctions are φ_n = ∂_η^n G, with eigenvalues −n/2.
- The zero mode of L is G; ∫Lf dη = 0. [Referee patch:] the exactly conserved quantity of the linearized equation is ∫(1 − 2A e^{−τ/2}G) f dη (linearized momentum flux ∫U(1−U)dy), not ∫f dη; the two agree only to leading order. It is this quantity that the A1 border fixes.
- [Referee derivation] With the corrected step 2, the transport terms ∓(A/2)e^{−τ/2}ηG f_η cancel exactly and the full right side is
  A e^{−τ/2} M f,  M f = −G f + G ∂_τ f − G′ ∫_{−∞}^η ∂_τ f dη′.
  M contains NO η-derivative of f, and has TWO ∂_τ terms (local and nonlocal).

The right side is A e^{−τ/2} M f. The part of it with ∂_τ f, namely A e^{−τ/2} G ∂_τ f, is moved to the left side. It is invertible there because A/√R₀ < 1 (R₀ > 4.3), at the cost of a factor (1 − A/√R₀)⁻¹.

**Step 4 (semigroup bounds).**
- ‖φ_n‖²_H = 2^{−n}·√2·√(2π)·n!, so ∂ maps φ_n → φ_{n+1} with norm ratio √((n+1)/2).
- ‖e^{τL}‖ ≤ e^{−τ/2} on the flux-free complement.
- ‖e^{τL}∂‖ = sup_{n≥0} √((n+1)/2) e^{−(n+1)τ/2} ≤ (1/√2) e^{−τ/2}(1 − e^{−τ})^{−1/2}. The constant 1/√2 is sharp.
- The coefficients of M are closed-form Gaussian sups: sup G = 1, sup|ηG/2| = sup|G′| = 1/√(2e) = 0.429. The nonlocal V-term contributes (∫G² e^{η²/4})^{1/2} = (∫e^{−η²/4})^{1/2} = (2√π)^{1/2} = 1.883.
- Hence c_M ≤ [ (1/√2)(1 + 2·0.429) + 1.883·0.429 ] / (1 − A/√R₀).

**Step 5 (Duhamel + Gronwall).**
  ‖f(τ)‖ ≤ ‖f(τ₀)‖ + ∫_{τ₀}^{τ} A c_M e^{−s/2}(1 − e^{−(τ−s)})^{−1/2}‖f(s)‖ ds + C‖g‖.
The kernel integral is ≤ C_B e^{−τ₀/2}, with
  C_B = ∫₀¹(1 − e^{−t})^{−1/2}dt + 2(1 − e^{−1})^{−1/2} = 4.686.
So Γ(R₀) = exp(A c_M C_B/√R₀):

| R₀ | c_M | Γ(R₀) |
|---|---|---|
| 50 | 3.00 | 61 |
| 100 | 2.68 | 13.3 |
| 200 | 2.49 | 5.5 |
| 400 | 2.37 | 3.2 |

**Step 6 (elliptic corrections, off-wake region).**
- ν∂_x²: relative size ν/x.
- Streamwise pressure: relative size A/√x (a Gaussian moment).
- Potential off-wake flow: |∇| ≲ r⁻².
- All are subcritical: ε_ell ≤ Γ(R₀)(C₁ν/R₀ + C₂A/√R₀). The estimate < 0.3 at R₀ = 200 is still to be made rigorous (C₂ is a closed-form moment).

**Step 7 (matching and embedding).**
- Interface data: f(τ₀) = trace of v_int, with C_tr ≤ 1 in the X norm.
- The exterior feeds back into the interior only through the elliptic terms of step 6.
- Embedding: sup W|u′| ≍ sup|f|. Agmon gives sup|f| ≤ (‖f‖_H‖f′‖_H)^{1/2}, since the weight is ≥ 1; the OU smoothing controls ‖f′‖.
- Wake forcing is Gaussian-localized, so it lies in H. The algebraic off-wake part goes to step 6.

## Open items
(a) A line-by-line derivation of M's coefficients from step 2.
(b) The pressure moment C₂ and a rigorous ε_ell.
(c) Interval enclosures of s and Φ_nl(R₀) (need x̄).
(d) Scope: this is the k = 0 block only. The k ≥ 1 harmonics decay exponentially in the wake (Lemma 2′).

## Referee report (adversarial, purely mathematical; Sept 25)

**Verified correct**
- A3: A = D/√(4πν) = 2.065; ∫w₁dy = D; ∫w₁²dy = A²√(2πν)/√x = D²/(2√(2πνR)); values 0.444/0.314/0.222/0.157 are correct. 1/(2νΩ²) = 91 is arithmetically correct (the decay claim itself is heuristic).
- Step 3 LHS: with u′ = x^{−1/2}f(ln x, y/√(νx)), x^{3/2}(u′_x − νu′_yy) = f_τ − f_ηη − (η/2)f_η − f/2. So L = ∂² + (η/2)∂ + ½ exactly (checked with sympy). L − ½ = e^{−η²/4}∂(e^{η²/4}∂) is self-adjoint on H. L∂ = ∂L − ½∂, so φ_n = ∂ⁿG has eigenvalue −n/2.
- Step 4: ‖φ_n‖²_H = 2^{−n}√2√(2π)n! (checked by quadrature for n ≤ 4). The ratio is √((n+1)/2). ‖e^{τL}∂‖ = sup_{m≥1}√(m/2)e^{−mτ/2} ≤ (1/√2)e^{−τ/2}(1−e^{−τ})^{−1/2}, because mq^{m−1}(1−q) ≤ 1 − q^m. The constant is sharp as τ→∞. The values 1/√(2e) = 0.429 and (2√π)^{1/2} = 1.883 are right. The c_M column matches its formula: [0.7071·1.858 + 1.883·0.429] = 2.1215, divided by (1 − A/√R₀).
- C_B = ∫₀¹(1−e^{−t})^{−1/2}dt + 2(1−e^{−1})^{−1/2} = 4.6856. The kernel bound ∫K ≤ C_B e^{−τ₀/2} is valid.
- Agmon (step 7): in 1-D, sup f² ≤ ‖f‖‖f′‖. The weight is ≥ 1, so the claim is fine.
- R₀ > A² = 4.26 for the local ∂_τ term: correct as far as it goes.

**Findings**
1. SMALL (patched), A1: the bordered-inverse bound omitted the ‖L_int⁻¹‖ term that comes from the (1,1) block.
2. SMALL (patched), step 2: sign error. The deficit equation is u_x − νu_yy = uu_x − Vu_y. Its linearization has −V₀u′_y − V′u′₀_y.
3. SMALL (patched), step 3: the zero-mode statement was wrong. The conserved quantity is ∫(1 − 2Ae^{−τ/2}G)f, not ∫f.
4. NEEDS-FIX, steps 3–5, the core of A2: M was never derived (open item (a)), and the M actually implied by step 2 differs from the one c_M assumes. The exact form is M f = −Gf + G∂_τf − G′∫_{−∞}^η ∂_τf.
   (i) There is no ∂_η term, so the factor (1/√2)(1+2·0.429) and the singular kernel e^{τL}∂ do not correspond to anything.
   (ii) The nonlocal ∂_τ term G′∫^η ∂_τ f is ignored. The left operator is I − εT with Tf = Gf − G′∫^η f and ε = Ae^{−τ/2}. Its invertibility needs ε‖T‖_H < 1, not A/√R₀ < 1.
   (iii) Inverting (I − εT) turns the principal part into (I − εT)⁻¹L, which is an unbounded perturbation εT(I−εT)⁻¹L of L. The Duhamel inequality of step 5 is therefore not the correct inequality.
   Consequence: c_M, Γ(R₀), and the "≈5.5" in Theorem A are unsupported.
5. NEEDS-FIX, step 5 (Gronwall): even granting the inequality, κ = A c_M C_B/√R₀ = 1.70 at R₀ = 200, which is > 1. For a singular Volterra kernel, exp(κ) does not follow from ∫K ≤ κ alone: the Neumann series only gives Σκⁿ, which diverges for κ > 1. A Henry-type singular Gronwall lemma is required, and it gives a Mittag-Leffler constant instead.
6. NEEDS-FIX, Theorem A: the displayed bound is not what A1 gives, because the ‖b‖ and ‖ℓ‖ factors and the additive term are missing. Its composition with the exterior (1 + C_tr Γ)/(1 − ε_ell) is asserted, not derived. ε_ell < 1 (step 6), the enclosure of s, and C_tr ≤ 1 are all unproved. The theorem is stated as proved but is conditional.
7. SMALL / NOTE: the step 1 contraction factors, the step 6 relative sizes, and the claim that Φ_nl decays exponentially are indicative only. They are labelled that way and are acceptable as heuristics. The boundary condition for V′ (from −∞ versus a symmetry condition at η = 0) must be fixed consistently with the border.

**Repair plan for 4–5.** Put h = (I − εT)f. Using ε′ = −ε/2, this gives h_τ = Lf − εGf − (ε/2)Tf. Do an H-energy estimate on the complement of the conserved mode rather than Duhamel:
- The spectral gap is ⟨−Lh, h⟩ ≥ ½‖h‖² + ‖h′‖²_H on the flux-free part.
- Bound the commutator term ε⟨L T(I−εT)⁻¹h, h⟩ ≤ εC_T(‖h′‖²_H + ‖h‖²). C_T is a closed-form Gaussian moment. Integrate by parts once; G and G′ are Gaussian, so they are bounded by e^{−η²/4}-weighted constants.
- Absorb this term into the Dirichlet form when εC_T < 1. The remaining zero-order terms are ε(‖G‖_∞ + ½‖T‖)‖h‖. Ordinary (non-singular) Gronwall then gives Γ = exp(2A(1 + ½‖T‖_H)/√R₀) / (1 − A‖T‖_H/√R₀), with no C_B.
- Compute ‖T‖_H and C_T explicitly: Hardy-type bound for ∫_{−∞}^η in the Gaussian weight, restricted to the class ∫(1 − 2εG)f = 0.

**Verdict: REJECTED (repairable).** A1 (after the patch), A3 and the OU/Hermite facts are correct. The far-wake inverse in A2, and with it Γ(R₀) and Theorem A's bound, rests on an M that does not follow from step 2 and on an exp-Gronwall step that is invalid for κ > 1. Nothing in the approach is fatal; the energy-method repair above should give a Γ of comparable size.

## Repair of A2 (energy method, per referee plan) — Sept 26

**Corrected equation (after the referee's patch).** With ε(τ) = A e^{−τ/2} and T g = G g − G′∫_{−∞}^{η} g,
  (I − εT)∂_τ f = L f − εG f.

**Change of variables.** Set h = (I − εT)f. Since ε′ = −ε/2,
  ∂_τ h = L f − εG f + (ε/2)T f,  f = (I − εT)⁻¹h.

**Constants.** These come from a Galerkin computation in the orthonormal Hermite basis φ_n = ∂ⁿG of H, with N = 20/30/40 converged to 4 digits. Script: a2_T_norms.py (seconds).
- ‖T‖_H = 2.0004.
- C_T := ‖(−L̃)^{1/2} T (−L̃)^{−1/2}‖ = 2.0359. Here −L̃ = −L + ½Π₀ ≥ ½, where Π₀ projects onto the flux mode, so the form D̃(f) := ⟨−L̃f, f⟩ ≥ ½‖f‖².
- A useful identity: ∂(Tg) = G∂g − G″∫g. The derivative terms cancel again, which is why C_T ≈ ‖T‖.

**Energy estimate.**
  ½ d/dτ‖h‖² = ⟨h, L h⟩ + ε⟨h, L T f⟩ + ε⟨h, (T/2 − G) f⟩.
- ⟨h, Lh⟩ ≤ −D̃(h) (the flux mode is bordered by A1).
- |⟨h, L T f⟩| ≤ D̃(h)^{1/2} D̃(Tf)^{1/2} ≤ C_T D̃(h)^{1/2} D̃(f)^{1/2} ≤ (εC_T/(1 − εC_T)) D̃(h)/ε.
- ‖f‖ ≤ ‖h‖/(1 − ε‖T‖).

So ½ d/dτ‖h‖² ≤ −(1 − κ₁)D̃(h) + ε c₂‖h‖², with κ₁ = εC_T/(1 − εC_T) and c₂ = (‖T‖/2 + 1)/(1 − ε‖T‖).

The first term is ≤ 0 as long as κ₁ < 1, i.e. **ε₀C_T < ½, which means R₀ > (2AC_T)² ≈ 70.7**. Ordinary Gronwall with integrable ε then gives
  ‖f(τ)‖ ≤ Γ(R₀)·‖f(τ₀)‖ (+ the analogous forcing term),
  Γ(R₀) = exp(2A c₂/√R₀)·(1 + ε₀‖T‖)/(1 − ε₀‖T‖)   [referee-2 patch: factor (1+ε₀‖T‖) from ‖h(τ₀)‖ ≤ (1+ε₀‖T‖)‖f(τ₀)‖ was missing].

| R₀ | ε₀ | ε₀C_T | κ₁ | Γ |
|---|---|---|---|---|
| 72 | 0.243 | 0.496 | 0.98 | 19.3 |
| 100 | 0.207 | 0.420 | 0.73 | 9.8 |
| 200 | 0.146 | 0.297 | 0.42 | **4.2** |
| 400 | 0.103 | 0.210 | 0.27 | 2.6 |

At R₀ = 200 the result is Γ ≈ 4.2 (after referee-2 patch; was 3.2), still better than the invalid 5.5 it replaces. There is no singular kernel and no Henry lemma.

**Still open:**
- (i) Rigorous enclosure of ‖T‖ and C_T. This needs interval Galerkin plus a tail bound, or an analytic proof; ‖T‖ = 2 looks exact.
- (ii) The V′ boundary condition (∫ from −∞ vs. symmetry at η = 0), fixed consistently with the border.
- (iii) The forcing-term constant.
- (iv) Earlier items: ε_ell, s, C_tr, and a rigorous Φ_nl.

## Referee report 2 (adversarial; repair of A2 only)

**Verified**
1. Equation: the referee M gives εMf = ε(−Gf + T∂_τf), hence (I−εT)∂_τf = Lf − εGf. Correct.
2. h-substitution: h_τ = (I−εT)f_τ − ε′Tf = Lf − εGf + (ε/2)Tf. Correct. Energy split: Lf = Lh + εLTf gives the three terms as stated.
3. Form bound: ‖(I−εT)⁻¹‖ in the D̃-norm is ≤ 1/(1−εC_T) by Neumann series, since C_T is exactly ‖S T S⁻¹‖ with S = (−L̃)^{1/2}. So D̃(f)^{1/2} ≤ D̃(h)^{1/2}/(1−εC_T) is justified. The printed line "(εC_T/(1−εC_T))D̃(h)/ε" is the bound without the ε prefactor. It is awkward but correct. The zero-order term ε(‖T‖/2 + ‖G‖_∞)‖h‖‖f‖ ≤ εc₂‖h‖² is correct.
4. Flux mode (positive finding, stronger than claimed): ∫Tg = ∫Gg − ∫G′∫^η g = 2∫Gg (one integration by parts). Hence ∫h = ∫(1−2εG)f, which is exactly the conserved momentum flux. Also d/dτ∫h = −ε∫Gf + (ε/2)·2∫Gf = 0. So Π₀h ≡ 0 is preserved and is exactly the A1 border. Then ⟨h,Lh⟩ = −D̃(h) + ½‖Π₀h‖² = −D̃(h), and ⟨h,LTf⟩ = ⟨h,L̃Tf⟩. The Cauchy–Schwarz step in the D̃ form is valid, and it is compatible with the +½Π₀ shift. The shift enters only for Tf and f, which do carry flux, and the shift makes D̃ a genuine norm there. D̃ ≥ ½‖·‖² holds (−L ≥ 0 with kernel G).
5. Constants: I recomputed them independently with trapezoid cumulative integration, L = 16/18, M = 8000/12000, N = 30/50/60. This gives ‖T‖ = 1.99987 and C_T = 2.03533, stable in N. The file's 2.0004 / 2.0359 come from rectangle-rule bias and are slightly conservative, so they were kept. (2AC_T)² = 70.7 checks out.

**Findings**
- R2-1 SMALL (patched): Γ omitted the factor (1+ε₀‖T‖) needed to return from ‖f(τ₀)‖ to ‖h(τ₀)‖. Corrected values: Γ = 19.3 / 9.8 / **4.2** / 2.6 at R₀ = 72 / 100 / 200 / 400. The ε₀, ε₀C_T and κ₁ columns were verified.
- R2-2 NEEDS-FIX (it is open item (i)): Galerkin norms of the N×N compression are LOWER bounds for ‖T‖ and C_T. The rows coupling into modes ≥ N have Frobenius mass ≈ 0.4, so compression is not negligible, even though the values are stable in N. Repair: prove ‖T‖ and C_T analytically, or give an interval Galerkin plus an explicit tail bound on ‖(I−P_N)TP_N‖ and ‖T(I−P_N)‖ (T's Gaussian coefficients give decay in n). Until then, use a margin, e.g. C_T ≤ 2.1, which gives R₀ > 75.
- R2-3 NOTE (improvement, optional): the dropped −(1−κ₁)D̃(h) ≤ −(1−κ₁)/2·‖h‖² gives net decay whenever εc₂ < (1−κ₁)/2. At R₀ = 200 this holds (0.146·1.41 ≈ 0.21 < 0.29), so Γ could be reduced further. The current Γ is valid but not sharp.

**Verdict: ACCEPTED_WITH_CAVEATS.** The energy repair is mathematically sound: it resolves findings 4–5 of the first report, and the flux handling is exactly consistent with A1. The remaining caveat is that C_T and ‖T‖ need a rigorous enclosure (R2-2), and the earlier open items still stand.

## Closing the caveats (round 3)
Scripts (new, all ball arithmetic in python-flint/arb unless stated): `agrp_T_rigorous.py` (full T, ∫ from −∞), `agrp_T0_even.py` (S-symmetric T₀, ∫ from 0), `agrp_gamma_table.py` (thresholds, Γ, Γ_g). Each runs in seconds to ~1 min. No existing file was modified except this one (append only).

**Status at a glance**

| item | status |
|---|---|
| 1. rigorous ‖T‖, C_T; R₀ threshold; Γ table | **CLOSED** (rigorous enclosures, 8 digits). "‖T‖ = 2" is **false**: ‖T‖ < 2. |
| 2. V′ boundary condition | **CLOSED**: ∫₀^η is correct in Fix(S). The operator becomes T₀ on even functions, with smaller constants. Flux border unchanged. |
| 3. forcing constant Γ_g | **CLOSED** (explicit formula + table), for flux-free forcing (flux part → A1). |
| 4a. C_tr ≤ 1 | **OPEN; the claim as stated is FALSE** (norm mismatch X ↔ H). Reduction given. |
| 4b. ε_ell | **OPEN** (ν∂_x² is a singular, not bounded, perturbation of the parabolic model in H). Exact formula given. |
| 4c. s | **REDUCED** (formula + enclosure method; needs x̄ and ‖L_int⁻¹‖). |
| 4d. Φ_nl(R₀) | **REDUCED** (exact finite-sum formula + tail bound; needs x̄). |

### R3.1 Item 1 — rigorous ‖T‖_H and C_T (CLOSED)

**Lemma 1 (exact action in the Hermite basis).** φ_n = ∂ⁿG. With x = η/√2, φ_n = (−1/√2)ⁿ He_n(x) e^{−x²/2} and ‖φ_n‖²_H = 2^{−n}√2√(2π) n!. Put F₀ := ∫_{−∞}^η G = √π(1 + erf(η/2)). Then:
- (a) Tφ_n = Gφ_n − G′φ_{n−1} for n ≥ 1, since ∫_{−∞}^η φ_n = φ_{n−1}. In particular **Tφ₁ = GG′ − G′G = 0**. Also Tφ₀ = G² − G′F₀.
- (b) T* (the H-adjoint) is T*u = Gu + G∫_η^∞ (s/2)u(s)ds.
  Proof: ⟨Tg,u⟩_H = ∫e^{η²/4}uGg − ∫e^{η²/4}uG′F. Here e^{η²/4}G′u = −(η/2)u, and ∫ρF = ∫g(t)∫_t^∞ρ. Finally, e^{−η²/4} = G.
  From ηφ_m = −2φ_{m+1} − mφ_{m−1} (differentiate ηG = −2G′ m times) and ∫_η^∞φ_j = −φ_{j−1} (j ≥ 1):
  **T*φ_m = 2Gφ_m + (m/2)Gφ_{m−2}** for m ≠ 1, and T*φ₁ = 2Gφ₁ − (√π/2)G erfc(η/2).
- (c) (Tg)′ = Gg′ − G″F, where G″ = (η²/4 − ½)G.
- (d) Let k₁g := G′F and k₂g := G″F. The unitary map H → L², g ↦ G^{−1/2}g, turns them into Volterra kernels G^{−1/2}(η)G^{(j)}(η)G^{1/2}(t)1_{t<η}. Their Hilbert–Schmidt norms are ‖k₁‖²_HS = √π∫(η²/4)G = π and ‖k₂‖²_HS = √π∫(η²/4 − ½)²G = π; the erf part is odd and drops out. In particular ‖T‖ ≤ 1 + √π is a trivial closed-form bound.

So every matrix entry ⟨φ_m, Tφ_n⟩, every Gram entry ⟨Tφ_n, Tφ_n′⟩, ⟨T*φ_m, T*φ_m′⟩, and every D̃-Gram entry ⟨(Tφ_n)′,(Tφ_n′)′⟩ − ½⟨Tφ_n,Tφ_n′⟩ + (∫Tφ_n)(∫Tφ_n′)/(4√π) is an exact Gaussian moment ∫p(x)e^{−ax²}. Here ∫Tg = 2∫Gg, and the flux term uses ½‖Π₀u‖² = (∫u)²/(4√π) because ‖G‖²_H = 2√π. The exceptions are entries touching n = 0 or m = 1, which contain erf and are computed by rigorous arb quadrature (acb.integral on [−60, 60] plus an explicit tail ball of 10⁻³⁰⁰; the integrands are ≤ poly·e^{−η²/4}). The entry ⟨φ₁,Tφ₀⟩ = −π is exact. Cross-check: all entries agree with an independent float quadrature to 5·10⁻⁹.

**Lemma 2 (block bound without matrix square roots).** Let K be bounded on ℓ², let P be the projection onto the first N modes, Q = I − P, and write K = [[A, B],[C, D]]. Suppose:
- C*C = C_G (an exact N×N Gram matrix);
- BB* ⪯ B_G, with β² ≥ λ_max(B_G);
- ‖D‖ ≤ d.

Then for all θ, ρ > 0,
  ‖K‖² ≤ max( λ_max(AᵀA + (1+θ)C_G + ρ⁻¹AᵀB_GA),  β² + ρ + (1+θ⁻¹)d² ).
*Proof.* Take x = u + y with u ∈ PH, y ∈ QH and t = ‖y‖. Then ‖Au + By‖² ≤ ‖Au‖² + 2‖B*Au‖t + β²t², with ‖B*Au‖² ≤ uᵀAᵀB_GAu, and AM–GM gives 2‖B*Au‖t ≤ ρt² + ρ⁻¹uᵀAᵀB_GAu. Also ‖Cu + Dy‖² ≤ (1+θ)uᵀC_Gu + (1+θ⁻¹)d²t². Add the two. ∎
Every λ_max is certified by a ball LDLᵀ of μI − M: all pivots > 0 implies μI − M is positive definite for every matrix in the ball, in particular for the exact symmetric one.

**Inputs for K = T.** C_G = GT − AᵀA and B_G = GS − AAᵀ exactly. For d: ‖QTQ‖ ≤ ‖G‖_∞ + ‖k₁Q‖_HS, with ‖k₁Q‖²_HS = π − Σ_{n<N}‖k₁φ̂_n‖².

**Inputs for K = K_S = S T S⁻¹, S = (−L̃)^{1/2} = diag(λ_n^{1/2}), λ_n = max(n,1)/2.**
- C_G = Λ^{−1/2}(GD − AᵀΛA)Λ^{−1/2}, exact. GD is the D̃-Gram, and D̃(u) = Σλ_m|c_m|².
- B_G = (2/N)Λ^{1/2}(GS − AAᵀ)Λ^{1/2} ⪰ BB*, because λ_n ≥ N/2 on QH.
- d_S: for g ∈ QH, D̃(QTg) ≤ D̃(Tg) ≤ (‖(Tg)′‖ + |∫Tg|/(2π^{1/4}))². By (c), ‖(Tg)′‖ ≤ ‖g′‖ + ‖k₂Q‖_HS‖g‖. Then use ‖g′‖² = D̃(g) + ½‖g‖² ≤ (1 + 1/N)D̃(g), ‖g‖² ≤ (2/N)D̃(g), and |∫Tg| = 2|⟨G², g⟩_H| ≤ 2‖QG²‖‖g‖. This gives
  d_S = √(1 + 1/N) + √(2/N)(‖k₂Q‖_HS + ‖QG²‖/π^{1/4}).

**Theorem R3.1 (rigorous enclosures).** Computed at 300 bits with N = 60 for the full T and even modes < 120 for T₀; the values are stable in N (N = 40 gives the same upper bounds to 7 digits). Lower bounds are Rayleigh quotients of the compression.

| operator | lower bound | upper bound |
|---|---|---|
| ‖T‖_H (∫_{−∞}^η) | 1.99986916 | **1.99986917** |
| C_T (∫_{−∞}^η) | 2.03533395 | **2.03533396** |
| ‖T₀‖_{H_e} (∫₀^η, even; see R3.2) | 1.56636770 | **1.56636771** |
| C_{T₀} (even) | 1.60563171 | **1.60563172** |

(Tail data at the largest N: the full T has d = 1.19 and d_S = 1.04; the even T₀ has d = 1.11 and d_S = 1.02. The certified λ_max of the first matrix is the binding one, i.e. the top singular vector lives in low modes.)

Consequences:
- ‖T‖ = 2 is FALSE: ‖T‖ < 2 rigorously. The earlier Galerkin values 1.99987 / 2.0353 were correct to all digits shown, and the referee's "lower bound only" caveat R2-2 is now discharged.
- The even-subspace HS totals are ‖k₁‖²_{HS,e} = ‖k₂‖²_{HS,e} ∈ (π+2)/4 ± 10⁻⁵⁷ (arb enclosure).

### R3.2 Item 2 — the V′ boundary condition (CLOSED)

**Derivation.** Continuity V′_y = u′_x with u′ = x^{−1/2}f(τ,η) gives V′_η = √ν x⁻¹[f_τ − ½(ηf)_η]. Hence V′ = √ν x⁻¹[∫_a^η f_τ − ηf/2] + (value at a). Only the base point a is at stake.

**Physics / symmetry.** The NK problem is posed in Fix(S) (NK_ASSEMBLY.md l.8, ASM_NORM.md §3). For k = 0, (Sψ)₀ = −ψ₀∘R, so ψ₀ is odd in y, the mean U is even, and the mean V is odd. Hence every admissible k = 0 perturbation has u′ (so f) even and V′ odd, which forces V′(0) = 0: **a = 0 is correct**, V′ = √ν x⁻¹[∫₀^η f_τ − ηf/2].
- The base flow is consistent with this choice: V₀ = −(A√ν/2)x⁻¹ηG is odd, and both conventions agree for it because ∂_x∫u₀ = 0.
- The ∫_{−∞} convention imposes V′(−∞) = 0. That puts all entrainment ∂_x∫u′ on the +∞ side, which is an asymmetric outer flow. It visibly breaks parity: for even g, Tg = T₀g − ½(∫g)G′, so T maps H_e out of H_e.

**Corrected operator.** T₀g = Gg − G′∫₀^η g, acting on H_e (even functions), and (I − εT₀)∂_τf = Lf − εGf. On H_e, T₀ = P_eT, where P_e is the even projection. P_e is orthogonal in H and in D̃, because L, G and Π₀ all commute with parity. So ‖T₀‖ ≤ ‖T‖ and C_{T₀} ≤ C_T a priori. The exact values (R3.1) are much smaller: 1.5664 and 1.6056. In the basis, only the φ₀ column changes: T₀φ₀ = Tφ₀ + √πφ₁ = G² − √πG′erf(η/2). For even n ≥ 2, T₀φ_n = Tφ_n, since φ_{n−1}(0) = 0.

**Flux border unchanged.** For any base point, ∫T₀g = ∫Gg − ∫G′F_a = 2∫Gg (integrate by parts; GF_a → 0 at ±∞ because F_a is bounded). Hence ∫h = ∫(1 − 2εG)f and d/dτ∫h = 0 exactly as in referee-2 item 4. The conserved quantity is the linearized momentum flux, the A1 border is unchanged, and Π₀ (onto the even G) lives in H_e.

**New constants.** R₀ > (2AC̄_{T₀})² = **43.99** (A = 2.06538, ν = 0.0431). The old value was 70.7.

### R3.3 Item 3 — the inhomogeneous estimate (CLOSED)

Let ε(τ) = Ae^{−τ/2} ≤ ε₀ = A/√R₀, and let T̄ ≥ ‖T₀‖, C̄ ≥ C_{T₀} (or the full-T values). Define
  κ₁(ε) = εC̄/(1 − εC̄),  c₂(ε) = (T̄/2 + 1)/(1 − εT̄),  δ(ε) = (1 − κ₁(ε))/2 − εc₂(ε).
Put I := ∫_{τ₀}^∞ max(0, −δ(ε(τ)))dτ = ∫₀^{ε₀} 2 max(0, c₂(e) − (1 − κ₁(e))/(2e)) de. The integrand is increasing in e, so right-endpoint Riemann sums are rigorous upper bounds.

**Theorem R3.3.** Assume ε₀C̄ < ½. Let f solve (I − εT₀)∂_τf = Lf − εGf + g on τ ≥ τ₀ = ln R₀ in H_e. Assume the flux-free conditions ∫h(τ₀) = 0 and ∫g ≡ 0; the flux component is carried by A1's unknown Q. Then for all τ ≥ τ₀:
  ‖f(τ)‖ ≤ Γ‖f(τ₀)‖ + Γ_g sup_s‖g(s)‖_H,   and also ‖f(τ)‖ ≤ Γ‖f(τ₀)‖ + Γ_int∫‖g‖ds,
with
  Γ = e^I(1 + ε₀T̄)/(1 − ε₀T̄),  Γ_int = e^I/(1 − ε₀T̄),  Γ_g = e^I[2 ln(ε₀/ε*) + 1/δ(ε*)]/(1 − ε₀T̄)  for any ε* ≤ ε₀ with δ(ε*) > 0.
Here g is the similarity-rescaled forcing, g = x^{3/2}·(physical forcing of the deficit equation).

*Proof.*
1. h = (I − εT₀)f satisfies h_τ = Lf − εGf + (ε/2)T₀f + g, and ∫h stays 0.
2. As in the round-2 repair, ½d/dτ‖h‖² ≤ −(1 − κ₁)D̃(h) + εc₂‖h‖² + ‖h‖‖g‖.
3. D̃(h) ≥ ½‖h‖² on Π₀h = 0 (referee R2-3 used), so d⁺‖h‖/dτ ≤ −δ(ε(τ))‖h‖ + ‖g‖.
4. Variation of constants: ‖h(τ)‖ ≤ e^{−∫_{τ₀}^τδ}‖h(τ₀)‖ + ∫_{τ₀}^τ e^{−∫_s^τδ}‖g(s)‖ds.
5. Since e^{−∫_s^τδ} ≤ e^I e^{−∫_s^τδ₊}, and δ is nondecreasing in τ, we have δ₊ ≥ δ(ε*) after τ* = τ₀ + 2ln(ε₀/ε*). So ∫_{τ₀}^τ e^{−∫_s^τδ₊}ds ≤ (τ* − τ₀) + 1/δ(ε*).
6. Finally use ‖h(τ₀)‖ ≤ (1 + ε₀T̄)‖f(τ₀)‖ and ‖f‖ ≤ ‖h‖/(1 − ε₀T̄). ∎

The referee-2 formula Γ_ref2 = (1 + ε₀T̄)exp(2Ac₂(ε₀)/√R₀)/(1 − ε₀T̄) is also valid; it is the same argument without the dissipation, and it is larger.

**Table (rigorous upper bounds, arb; D = 1.52, ν = 0.0431, A = 2.065380).** S-symmetric T₀ (correct, T̄ = 1.5663678, C̄ = 1.6056318):

| R₀ | ε₀ | ε₀C̄ | κ₁ | Γ_ref2 | **Γ** | **Γ_g** | Γ_int |
|---|---|---|---|---|---|---|---|
| 45 | 0.308 | 0.494 | 0.978 | 23.9 | 5.10 | 21.7 | 3.44 |
| 50 | 0.292 | 0.469 | 0.883 | 18.3 | 4.32 | 18.4 | 2.96 |
| 72 | 0.243 | 0.391 | 0.642 | 9.08 | 2.78 | 11.8 | 2.01 |
| 100 | 0.207 | 0.332 | 0.496 | 5.81 | 2.14 | 8.89 | 1.61 |
| 150 | 0.169 | 0.271 | 0.371 | 3.89 | 1.74 | 7.02 | 1.38 |
| **200** | 0.146 | 0.235 | 0.306 | 3.13 | **1.59** | **6.24** | 1.30 |
| 400 | 0.103 | 0.166 | 0.199 | 2.15 | 1.39 | 4.92 | 1.19 |

Full T (∫_{−∞}, for comparison; threshold 70.69). The referee-2 column is reproduced: Γ_ref2 = 19.3 / 9.84 / 4.17 / 2.56 at R₀ = 72 / 100 / 200 / 400. The sharp Γ = 4.70 / 3.06 / 1.86 / 1.52, and Γ_g = 19.5 / 12.6 / 7.40 / 5.61.

NOTE (constant consistency): ASM_NORM.md §1 has ν = 2/Re = 0.04 at Re = 50, whereas this file uses ν = 0.0431. With ν = 0.04: A = 2.14392, the threshold is 47.40, and at R₀ = 200, Γ = 1.62 and Γ_g = 6.42 (`agrp_gamma_table.py 0.04`). The group should fix one ν. The D in A = D/√(4πν) must be the drag force per unit density in the same units.

### R3.4 Item 4 — ε_ell, s, C_tr, Φ_nl

**(a) C_tr — OPEN; "C_tr ≤ 1 by definition of X" is FALSE.**
- X (ASM_NORM §2) consists of Ŵ-weighted **sup** seminorms, Ŵ² = (1+r)(1 + min(r − x₁, 1)), which is algebraic. H = L²(e^{η²/4}dη) is Gaussian-weighted.
- The interface trace f(τ₀, η) = R₀^{1/2}u′(R₀, η√(νR₀)) lives on |η| ≤ η_max = √(R₀/ν) ≈ 68 (R₀ = 200).
- A bump of X-size 1 placed at |η| ≈ η₁ has ‖f‖_H ≳ e^{η₁²/8}. So the trace map X → H has norm ≥ e^{η_max²/8}(1 + o(1)), which is astronomically large.

Reduction: split the trace at |η| ≤ η_w.
- The strip part obeys ‖f 1_{|η|≤η_w}‖_H ≤ (2η_w)^{1/2}e^{η_w²/8}·R₀^{1/2}·sup|u′|. For example η_w = 4 gives a factor 8.4·R₀^{1/2}·sup|u′|, before converting sup|u′| to Ŵ-units, where Ŵ(R₀) ≍ √R₀ on the axis.
- The complement must go to the off-wake (potential) region, which has no written estimate yet.

Recommended route: replace H by the polynomial space L²(m) = L²((1+η²)^m dη). By the 1-D analogue of Gallay–Wayne (2002, App. A), L has spectrum {−n/2} ∪ {Re λ ≤ ¼ − m/2}, so for m > 3/2 the gap ½ on the flux-free part survives, and the X → L²(m) trace is bounded with an explicit constant. However, the energy method of R3.3 uses self-adjointness in H, so it would have to be redone (a semigroup estimate in L²(m) with explicit constants). Not done here.

**(b) ε_ell — OPEN (structural).**
- Exact defect: x^{3/2}ν∂_x²u′ = ν e^{−τ} B₂B f, with B = ∂_τ − ½ − (η/2)∂_η and B₂ = ∂_τ − 3/2 − (η/2)∂_η. The coefficient is small (ν/R₀ = 2.2·10⁻⁴ at R₀ = 200), but B₂B contains ∂_τ² and (η²/4)∂_η². It is therefore not relatively bounded with respect to L on H, and it changes the type from parabolic to elliptic, so an upstream (x → ∞) condition is needed.
- "ε_ell ≤ Γ(C₁ν/R₀ + …)" therefore cannot be a norm bound on the stated spaces. The claim of step 6 is heuristic.
- Pressure: for the *linear* perturbation, the y-momentum balance gives p′ = O(νx^{−3/2}), so ∂_xp′ is relatively O(ν/x). This is the same singular order as above, not O(A/√x). The O(A/√x) base-pressure moment belongs to the residual Y, not to ε_ell.
- A rigorous ε_ell needs either (i) the full linearized Oseen-type operator at k = 0 in the exterior (kernel-based, e.g. Guillod–Wittwer), with the parabolic operator used only as an approximate inverse and the defect measured in the kernel norm, or (ii) the norm fix of (a) plus a treatment of ν∂_x² by an explicit upstream boundary layer. Neither is closed-form.

**(c) s — REDUCED (needs x̄).** s = 1 − ℓ(L_int⁻¹b). Enclosure: compute w̃ ≈ L_int⁻¹b in the certified discretisation, and the interval residual r = b − L_int w̃ in Y. Then
  s ∈ 1 − ℓ(w̃) ± ‖ℓ‖_{X*}‖L_int⁻¹‖_{Y→X}‖r‖_Y.
This is valid once ‖L_int⁻¹‖ comes from the interior certificate. It is nonzero if the enclosure excludes 0.

**(d) Φ_nl(R₀) — REDUCED (needs x̄).** Write u_r = r⁻¹∂_θψ, u_θ = −∂_rψ and u_x = u_r cosθ − u_θ sinθ. Then
  Φ_nl(R) = R Σ_{k≠0} ∫₀^{2π} u_{x,k} conj(u_{r,k}) dθ.
For the spectral (Fourier-in-θ) orbit this is a finite sum of products of coefficients (Parseval), evaluated exactly in interval arithmetic. For the truncation tail |k| > K, use |u_k| ≤ ρ^{−|k|}a(x̄)/Ŵ(R) from the X-norm:
  |Φ_nl − Φ_nl^{≤K}| ≤ 2πR·Ŵ(R)⁻²·a(x̄)²·2Σ_{k>K}ρ^{−2k}.
The NK-ball variation is bounded by 2πR Ŵ(R)⁻²(2a(x̄) + r₀)r₀. The "exponential decay with length 91" of A3 remains heuristic and is not needed.

### R3.5 Effect on Theorem A
The far-wake constant is now rigorous. With the S-symmetric operator and R₀ = 200: Γ ≤ 1.60 (was 4.2), Γ_g ≤ 6.3, valid for all R₀ > 44.0. [Referee-3 patch: at the correct ν = 0.04: Γ ≤ 1.624, Γ_g ≤ 6.42, valid for R₀ > 47.40.] Theorem A remains **conditional**. It still depends on C_tr (norm mismatch, (a)), ε_ell ((b)), and the enclosures of s and Φ_nl, which wait on x̄. Items (a) and (b) are genuine analysis gaps, not missing numbers.

## Referee report 3 (adversarial; "Closing the caveats (round 3)" only)

**Re-runs (this referee).** `agrp_T_rigorous.py 60`: ‖T‖² ≤ 3.99947670 → ‖T‖ ≤ 1.99986917; C_T² ≤ 4.14258430 → C_T ≤ 2.03533396; lower bounds 1.99986916 / 2.03533395. `agrp_T0_even.py 120` (≈7 s at 60): ‖T₀‖ ∈ [1.566367706, 1.566367707], C_{T₀} ∈ [1.605631714, 1.605631714]. HS1e = HS2e = 1.28539816 = (π+2)/4. At NN = 60 the C_{T₀} *lower* bound is only 1.6056316988, so the stated 8-digit lower bound needs NN = 120 as the text says. That is harmless, because only upper bounds are used. `agrp_gamma_table.py` reproduces every row of the R3.3 table and threshold 43.99. With `0.04` it gives A = 2.14392, threshold 47.40, and Γ = 1.6234, Γ_g = 6.4151 at R₀ = 200.

**(1) Enclosures — VERIFIED.**
- Lemma 1: I re-derived (a)–(c) and T*φ_m.
- HS norms: ‖k₁‖²_HS = ∫(G′²/G)F₀ = √π∫(η²/4)G = π, and ‖k₂‖²_HS = √π∫(η²/4−½)²G = √π·√π = π (moments of N(0,2)). The even versions, ∫₀^∞(·)G√π erf(η/2), give (π+2)/4. This is correct: on H_e the unitary map to the half-line gives exactly that kernel.
- Tail: ‖k₁Q‖²_HS = π − Σ_{n<N}‖k₁φ̂_n‖² is legitimate, since the HS norm is basis-independent.
- d, d_S: I checked every step, including ‖g′‖² = D̃(g) + ½‖g‖² on Π₀g = 0, ‖g‖² ≤ (2/N)D̃(g), and |∫Tg| = 2|⟨QG², g⟩_H|.
- Lemma 2: the proof is correct (|⟨Au,By⟩| ≤ ‖B*Au‖t, then AM–GM).
- B_G for K_S: B_G ⪰ BB* because (−L̃)⁻¹ ≤ (2/N) on QH, and PTQT*P = GS − AAᵀ.
- In the T₀ script, using T* rather than T₀* in GS is correct: for even m, T*φ_m is even, and T₀* = P_eT*P_e.
- λ_max certificates: positive pivots in ball Gaussian elimination of μI − M certify positive definiteness of every symmetric matrix in the ball. This is correct.
- Quadrature: acb.integral is rigorous for entire integrands (exp, erf, polynomials), which is the case here. The tails beyond |η| = 60 are ≤ poly·e^{−η²/4} or smaller; at η = 60 this is ~10⁻³⁸⁰. So the 10⁻³⁰⁰ ball is conservative.
- Lower bounds are Rayleigh quotients of compressions, which is valid.
- Verdict: the enclosures are rigorous.

**(2) Parity — VERIFIED.** For even g, F_{−∞} = F₀ + ½∫g, so T = T₀ − ½(∫g)G′ and P_eT = T₀ on H_e. With a = 0, V′ is odd and V′(0) = 0, which is consistent with the Fix(S) mean flow. ∫T₀g = 2∫Gg by one integration by parts (F₀ is bounded). The conserved flux and the A1 border are therefore unchanged. This is sound.

**(3) Forcing / sharp Γ — VERIFIED.**
- Chain: κ₁-absorption, then D̃ ≥ ½‖h‖², then d⁺‖h‖ ≤ −δ‖h‖ + ‖g‖.
- δ is decreasing in ε (κ₁ and c₂ are both increasing in ε), so it is nondecreasing in τ.
- I = ∫₀^{ε₀} 2max(0, c₂ − (1−κ₁)/(2e))de. The integrand is increasing, so the right-endpoint sums used by the script (with `.upper()`) are rigorous.
- The Γ_g bound 2ln(ε₀/ε*) + 1/δ(ε*) is correct.
- Row R₀ = 200: δ₀ = +0.0092 > 0, so I = 0 and Γ = (1+ε₀T̄)/(1−ε₀T̄) = 1.593. Γ_g = 6.24 and threshold 43.99 are correct as computed (at ν = 0.0431).
- Hypotheses: ∫g ≡ 0 and ∫h(τ₀) = 0 are needed, as stated.

**(4) C_tr and ε_ell — the claims are CORRECT; the Gallay–Wayne fix is sound only in part.**
- C_tr ≤ 1 is false. The X → H trace norm is ≥ e^{η_max²/8}, with η_max ≈ 68. I agree.
- The polynomial-weight fix does NOT close C_tr by itself:
  - At fixed r = R₀, the X-norm gives |u′| ≲ Ŵ(R₀)⁻¹ with no decay in η. Off-wake potential perturbations also decay only like |η|⁻¹.
  - So the whole-line trace into L²(m) is infinite for every m ≥ ½. On the truncated line it is ~η_max^{m+½} ≈ 4·10⁴ for m = 2.
  - The spectral-gap condition needs m > 3/2, which is incompatible with the algebraic tails.
  - Conclusion: L²(m) is the right space for the wake *strip*, but the off-wake part must be split off (see repair).
- ε_ell is structural. I agree: ν e^{−τ}B₂B contains ∂_τ² and η²∂_η², so it is not L-bounded, and it changes the type to elliptic. Step 6's "ε_ell ≤ Γ(…)" is heuristic. The pressure remark (O(ν/x), not O(A/√x)) is correct.

**(5) ν — NEEDS-FIX (patched in header and R3.5).** The project uses cylinder radius 1, U = 1 and Re = U·2/ν, so Re = 50 gives **ν = 0.04**. The value 0.0431 is ν at Re_c ≈ 46.4, a leftover from runs at Re_c. The correct numbers are:
- A = 1.52/√(0.16π) = 2.14392;
- threshold R₀ > 47.40;
- at R₀ = 200: Γ = 1.624, Γ_g = 6.42, Γ_ref2 = 3.30.

D = 1.52 must be the drag force per unit density, F/ρ, in these units. This equals ∫(1−U)dy in the far wake. D̄ = 1.51955 is the orbit's tail scalar, which is consistent.

**Findings.**
- R3-1 NEEDS-FIX (patched): ν = 0.04, not 0.0431, as above. The ν = 0.0431 table is superseded at the 2% level. The qualitative conclusions stand.
- R3-2 NEEDS-FIX (analysis gap, not an error in round 3): the proposed Gallay–Wayne route cannot carry the off-wake field. A split is mandatory (repair below).
- R3-3 SMALL: the stated C_{T₀} lower bound requires NN = 120; at NN = 60 it is 1.6056317. Only upper bounds are used.
- R3-4 NOTE (free improvement): on H_e the flux-free spectrum of −L starts at 1, not ½, because φ₁ is odd. So D̃(h) ≥ ‖h‖² and δ = (1−κ₁) − εc₂.
  - At R₀ = 200 and ν = 0.04, this gives Γ unchanged (1.62, since I = 0 anyway), but Γ_g ≈ 1/(δ₀(1−ε₀T̄)) = 1/(0.324·0.7625) ≈ 4.05 instead of 6.4.
  - The threshold (κ₁ < 1) is unchanged.
- R3-5 SMALL: Theorem A (top of file) still displays "Γ ≈ 5.5" and "C_tr ≤ 1". Read it together with R3.5; its bound remains conditional.

**Recommended repair for C_tr and ε_ell (executable plan).**
1. **Domain split with a cutoff.** Take χ(η) = χ₁(η/η_w), with χ₁ smooth, equal to 1 on |η| ≤ 1 and 0 for |η| ≥ 2, and η_w ≈ 6.
   - Wake unknown: f_w = χf, placed in L²(m) with m = 3 on the even sector. The essential spectrum is then Re ≤ ¼ − 3/2 = −5/4, which is left of the first flux-free eigenvalue −1.
   - Remainder: u′_o = (1−χ)u′, together with all off-wake data. This part goes to the exterior Oseen problem, using the whole-plane Oseen kernel estimates already accepted (N57B / Guillod–Wittwer class), in the algebraic X/Y norms.
   - Coupling: only through the commutators [L, χ]f = 2χ′f′ + χ″f + (η/2)χ′f, supported on η_w ≤ |η| ≤ 2η_w, and through the cutoff of T₀'s nonlocal term (G′(η) ~ e^{−η_w²/4} there, which is negligible).
   - Loop gain = (L²(m) → X embedding of the strip, ≲ (2η_w)^{m+½}·(1 + Agmon)) × (Oseen exterior gain on data supported on the strip boundary) × (commutator size ~ 1/η_w). Both factors are explicit; require gain < 1.
   - C_tr becomes ‖χ‖_{L²(m)}·Ŵ-conversion = (∫_{|η|≤2η_w}(1+η²)^m)^{½}·R₀^{½}/Ŵ(R₀). This is explicit and O(η_w^{m+½}).
2. **Explicit L²(m) semigroup.** Do not use the self-adjoint energy method. Use the Fourier/Mehler representation:
   - Under Fourier transform, L²(m) ↔ H^m, and e^{τL} acts as f̂(τ,k) = f̂₀(ke^{−τ/2})e^{−k²(1−e^{−τ})}.
   - For H^m functions whose low Taylor coefficients at k = 0 vanish (flux-free, and even, so f̂′(0) = 0), this gives ‖e^{τL}(I−Π₀)‖_{L²(m)} ≤ C_m e^{−τ}, with C_m an explicit Hardy/Taylor constant for m = 3.
   - Then redo R3.3 as a Duhamel/Gronwall argument with an ε-small, ∂_τ-free right side, obtained by inverting (I − εT₀) in L²(m). This needs ‖T₀‖_{L²(m)}, a new but equally computable Gaussian-kernel norm (G and G′ decay super-polynomially, so the kernel is bounded on L²(m)).
   - Alternative that keeps the present constants: keep H for f_w (C_tr = e^{η_w²/8}·…, ≈ 90 at η_w = 6), accept this factor in the loop gain, and check whether it closes.
3. **ε_ell by approximate inverse, not by perturbation.**
   - Let A_par be the (bordered) parabolic solution operator, i.e. the wake part of step 1. Define the approximate inverse of the full k = 0 Oseen-type exterior operator 𝓛 as A = A_par on the strip ⊕ the Oseen kernel on the outside. Invertibility then follows from ‖I − 𝓛A‖_{Y₁→Y₁} < 1.
   - The defect contains ν∂_x²A_par g = νe^{−τ}B₂B f. This requires a τ-regular data space Y₁ = {g : g, ∂_τg ∈ Y} (equivalently, x∂_x-regularity of the data).
   - Differentiate the similarity equation in τ. The only commutator is ε′T₀ = −(ε/2)T₀, so ∂_τf obeys the same estimate with forcing ∂_τg + O(ε)f.
   - The equation then gives ∂_τ²f in terms of Lf and ∂_τg, and the η²∂_η² part is controlled in L²(m) by L²(m+2) data.
   - Result: ‖νe^{−τ}B₂Bf‖ ≤ (ν/R₀)·C(Γ, Γ_g, m)·‖g‖_{Y₁}, with ν/R₀ = 2·10⁻⁴.
   - The elliptic "upstream" condition is supplied by the Oseen part of A, not by the parabolic part. The streamwise pressure is included in the same defect at the same order.

**Verdict: ACCEPTED (items 1–3), with R3-1 patched.** The rigorous ‖T‖, C_T, ‖T₀‖ and C_{T₀} enclosures, the parity/base-point argument, and the forcing estimate with the sharp Γ are correct. The round-3 negative claims (C_tr ≤ 1 false, ε_ell structural) are correct. The suggested Gallay–Wayne fix is necessary but not sufficient: it must be combined with a wake/off-wake split. Theorem A remains CONDITIONAL on steps 1–3 above and on s and Φ_nl (which need x̄).
