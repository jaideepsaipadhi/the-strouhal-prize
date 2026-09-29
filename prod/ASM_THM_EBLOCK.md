# ASM_THM_EBLOCK — direct e-row of the k=0 inverse (asm_thm_A_eblock, round 1, awaiting referee)
Pure math. The only computation was a few-second check: sup √x e^x K0(x) = 1.25330 < √(π/2) = 1.25331, and the arithmetic below. No MORNING_RUNS entry.
Notation as in ASM_N57: a = 1/(2ν) = 12.5, W² = (1+|x|)(1+d(x)), d(z) = |z| − z₁, Φ = (2πν)⁻¹e^{a x₁}K₀(a|x|), G = sup W²|g| (flux part of Y₀), D = the mass/ℝ(D) component.

## 0. Why the (1+C_ω) factor appears and how to remove it
In ASM_THEOREM §10 the e-output was obtained from b₀ through Lemma P: e ≤ C_ω b₀, with C_ω ≤ 7.5. That gives ‖A‖_new ≤ (1+C_ω)‖A‖_old.
- Under R-b, b₀ is removed from X (ASM_N57 §3 shows the b₀ target is false). So Lemma P is no longer on the path. The e-row of A must then be bounded DIRECTLY from Y₀. This file does that.
- With a direct row bound, the k=0 ω-contribution to ‖A‖ is simply E := sup_{‖ξ‖_Y≤1} e(Aξ). There is no multiplicative (1+C_ω) factor.

## 1. Lemma E1 (flux column, whole plane)
**Statement.** For Lω = ∇·g, the solution ω = −∇Φ*g satisfies e(ω) ≤ C_Φ·C_I·G, with C_Φ = 18.19.
- This is ASM_N57 §2 restated as a row bound.
- Status: STRUCTURE PROVED. C_I ≈ 5.29 is INDICATIVE. So E_g ≈ 96 (INDICATIVE), or about 28 with the grid-sharp kernel constant.
- ASM_THM_OMEGA §2 gives the rigorous but weaker bound |ω| ≤ 33.2·C_Φ·G·|x|^{−1/2}. It does not give W-decay, so it cannot replace C_I.

## 2. Lemma E2 (mass / ℝ(D) column) [PROVED, new]
**(a) Pointwise kernel bound.** |Φ(z)| ≤ (4πν)^{−1/2}|z|^{−1/2}e^{−a d(z)}.
- Proof: use e^{ζ}K₀(ζ) ≤ √(π/(2ζ)) for all ζ > 0. This holds because √ζ e^ζ K₀(ζ) increases to √(π/2), which is classical and was spot-checked. Then use (2πν)⁻¹√(πν) = (4πν)^{−1/2}.

**(b) Submultiplicativity.** W(x) ≤ W(y)·W(x−y).
- Proof: 1+|x| ≤ (1+|y|)(1+|z|). The subadditivity d(y+z) ≤ d(y)+d(z) gives 1+d(x) ≤ (1+d(y))(1+d(z)).

**(c) Weighted kernel bound.** W(z)|Φ(z)| ≤ (4πν)^{−1/2}·√(1+1/|z|)·sup_s √(1+s)e^{−as} ≤ 1.4105·(1 + |z|^{−1/2}).
- The supremum equals 1 because a > 1/2.

**(d) Result.** Take m supported in |y| ≤ ρ₀, with m ≥ 0, ∫m = 1 and m uniform. Then
  e(Φ*m) ≤ 1.4105·√((1+ρ₀)(1+2ρ₀))·(1 + (4/3)ρ₀^{−1/2}).
- This equals 7.05 for ρ₀ = 1/2 and 8.06 for ρ₀ = 1.
- The earlier "1.41" of ASM_N57 is the wake-axis limit of this. It is now a PROVED global bound.

## 3. Theorem E (e-row of A, and the tie to N5.7)
**(i) Uniform-Oseen whole-plane part.** e(A₀ξ) ≤ E_g·G + E_m·|D|, with E_m ≤ 8.06 [PROVED] and E_g = C_Φ C_I [INDICATIVE ≈ 96].
- This is exactly the ω-part of the N5.7 target in R-b form: sup W|ω₀| ≤ const·(Y₀ flux + mass norm).
- The b₀ component of N5.7 is dropped, as it must be (ASM_N57 §3).

**(ii) Mean-flow block in flux form.** Since div ū = 0, (ū−e₁)·∇ω = ∇·((ū−e₁)ω). Therefore G((ū−e₁)ω) ≤ μ·e(ω), with μ := sup W|ū−e₁|.
- So the e-row closes on itself: e ≤ E_g(G + μe) + E_m|D|, provided E_g·μ < 1. In that case e ≤ (E_g G + E_m|D|)/(1 − E_g μ) [PROVED given E_g].
- This loop needs no b₀, no Lemma P and no C_BS. The one exception is the uω̄₀ term of the ASM_BOUT flux lemma: it needs W|u| from the velocity kernel, which is ASM_N57 §4 and still MISSING.

**(iii) NEGATIVE: the naive Neumann series fails.** On the wake axis, W|ū−e₁| tends to F/√(4πν) ≈ 1.97 (ASM_BOUT δ_ρ). So E_g·μ ≳ 1.97·28 ≫ 1, even with the grid-sharp constant, and this is true for every cut-off ρ.
- Consequence: a direct e-bound for the FULL k=0 inverse cannot come from a Neumann series about uniform Oseen.
- It must come from the ASM_BOUT variable-speed parametrix (F1), or from an anisotropic treatment of the ∂₁-flux (F2). The reason F2 is plausible: the wake-deficit flux is ≈ e₁-directed, and ASM_N57 §2 notes that the ∂₁g₁ part moves no mass. But L⁻¹∂₁ is a parabolic CZ-type operator and is not L^∞-bounded in general. This is ARGUED only.
- So Theorem E removes the (1+C_ω) blow-up in the architecture (Z₂ = ‖A‖ with a direct e-row). But the numerical e-row constant for the full k=0 inverse is not yet available.

**(iv) Closing budget, stated honestly.** Z₂ = ‖A‖ ≤ max(‖A‖_{other rows}, E_full), where E_full is the e-row of the full k=0 inverse (F1/F2 + cylinder + mean flow).
- E_full is MISSING.
- Both the INDICATIVE lower scale E_g ≈ 28–96 and ‖A‖_old ≈ 150 were measured in W, not in the capped weight What. Per the asm-lip-weighted-residual caveat E1, all of these must be redone in What.

## 4. Status
| piece | status |
|---|---|
| (1+C_ω) factor removed by making the e-row direct (R-b) | PROVED (architecture) |
| E_m ≤ 8.06 (ρ₀=1), 7.05 (ρ₀=1/2) | PROVED |
| W submultiplicative; \|Φ\| ≤ (4πν)^{−1/2}\|z\|^{−1/2}e^{−ad} | PROVED |
| E_g = C_Φ C_I | C_I INDICATIVE (≈5.29), not rigorous |
| mean-flow loop e ≤ …/(1−E_gμ) | PROVED form; FAILS numerically (E_gμ ≫ 1) → needs F1/F2 |
| uω̄₀ term (velocity kernel), cylinder, What version | MISSING |

Remaining, in order:
1. Kernel bound of the F1 variable-speed parametrix. This is also OPEN in ASM_THM_OMEGA §4.
2. A rigorous C_I, by hand slicing. An interval quadrature over an unbounded domain is not certain to close anything, so it is not proposed for MORNING_RUNS.
3. The velocity kernel W|u| (ASM_N57 §4).
4. Redo everything in What.

No MORNING_RUNS entry: no small computation is certain to close these gaps (standing directive: computation is handed over only when absolutely sure, with referee APPROVAL).
