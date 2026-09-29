# 131 — Uniqueness for the linearized wake operator in the exterior ((T3) of 117-T; 124 §5)

2026-09-28, round v27, item 1 k = 0 (part B), plus the time-periodic k ≠ 0 analogue.
Inputs: ROUND_V27_CONTEXT, 117 (Lemma 117-T, hypothesis T3), 124 (§5 reduction; referee "124/126/127" (a)(b)), 126 (decision R₂ = R_e = 100, Oseen-e₁ DtN edge), 12 (weights).
New: `scripts/u131_energy.py` → `scripts/u131_energy.log` (33 s). No other file edited; 02 untouched.
Labels: PROVED / CITED (classical, theorem number to be verified against the book) / IND (float) / OPEN.
Conventions (gal_core): ν = 2/65, Ω = 0.436271 (fundamental frequency), F = 1.39 (momentum-deficit flux = C_d with D = 2), ū = e₁ + ū′.

## 0. Verdict

1. **k ≠ 0: CLOSED for k ≥ k_*(ρ₀) by a self-contained energy proof (Thm U-k).** For the k-diagonal operator L_{k} = ikΩ + ū·∇ + (·)·∇ū − νΔ + ∇p on Ω_ρ₀ = {r > ρ₀} with v|_{r=ρ₀} = 0, uniqueness holds in H¹₀ whenever
   **kΩ > U·√(g/ν) + w**, with U = sup|ū|, g = sup(−λ_min(sym ∇ū))₊, w = ½ sup|curl ū| over Ω_ρ₀.
   No smallness of the wake is needed. Model-wake numbers (IND): k_* = 6 / 5 / 4 / 3 / 2 at ρ₀ = 20 / 30 / 50 / 100 / 300, k_* = 1 for ρ₀ ≥ 1000. **Low k (1 ≤ k < k_*) stays OPEN.** Those k cannot be done by any general theorem, because the mean-flow linearization is near-resonant at the shedding frequency (Barkley 2006). They need a certified exterior inverse, and §3 shows that this certified inverse gives uniqueness automatically.
2. **k = 0: REDUCED; not closed.** The following pieces are settled.
   - **Function class.** Z₀ is the wake-anisotropic weighted class of §1. It contains the Oseenlet (drag/lift) and the transparent continuation. It fixes referee (b): L²u cannot hold the k = 0 unknown.
   - **L_O part (Oseen about e₁): CLOSED (CITED + PROVED).** Every v ∈ Z₀ solving L_O v + ∇q = 0, v|_{∂Ω} = 0, vanishes. The reason is Z₀ ⊂ D-class ∩ {v → 0} (Lemma U-0, proved), and then Galdi's exterior Oseen uniqueness applies. Under 126's architecture the core edge is the Oseen-e₁ DtN at R_e = 100 and L_w − L_O is booked as the exterior-diagonal remnant. There, **(T3) is exactly this statement, so it is CLOSED.**
   - **L_w part (variable wake).** (T3) for L_w is *equivalent* to the exterior invertibility already on the ledger (110 K / 124 K_A): Thm U-2. So it is not an independent item. Perturbative smallness in Z₀ fails structurally, because the constant is R-independent with size about F/ν ≈ 45 (Prop U-3). The heuristic parabolic gain O(d(R)) is IND only.
3. **Main structural point (PROVED, Thm U-2 / Cor U-2′).** Suppose the exterior inverse X̂ is built as (I + S B)⁻¹S in a class Z that contains the transparent continuation, where S is any reference with S L_ref = I on Z. Then X̂ L_w = I on Z, i.e. (T3), holds with no further input. **Uniqueness costs nothing beyond the invertibility certificate.** This is true for every k, and it is the route for the open low k and for k = 0.

## 1. Function classes

Put r = |x| and s = r − x₁ (wake coordinate), with Ω = Ω_ρ₀ = {r > ρ₀}.

**k = 0 class Z₀.** v ∈ C¹(Ω̄), div v = 0, v|_{r=ρ₀} = 0, with

  ‖v‖_{Z₀} := sup_Ω (1+r)^{1/2}(1+s)^{1/2}|v| + sup_Ω (1+r)(1+s)|∇v| < ∞,

and a pressure q with q − q_∞ = O(r^{−1}).

- These are the 2D Oseen (Finn–Smith / Farwig anisotropic) decay rates. The 2D Oseenlet E has wake part ~ x^{−1/2}e^{−y²/4νx} and potential part ~ r^{−1}, so E, and hence drag/lift border terms, lie in Z₀.
- The transparent continuation 𝒟u₁ of 117-T lies in Z₀ whenever it is produced by an exterior solution operator mapping into Z₀. This holds in particular when the core edge is the DtN of that operator (then 𝒟u₁ is its exterior extension).
- **Not usable:** 124's L²u = Ḣ⁻¹ω. It fails because ∫|E|² = ∞ (referee 124(b)).

**k ≠ 0 class Z_k.** v ∈ H¹₀(Ω)² (complex), div v = 0, and the equation holds in 𝒟′ with some q ∈ L²_loc.
- The k ≠ 0 Oseen symbol ikΩ + iξ₁ + ν|ξ|² has no real zeros. So the velocity kernel decays like the Leray potential part, ~ r^{−2}, and exterior solutions with compactly supported data lie in H¹.

**Lemma U-0 (Z₀ ⊂ D-class) [PROVED].** If ‖v‖_{Z₀} < ∞, then v → 0 uniformly and ∇v ∈ L²(Ω).

*Proof.* Uniform decay is immediate. For the gradient, write s = r(1 − cos θ) ≥ rθ²/5 for |θ| ≤ π. Then

  ∫_Ω |∇v|² ≤ C∫_{ρ₀}^∞ r^{−2}·r ∫_{−π}^{π}(1 + rθ²/5)^{−2}dθ dr ≤ C′∫_{ρ₀}^∞ r^{−3/2}dr < ∞. ∎

## 2. k = 0

**Thm U-0 (exterior Oseen uniqueness) [CITED].**
- Statement: let Ω ⊂ ℝ² be exterior with smooth boundary. Suppose v is a generalized (D-) solution of −νΔv + ∂₁v + ∇q = 0, div v = 0 in Ω, with v|_{∂Ω} = 0, ∇v ∈ L², and v → 0 at ∞. Then v ≡ 0.
- Sources: Galdi, *An Introduction to the Mathematical Theory of the Navier–Stokes Equations*, 2nd ed. (Springer 2011), Ch. VII (Oseen flow in exterior domains, n = 2 included: the uniqueness theorem for q-generalized solutions; exact theorem number to verify, VII.7.x). Also Finn–Smith (Arch. Rational Mech. Anal. 25, 1967); Babenko (Mat. Sb. 1973) for the asymptotics.
- There is no Stokes paradox at λ = 1 ≠ 0 drift.

**Cor U-0′ [PROVED from U-0 + U-0].** L_O is injective on Z₀. Also, if v ∈ Z₀ solves L_O v + ∇q = f and S_O f ∈ Z₀ (S_O := the exterior Oseen Dirichlet solution operator), then v = S_O f: the difference is a homogeneous D-solution tending to 0.
- **Application:** in 126's architecture (Oseen-e₁ DtN at R_e = 100, remnant ū′-terms booked on the exterior diagonal), 117's (T3) is exactly Cor U-0′. **CLOSED.**

**Thm U-2 (uniqueness = invertibility; all k) [PROVED].** Let Z be a Banach class and F a data class. Let S: F → Z with S L_ref = I on Z (for example S = S_O on Z₀ by Cor U-0′). Let B := L_w − L_ref: Z → F be bounded. Suppose the spectral radius r(SB|_Z) < 1, e.g. ‖(SB)^m‖_Z < 1 for some m. Then:
- L_w is injective on Z, i.e. (T3) holds.
- X̂ := (I + SB)⁻¹S satisfies X̂ L_w = I on Z.

If also L_ref S = I on F (S is an isomorphism), then r(SB|_Z) = r(BS|_F), since SB = S(BS)S⁻¹. So the right-Neumann certificate ‖(BS)^m‖_F < 1 gives the same conclusion.

*Proof.* Take v ∈ Z with L_w v = 0. Then 0 = S(L_ref + B)v = (I + SB)v, and I + SB is invertible on Z, so v = 0. The identity (I + SB)⁻¹S(L_ref + B) = (I + SB)⁻¹(I + SB) = I on Z gives the second claim. ∎

**Cor U-2′.** (T3) is never an independent ledger item. Whoever certifies the exterior inverse (110 K, 113/124 ‖K^m‖, 126's remnant) in a class containing the continuation proves (T3) at the same time. **Requirement:** that certificate must be done in Z₀ (or in "Oseenlet border ⊕ remainder" with the border spanning Z₀'s leading terms), not in 124's windows or L²u.

**B maps Z₀ into divergence form [PROVED].** div ū′ = div v = 0 gives B_w v = ū′·∇v + v·∇ū′ = ∇·(ū′⊗v + v⊗ū′), and

  |ū′⊗v + v⊗ū′| ≤ 2‖ū′‖_{Z₀}‖v‖_{Z₀}(1+r)^{−1}(1+s)^{−1}.

This is the Finn–Smith critical data class. The single cited analytic input for the Z₀ route is then:

- **(FS)** ‖S_O∇·G‖_{Z₀} ≤ C_FS·sup(1+r)(1+s)|G|. This is the 2D Finn–Smith / Guillod–Wittwer bilinear estimate. **Possible log loss to be checked against the source. If it loses a log, Z₀ must carry a log weight.**

**Prop U-3 (why smallness cannot be the proof) [PROVED scaling; IND size].**
- sup_{r>R}(1+r)^{1/2}(1+s)^{1/2}|ū′| ≥ A = F/√(4πν) ≈ 2.24 for every R (take the wake axis, s ≈ 0). Hence the one-step bound 2C_FS‖ū′‖ does not improve with R.
- After the rescaling x → x/ν, which makes C_FS ν-free, the effective amplitude is F/(2ν√π) ≈ 12.8. So a perturbative sup-norm proof is off by at least ~10–45×. This is the exact analogue of 124's L³ criticality.
- **Heuristic gain [IND, not proved].** In the parabolic wake regime the *relative* coefficient perturbation is |ū′| ≈ d(x) = A x^{−1/2}, which is 0.22 at x = 100 and 0.07 at x = 1000. Integrating along the wake gives an accumulated effect ∫_R^∞ A x^{−3/2}dx ~ 2d(R). So the true r(S_O B_w) on {r > R} is plausibly O(d(R)), even though the sup-weight majorant is O(1).
- A proof would marching-estimate the linearized self-similar wake (Hermite/Mehler structure, cf. the `mehler*` tooling) with the potential region handled by (FS). **OPEN.**

## 3. k ≠ 0 (time-periodic analogue)

**Thm U-k [PROVED].** Let k ≠ 0, ū ∈ W^{1,∞}(Ω) real with div ū = 0, and let v ∈ Z_k solve

  ikΩv + ū·∇v + v·∇ū − νΔv + ∇q = 0 in Ω, v|_{∂Ω} = 0.

If |k|Ω > U√(g/ν) + w (notation of §0.1), then v = 0.

*Proof.*
1. **Pressure.** ∇q ∈ H⁻¹(Ω), so q = q₀ + c with q₀ ∈ L²(Ω) (exterior Nečas/Bogovskiĭ, Galdi Ch. III).
2. **Test the equation.** Test with v̄φ_R, where φ_R is a cutoff equal to 1 on r < R, 0 on r > 2R, with |∇φ_R| ≤ 2/R. The following terms tend to 0 as R → ∞, because v ∈ L² and ū, ∇ū ∈ L^∞:
   - the constant c gives ∫c v̄·∇φ_R = 0, since div v = 0 and v|_{∂Ω} = 0;
   - the pressure term |∫q₀v̄·∇φ_R| ≤ 2R⁻¹‖q₀‖‖v‖_{L²(R<r<2R)} → 0;
   - the convection term Re∫(ū·∇v)·v̄φ_R = −½∫|v|²ū·∇φ_R → 0;
   - the viscous cutoff term ν∫∇v:v̄⊗∇φ_R → 0.
3. **Resulting identity.** In the limit,

  ikΩ‖v‖² + ⟨ū·∇v, v⟩ + ⟨(∇ū)v, v⟩ + ν‖∇v‖² = 0,

   and ⟨ū·∇v, v⟩ ∈ iℝ.
4. **Real part.** ν‖∇v‖² = −⟨Sym(∇ū)v, v⟩ ≤ g‖v‖².
5. **Imaginary part.** |k|Ω‖v‖² ≤ |⟨ū·∇v, v⟩| + |⟨Asym(∇ū)v, v⟩| ≤ U‖∇v‖‖v‖ + w‖v‖² ≤ (U√(g/ν) + w)‖v‖².
6. **Conclusion.** If the strict inequality holds, then ‖v‖ = 0. ∎

**Numbers.** Model mean wake: Gaussian deficit + continuity ū₂ + source potential, F = 1.39, sup over r ∈ [ρ₀, 200ρ₀]. Source: `scripts/u131_energy.log` [IND]. One finds g ≈ w ≈ 2.73/ρ₀ and U ≈ 1.

| ρ₀ | g | threshold | k_* (min k covered) |
|---|---|---|---|
| 20 | 0.137 | 2.27 | 6 |
| 30 | 0.091 | 1.83 | 5 |
| 50 | 0.055 | 1.39 | 4 |
| 100 | 0.027 | 0.97 | 3 |
| 300 | 0.0091 | 0.55 | 2 |
| 1000 | 0.0027 | 0.30 | 1 |

**Making the thresholds rigorous.** g, w and U are three sups of the mean flow on Ω_ρ₀.
- For r ≤ 100 they come from pol_k16's mean mode, with interval evaluation.
- For r > 100 they come from the NK ball: ū = x̄₀ + δ, with sup|∇δ| bounded by the W-weight of 12/83 times r_NK.
- Only these three constants are needed. There is no operator certificate.

**Remaining k (1 ≤ k < k_*).** These go through Thm U-2 with S = the time-periodic Oseen inverse.
- For S: Galdi–Kyed time-periodic Oseen theory (Kyed, habilitation 2012; Galdi–Kyed in LMS LN 452, 2018; Galdi, ARMA 2013, for the 2D cylinder). Their k ≠ 0 part is the resolvent above. S L_ref = I on Z_k follows from Thm U-k with ū ≡ e₁ (g = w = 0), so **U-k also gives the reference uniqueness for every k ≠ 0.**
- Then a certificate r(SB) < 1 is needed. Low k are genuinely delicate: linearization about the *mean* flow is marginal at the shedding frequency on the full domain (Barkley, EPL 75, 2006). On Ω_ρ₀ with ρ₀ ≥ 20 the wavemaker is excluded, but that is not a proof.

**Coupled harmonics.** Thm U-k is for the k-diagonal L_w. If the exterior operator keeps x̄'s oscillating harmonics, then the system couples k to k ± j and includes k = 0. The energy argument then fails for the k = 0 component. Use Thm U-2 on the coupled system instead.

## 4. Status

| item | status | evidence |
|---|---|---|
| Function class Z₀ (k = 0), Z_k (k ≠ 0); Z₀ ⊂ D-class, contains the Oseenlet | CLOSED (PROVED) | §1, Lemma U-0 |
| L_O uniqueness in Z₀ (T3 under 126's Oseen-e₁ edge) | CLOSED (CITED Galdi Ch. VII + Lemma U-0) | Cor U-0′ |
| (T3) ⇔ exterior invertibility; free given r(SB) < 1 in Z | CLOSED (PROVED) | Thm U-2, Cor U-2′ |
| L_w uniqueness at k = 0 | REDUCED to r(S_O B_w)|_{Z₀} < 1 (same as 110 K); needs (FS) CITED | §2 |
| perturbative smallness at k = 0 in Z₀ | FAILS (PROVED scaling: R-independent, ≈ F/ν·const) | Prop U-3 |
| parabolic gain O(d(R)) | IND heuristic, OPEN | Prop U-3 |
| k ≠ 0 uniqueness, k ≥ k_*(ρ₀) | CLOSED (PROVED, criterion); numbers IND (model wake), need 3 certified sups | Thm U-k, u131_energy.log |
| k ≠ 0, 1 ≤ k < k_* (k ≤ 5 at ρ₀ = 20; k ≤ 2 at ρ₀ = 100) | REDUCED to Thm U-2 certificate | §3 |
| coupled-harmonic exterior | REDUCED to Thm U-2 | §3 |

**Minimal missing inputs:**
- (i) verify the Galdi theorem number and (FS), including a possible log;
- (ii) certify r(S_O B_w) < 1 in Z₀ at k = 0, and r(S_k B_w) < 1 for k < k_*;
- (iii) the three sups (U, g, w) on Ω_ρ₀ from pol_k16 plus the NK ball.

## 5. Self-referee

1. **Is Thm U-k too cheap?** The imaginary part uses the frequency gap |k|Ω and no smallness of ū′. The real part needs only g, and g → 0 like 1/ρ₀. Justifying the boundary terms needs v ∈ L². That holds in Z_k, but **(T2)'s continuation must be shown to be in H¹**. This is true if it is an exterior H¹-solution, e.g. produced by the DtN of such an operator. The Leray-part decay r^{−2} makes it plausible for compact data, but it is not proved for L_w.
2. **U ≈ 1 dominates the threshold.** A Galilean-type improvement (subtracting e₁) does not help: ⟨∂₁v, v⟩ is imaginary and not small. A weighted multiplier could sharpen it, but that was not tried.
3. **Model base flow.** The numbers are IND only. At ρ₀ = 20 the near wake is not self-similar, so g could be larger there. pol_k16's `x` layout was not decoded in this round.
4. **Citations.** I have not re-verified the theorem numbers against the books, and (FS) in 2D may carry a logarithm. Both are flagged; nothing downstream uses the constants.
5. **Thm U-2 is linear algebra.** Its content is the choice of Z, and it is only as strong as the certificate that gets done in that Z. 124's windows do not qualify (referee (a)(b)).
6. **Reproduce:** `python3 scripts/u131_energy.py` (≈ 30 s).
