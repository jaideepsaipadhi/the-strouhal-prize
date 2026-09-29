# mid_T2reg_LEMMA: leaf T2 (an NK zero is a classical, smooth, time-periodic NS solution)

Middle team, item mid-T2-regularity. This is pure mathematics: nothing was run and there is no MORNING_RUNS entry.
It closes ASM_THEOREM leaf T2 ("MISSING, write-up only"), subject to the hypotheses (H0)–(H3) below, which name exactly what is used.
Conventions are those of ASM_THEOREM §0: 𝒟 = {r > 1}, ν = 1/25, s = Ωt, u = e₁ + v, v = ∇^⊥ψ with ∇^⊥ chosen so that curl ∇^⊥ψ = −Δψ = ω.
The norms are the adopted ones, ASM_NORM_RB (R-b) with ρ = 1 (ASM_THM_RHO). Ŵ = Ŵ_h and V = (1+r)^σ with σ > 0.

## 0. What is used from X (the complete list)

For x = (ψ, ω, Ω, D) ∈ X:
- (X1) Wiener structure. Every seminorm has the form Σ_k N(x_k) with ρ = 1 (any ρ ≥ 1 works). Consequences:
  - The harmonic projections P_k are bounded.
  - The time shift (S_τ x)_k = e^{ikτ} x_k is a linear isometry of X.
  - τ ↦ S_τ x is continuous, by dominated convergence in the ℓ¹ sums.
- (X2) Velocity seminorms a₀ = |∇ψ₀|_{C^α_Ŵ} and a₁ = Σ_{j≠0} |∇ψ_j|_{C^α_{Ŵ²V}}. What is used:
  - ∇ψ_k is continuous on 𝒟̄, with a Hölder part up to r = 1;
  - |v₀| ≤ a₀Ŵ⁻¹ and |v_k| ≤ a₁,k/(Ŵ²V), with Σ_k a₁,k = a₁;
  - the elementary bound Ŵ² ≥ 1+r (since s_h ≥ 0, ASM_WNORM), hence Ŵ²V ≥ (1+r)^{1+σ}.
- (X3) Vorticity seminorms e = |ω₀|_{C^α_Ŵ} and d = Σ_{k≠0} |k||ω_k|_{C^α_{Ŵ³V}}. Only the facts that ω_k is bounded and continuous, with |ω_k| ≤ d_k/(|k|(1+r)^{3/2+σ}), are used. b is not used.
- (X4) F: X → Y is a bounded quadratic polynomial (ASM_THEOREM §8.1 and ASM_NORM_RB §4), so it is real-analytic. The phase row ℓ(x) = F_phase(x) is a bounded linear functional that involves only the harmonics k = ±1.

Hypotheses on the formulation, all of them either design statements or the NK leaf N0:
- (H0) F is the vorticity–streamfunction NS system posed on all of 𝒟. For every k it has these rows:
  - F_ω,k = ikΩω_k + (∂₁ω)_k + Σ_{j+l=k} ∇·(ω_l v_j) − νΔω_k (flux form; J(ψ,ω) = ∇·(ω∇^⊥ψ));
  - F_ψ,k = Δψ_k + ω_k;
  - the wall rows ψ_k = ∂_rψ_k = 0 at r = 1, as exact trace conditions (the continuum rows, not the Thom/Wood discretisation);
  - the D row, which is an auxiliary identity D = 𝒟[ω₀] and plays no role below.

  The DtN rows at r = R must be an exact rewriting of the full nonlinear problem in r > R, not a linear Oseen closure. **If the far field is closed by the linear Oseen DtN with the nonlinear terms for r > R dropped, the zero solves Oseen there and NOT NS, and T2 is false.** D3_EXTERIOR's L_λ = T_R + Δ_R and the forward team's "decay beyond R" items indicate that the full exterior is intended. The assembly team must state this in the theorem file.
- (H1) N0 as used by NK: A is injective, and p(r) < 0. Hence ‖I − A DF(x)‖ ≤ Z₀ + Z₂r < 1 on the ball (quadratic F, §8.1), so DF(x*) is an isomorphism X → Y.
- (H2) x* ∈ Fix(S): u(Rx, t+T/2) = Ru(x,t) with R(x₁,x₂) = (x₁,−x₂). In harmonics, u_k(Rx) = (−1)^k R u_k(x).
- (H3) Ω* > 0 (the enclosure is near 0.36).

## 1. Statement

**Lemma T2.** Assume (X1)–(X4) and (H0)–(H3), and let x* = (ψ*, ω*, Ω*, D*) ∈ X with F(x*) = 0. Set T* = 2π/Ω* and u(x,t) = e₁ + Σ_k ∇^⊥ψ*_k(x) e^{ikΩ*t}. Then there is a p such that:
- (a) u, p ∈ C^∞(𝒟̄ × ℝ) and both are T*-periodic. u is real-analytic in t, uniformly on compact subsets of 𝒟̄. The Fourier coefficients satisfy Σ_k e^{δ|k|} N(x*_k) < ∞ for some δ > 0. So, a posteriori, x* lies in the ρ = e^δ > 1 Wiener space.
- (b) ∂_t u + (u·∇)u + ∇p = νΔu and div u = 0 hold pointwise in 𝒟̄ × ℝ, and p is single-valued.
- (c) u = 0 on ∂B, and sup_t |u(x,t) − e₁| ≤ (a₀ + a₁)(1+|x|)^{−1/2} → 0.

## 2. Proof

**Step 0 (reconstruction).** By (X2), Σ_k sup|v_k| ≤ a₀ + a₁ < ∞, so the series for u converges uniformly on 𝒟̄ × 𝕋. Also ψ_{−k} = ψ̄_k, so u is real.
- Since ∇·∇^⊥ = 0, div u = 0.
- By (X3), ω = Σω_k e^{iks} converges uniformly, and curl u = ω by the F_ψ rows.
- Wiener absolute convergence identifies the convolution Σ_{j+l=k} ω_l v_j with the k-th coefficient of ωv.
- So F(x*) = 0 says that, for each k and in 𝒟'(𝒟),
  (E_k)  ikΩω_k + ∇·((ωu)_k) − νΔω_k = 0.

  Here ∇·(e₁ω_k) = ∂₁ω_k, and u includes e₁ at k = 0.

(c) follows at once. On r = 1 we have ψ_k = 0, so ∂_θψ_k = 0, and ∂_rψ_k = 0. Since ∇ψ_k is continuous up to the wall (X2), v_k = 0 there, and the uniform convergence gives u = 0 on ∂B. The decay bound holds because Ŵ ≥ (1+r)^{1/2} and Ŵ²V ≥ 1+r.

**Step 1 (time-analyticity, from the NK structure alone).** Let F̃ be F with the phase row deleted.
1. F̃ commutes with S_τ. Every row is k-diagonal or a k-convolution, the DtN_k depend only on k, and the D row sees only k = 0.
2. So S_τ x* is a zero of F̃ for every τ.
3. Consider Φ(c, y) = (F̃(y), ℓ(y) − c). By (X4), Φ is analytic, and D_yΦ(0, x*) = DF(x*) is an isomorphism by (H1).
4. The analytic implicit-function theorem in Banach spaces (Deimling, *Nonlinear Functional Analysis*, Thm 15.3; Zeidler I, §4.7) gives an analytic curve c ↦ y(c) with y(0) = x*. Every zero of F̃ in a neighbourhood U of x* equals y(ℓ(y)).
5. By (X1), S_τ x* ∈ U for |τ| < τ₀. Hence S_τ x* = y(g(τ)) with g(τ) = ℓ(S_τ x*). Since ℓ sees only k = ±1, g(τ) = αe^{iτ} + ᾱe^{−iτ}, a trigonometric polynomial.
6. So τ ↦ S_τ x* is real-analytic into X near τ = 0, and by the group property near every τ. It extends holomorphically to a strip |Im τ| < δ with values in the complexified X.
7. P_k is bounded, and P_k S_τ x* = e^{ikτ}x*_k. So the n-th derivative at 0 is Σ(ik)^n x*_k, and Cauchy estimates give Σ_k |k|^n N(x*_k) ≤ ‖∂_τ^n S_τx*|₀‖_X ≤ C n! δ^{−n}.
8. Summing over n: Σ_k e^{δ'|k|} N(x*_k) < ∞ for δ' < δ. This is the claim about ρ in (a).

Consequence used below. For every s ≥ 0 and every bounded 𝒪_ρ = {1 < r < ρ}:
  (T_s)  Σ_k (1+|k|)^s ( sup|v_k| + sup|ω_k| + sup_{𝒪_ρ}|ψ_k| ) < ∞.

The bound on sup_{𝒪_ρ}|ψ_k| comes from ψ_k = 0 at r = 1: integrating radially gives sup_{𝒪_ρ}|ψ_k| ≤ (ρ−1) sup|v_k|.

Remark: this step avoids any global parabolic time-regularity argument. Such an argument would be needed otherwise, because time regularity is not a local property. Serrin's example u = a(t)∇h(x), with h harmonic, solves NS locally for any a(t).

**Step 2 (the pressure, and why it is single-valued).** Define the distribution G_k := ikΩu_k + ((u·∇)u)_k − νΔu_k ∈ 𝒟'(𝒟). By Step 3 it lies in W^{−1,q}_loc(𝒟̄) for all q < ∞.

Use the identity (u·∇)u = ∇(|u|²/2) + ω e₃×u, together with curl(ω e₃×u) = ∇·(ωu). Then ⟨G_k, ∇^⊥χ⟩ = ±⟨(E_k), χ⟩ = 0 for every χ ∈ C_c^∞(𝒟).

The compactly supported divergence-free fields on 𝒟 are exactly ∇^⊥C_c^∞(𝒟) ⊕ span{η(r)e_θ}, where η ∈ C_c^∞(1,∞) and ∫η = 1. (The stream function of η e_θ is ∫_1^r η, which is 1 at infinity.) Also, if ∫η₁ = ∫η₂ then (η₁ − η₂)e_θ ∈ ∇^⊥C_c^∞. So c_k := ⟨G_k, η e_θ⟩ does not depend on η.

By de Rham's lemma, valid in any domain (Galdi 2011, Lemma III.1.1; Temam, Prop. I.1.1), G_k = −∇p_k with p_k single-valued if and only if c_k = 0.

- Even k (including k = 0), by parity. From (H2), G_k(Rx) = (−1)^k R G_k(x), because each term of G_k is R-equivariant and e₁ is R-invariant. On the other hand, e_θ(Rx) = −R e_θ(x). The change of variables x = Ry then gives c_k = −c_k = 0.
  Parity is genuinely needed at k = 0. The decay in (X2)–(X3) is too weak there: ∮|ω₀||u| does not tend to 0.
- Odd k, by decay. Take η = ρ⁻¹η₁(r/ρ), supported in A_ρ = {ρ < r < 2ρ}. Then |η| ≲ ρ⁻¹, |Δ(ηe_θ)| ≲ ρ⁻³, and |A_ρ| ≲ ρ². The gradient part pairs to 0 with η e_θ, and the viscous term can be integrated by parts. So
  |c_k| ≤ |k|Ω ρ⁻¹∫_{A_ρ}|v_k| + ρ⁻¹∫_{A_ρ}|(ωu)_k| + νρ⁻³∫_{A_ρ}|v_k|.

  For odd k, (ωu)_k = ω_k e₁ + Σ_{j+l=k} ω_l v_j. Each term is bounded pointwise by a summable Wiener coefficient times (1+r)^{−1−σ}:
  - ω_k: (1+r)^{−3/2−σ};
  - ω₀v_k: (1+r)^{−1/2}·(1+r)^{−1−σ};
  - ω_k v₀: (1+r)^{−3/2−σ}·(1+r)^{−1/2};
  - j, l ≠ 0: products of both kinds.

  So |c_k| ≲ (|k| + 1)ρ^{1−(1+σ)} = O(ρ^{−σ}) → 0. Hence c_k = 0.

  **This is the one place where σ > 0 (V) and Ŵ²V on v_{k≠0} are essential.** With only W|∇ψ_k| (the uncapped §8.4 option), v_k ~ Γ_k/(2πr) is allowed. The argument then fails, and a nonzero exterior circulation Γ_k would give a multivalued pressure (an azimuthal body force c_k e_θ/r), so the zero would not be an NS solution. The Kelvin argument in ASSEMBLY_LOG (line 89) presupposes single-valued p and is therefore circular without this decay.

Summing over k (Step 3 gives Σ(1+|k|)^s‖∇p_k‖ < ∞) produces a real p(x,t), normalised for instance by p_k(x₀) = 0.

**Step 3 (spatial bootstrap per harmonic, up to the wall).** Fix q ∈ (2, ∞) and nested annuli 𝒪 ⋐ 𝒪' ⋐ 𝒪'' (bounded, all containing the wall). Set
  H(m,s): Σ_k (1+|k|)^s ‖u_k‖_{W^{m,q}(𝒪)} < ∞ for every such 𝒪.

Base cases:
- H(0,s) for all s holds by (T_s).
- H(1,s) for all s: apply Gilbarg–Trudinger Thms 9.11 and 9.13 (local W^{2,q}, with Dirichlet data ψ_k = 0 on the wall portion) to Δψ_k = −ω_k:
  ‖ψ_k‖_{W^{2,q}(𝒪)} ≤ C(‖ω_k‖_{L^q(𝒪')} + ‖ψ_k‖_{L^q(𝒪')}).
  Weight by (1+|k|)^s and use (T_s). The constant C does not depend on k.

Induction step: from H(m,·) and H(m+1,·) for all s, deduce H(m+2,s) for all s. By Step 2, (u_k, p_k) solves the steady Stokes system
  −νΔu_k + ∇p_k = f_k := −ikΩu_k − ((u·∇)u)_k,  div u_k = 0,  u_k|_{r=1} = 0.
- The pressure is bounded by Nečas's inequality (Galdi Ch. III):
  ‖p_k − p̄_k‖_{L^q(𝒪')} ≤ C(|k|Ω‖u_k‖_{L^q} + ‖((u·∇)u)_k‖_{L^q} + ν‖u_k‖_{W^{1,q}}), with all norms on 𝒪''.
- Local interior and near-boundary Stokes regularity (Cattabriga; ADN; Galdi 2011, Ch. IV, the local estimates near a smooth boundary portion) give
  ‖u_k‖_{W^{m+2,q}(𝒪)} + ‖∇p_k‖_{W^{m,q}(𝒪)} ≤ C_m(‖f_k‖_{W^{m,q}(𝒪')} + ‖u_k‖_{W^{1,q}(𝒪')} + ‖p_k − p̄_k‖_{L^q(𝒪')}),
  with C_m independent of k, because ikΩu_k is treated as data.
- Estimate f_k with (1+|j+l|)^s ≤ (1+|j|)^s(1+|l|)^s and the algebra property of W^{m,q}(𝒪') (q > 2; for m = 0 use W^{1,q} ⊂ L^∞):
  Σ_k (1+|k|)^s ‖((u·∇)u)_k‖_{W^{m,q}} ≤ C (Σ(1+|j|)^s‖u_j‖_{W^{max(m,1),q}})(Σ(1+|l|)^s‖u_l‖_{W^{m+1,q}}) + Σ(1+|k|)^s‖u_k‖_{W^{m+1,q}}.
  The last term is e₁·∇u_k.
- The term |k|‖u_k‖_{W^{m,q}} is controlled by H(m, s+1).

So H(m,s) holds for all m and s. By Sobolev embedding, Σ_k |k|^n ‖∂^β u_k‖_{C(𝒪̄)} < ∞ and Σ_k |k|^n ‖∂^β ∇p_k‖_{C(𝒪̄)} < ∞ for all n and β. So u, p ∈ C^∞(𝒪̄ × ℝ) for every bounded 𝒪, and hence in C^∞(𝒟̄ × ℝ). (For u, (a) also gives analyticity in t.)

**Step 4 (classical equations).** Summing G_k = −∇p_k over k gives the momentum equation in 𝒟'. Every term is continuous by Step 3, so it holds pointwise, including up to r = 1 by continuity. Together with Step 0 and (c), this proves (a)–(c). ∎

## 3. Notes for the assembly team (honest status)

- PROVED here, conditional on (H0)–(H3) and the R-b norm facts (X1)–(X4): leaf T2, including real-analyticity in t and the single-valued pressure.
- Flagged hypothesis (H0): the far field must be the full nonlinear problem, not a linear Oseen closure. This belongs in ASM_THEOREM §2.3.
- Flagged norm requirement: σ > 0 on the k ≠ 0 velocity weight (a₁ in Ŵ²V) is used essentially, for the circulation of the odd harmonics. The uncapped §8.4 alternative does NOT support T2 without an extra zero-circulation row or proof.
- Flagged typo: ASM_THEOREM §2.1 has the parity of ω_k swapped relative to Theorem item 2. With ω a pseudoscalar, even k gives ω_k odd in x₂ and odd k gives ω_k even in x₂, as in ASM_R7_PARITY and ASM_NORM_RB §5(ii).
- Not used: b, the graph term, the D row, and every numerical constant. T2 needs no numbers.
- Citations are standard. The exact theorem numbers in Galdi Ch. IV (local near-boundary Stokes estimates) are cited by chapter and should be pinned when the final text is written.
