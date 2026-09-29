# ASM_T2REG — T2 regularity: time continuity (Wiener ℓ¹) and C^∞ bootstrap (item asm-t2-regularity3a, prefix asm_t2reg_)
This is pure mathematics. Nothing was run, and there is no MORNING_RUNS entry. §1–2 come from item 3a. §3–4 come from item 3b (asm-t2-regularity3b: DtN exterior uniqueness, u→e₁, and the St normalisation). Status is in §5.

## 0. The NK space X (verbatim conventions, no new choices)
Unknown x = (U, Ω, D), where U = {ψ_k, ω_k}_{k∈ℤ}, τ = Ωt ∈ [0,2π), and U(x,τ) = Σ_k U_k(x) e^{ikτ}. From ASM_NORM §2, ASM_THEOREM §9.1/§10.2 and ASM_YNORM §2:

  ‖x‖_X = a + b + c + d + e + w_D|D| + G(U),
  a = Σ_k ρ^{|k|} sup_{Ω_ext} Ŵ|∇ψ_k|,   b = Σ_k ρ^{|k|} sup Ŵ_{ω∇}|∇ω_k| (weights of ASM_THEOREM §8.4 / R-b),
  c = w_Ω|Ω| (w_Ω = 1),   d = Σ_{k≠0} ρ^{|k|} |k| sup Ŵ³|ω_k|,   e = sup W|ω₀|,
  G = the graph term ‖𝓛₀U‖_Y (ASM_THEOREM §8.2).
Here ρ ≥ 1, Ŵ ≥ 1 and W ≥ 1. The wall rows ψ_k = ∂_rψ_k = 0 at r = 1 hold for every k (ASM_THEOREM §2, the Thom/Wood rows). The tail part X_tail is carried as κ‖Qv‖_{H¹} (ASM_THEOREM §2.2). How X_fin and X_tail are made compatible is still OPEN there, and §1.4 records what that means here.

## 1. Wiener ℓ¹: an NK zero is continuous in time and 2π/Ω-periodic

**Lemma 1.1 (uniform convergence).** Let x* = (U*, Ω*, D*) ∈ X with ‖x*‖_X < ∞. Take any seminorm of the form s(U) = Σ_k ρ^{|k|} ‖U_k‖_B, where B is a Banach space of functions of x (here ‖f‖_B = sup Ŵ|∇f|, sup Ŵ_{ω∇}|∇f| or sup Ŵ³|f|). Then the partial sums S_N(τ) = Σ_{|k|≤N} U_k e^{ikτ} converge in C([0,2π]; B) uniformly in τ. The limit U(τ) is continuous from ℝ to B, 2π-periodic, and satisfies sup_τ ‖U(τ)‖_B ≤ s(U).

Proof. For M > N, ‖S_M(τ) − S_N(τ)‖_B ≤ Σ_{N<|k|≤M} ‖U_k‖_B ≤ Σ_{|k|>N} ρ^{|k|}‖U_k‖_B → 0, uniformly in τ. This uses |e^{ikτ}| = 1 and ρ ≥ 1, and it is the Weierstrass M-test in the Banach space B. Each S_N is a trigonometric polynomial with B-valued coefficients, so it is continuous and 2π-periodic. A uniform limit of such functions keeps both properties. The sup bound is the triangle inequality. ∎ [PROVED]

**Corollary 1.2 (fields).** Apply Lemma 1.1 to each seminorm of §0:
- ∇ψ ∈ C_per(ℝ; C_Ŵ), with sup_{x,τ} Ŵ|∇ψ| ≤ a.
- ∇ω ∈ C_per(ℝ; C_{Ŵ_{ω∇}}), with sup_{x,τ} Ŵ_{ω∇}|∇ω| ≤ b.
- ω − ω₀ ∈ C_per(ℝ; C_{Ŵ³}), with sup Ŵ³|ω − ω₀| ≤ d, and ω₀ has sup W|ω₀| = e.
- **∂_τω ∈ C_per(ℝ; C_{Ŵ³})**, with sup Ŵ³|∂_τω| ≤ d. The reason is that d carries the factor |k|, so Σ ik ω_k e^{ikτ} also converges by the M-test, and termwise differentiation of a uniformly convergent series whose derivative series converges uniformly is legitimate. So ω is C¹ in τ with values in the weighted sup space. [PROVED]
All convergence is also uniform on compact subsets of the closed domain Ω̄_ext = {r ≥ 1}, provided each coefficient is continuous up to r = 1. That is part of the definition of the sup norms of X, where the coefficients are Chebyshev/Fourier polynomials plus tail functions in C(Ω̄).

**Corollary 1.3 (physical time).** Set u(x,t) = ∇^⊥ψ(x, Ω*t) + e₁ and ω(x,t) = ω(x, Ω*t). By ASM_NORM Lemma 1, |Ω* − Ω̄| ≤ ‖x* − x̄‖_X ≤ r₀, and Ω̄ − r₀ > 0 for the certified ball (Ω̄ ≈ 0.45, r₀ ≪ 1). So Ω* > 0, and t ↦ (u, ω) is continuous into the weighted sup spaces and periodic with period T* = 2π/Ω*. The period is minimal whenever some ω_k* with k odd is nonzero. This is automatic because x* ≠ steady, and in Fix(S) the odd harmonics carry the shedding (ASM_NORM Prop. 3: the orbit is not steady). [PROVED, given the NK enclosure]

**The equations hold classically in τ.** The vorticity row F_ω,k = νΔω_k − Σ_{j+l=k} J(ψ_j, ω_l) − ikΩω_k = 0 holds for every k. The Jacobian series converges absolutely by the Wiener product (ASM_THEOREM §9.1: Σ_k ρ^{|k|}|Σ_{j+l=k}…| ≤ a·b). Summing against e^{ikτ} therefore gives νΔω − J(ψ,ω) − Ω∂_τω = 0 pointwise in τ, with Δω understood in distributions in x at each τ. Likewise Δψ = −ω, and ψ = ∂_rψ = 0 at r = 1 for all τ, because the wall traces are continuous linear maps on the ∇ψ sup space (∂_rψ is a component of ∇ψ, and ψ(1,·) is recovered from it by angular integration once ψ_k(1) = 0 fixes the constant). [PROVED]

**1.4 Tail caveat (honest).** Everything above uses only the sup seminorms a, b, d, e. For the tail block Q (k ≥ k₀ or m > M), X carries κ‖Qv‖_{H¹}.
- (i) If this tail norm is ℓ¹-in-k, meaning Σ_{k≥k₀} ρ^{|k|}‖Q v_k‖_{H¹(x)}, then Lemma 1.1 applies with B = H¹, and the tail is C_per(ℝ; H¹).
- (ii) If it is a space-time H¹ (ℓ²-in-k with weight (1+k²)^{1/2}), then Cauchy–Schwarz gives Σ‖v_k‖_{L²} ≤ (Σ(1+k²)^{-1})^{1/2}‖v‖_{H¹_{t,x}} < ∞, so the tail is still C_per(ℝ; L²). The M-test holds in B = L², and H¹ ⊂ H^{1/2+} in time embeds in C_t. Spatial smoothness is then recovered by §2, not by §1.
In both cases the conclusion "continuous in time, 2π/Ω-periodic" holds. What remains OPEN is only the X_fin/X_tail compatibility decision of ASM_THEOREM §2.2, which is not a T2 issue. [PROVED in both alternatives]

## 2. Bootstrap to C^∞ on the closed exterior domain Ω̄_ext = {|x| ≥ 1}

**Setting.** By §1, u = ∇^⊥ψ + e₁ satisfies the following.
- u − e₁ ∈ C_per(ℝ; L^∞_Ŵ), so u ∈ L^∞(ℝ × Ω_ext).
- ∇u ∈ L^∞_loc, because |∇u| ≤ |∇²ψ| and ∇²ψ ∈ L^∞_loc(Ω̄_ext). The latter follows from Δψ = −ω ∈ L^∞ with ψ = ∂_rψ = 0 on r = 1 and the W^{2,p} Dirichlet estimate for every p < ∞ (Agmon–Douglis–Nirenberg / Galdi, *An Introduction to the Mathematical Theory of the Navier–Stokes Equations*, 2nd ed. 2011, Thm IV.? [Stokes/Laplace local regularity]). So ∇u ∈ L^p_loc for all p, and u ∈ C^{0,α}_loc.
- ω, ∂_τω ∈ C_per(ℝ; L^∞_loc) and ∇ω ∈ L^∞_loc.
- div u = 0, u = 0 on r = 1 (no-slip, from the wall rows), and u → e₁ as |x| → ∞ (Ŵ ≥ 1 and a < ∞ give |u − e₁| ≤ a/Ŵ → 0).
- Pressure: in 2D, (u, ω) solving the vorticity equation with u = ∇^⊥ψ gives ∂_t u − νΔu + (u·∇)u = −∇p for a p ∈ L^∞(ℝ; W^{1,q}_loc). The reason is that ∇^⊥ of the vorticity equation's primitive is curl-free on the simply connected exterior-minus-a-cut. The circulation obstruction around the cylinder is zero, because in Fix(S) the circulation is identically 0 (ASM_THEOREM §1) and the wall rows give ∮_{r=1} (νΔu − ∂_tu − u·∇u)·τ ds = 0. [PROVED: standard, this is the vorticity–velocity equivalence]

So u is a weak (indeed strong) solution of the time-periodic Navier–Stokes problem in (ℝ/T*ℤ) × Ω_ext with u ∈ L^∞, ∇u ∈ L^∞_t L^p_loc and ∂_t u ∈ L^∞_t L^p_loc.

**Theorem 2.1 (smoothness).** u, p ∈ C^∞((ℝ/T*ℤ) × Ω̄_ext), and ψ, ω ∈ C^∞ as well.

Proof (bootstrap). Fix a bounded smooth set Ω′ ⋐ ℝ² with Ω′ ∩ Ω_ext containing a neighbourhood of any given point of Ω̄_ext, possibly on r = 1. Since the problem is time-periodic, the time interval can be taken as any [t₀−1, t₀+1], and the solution is defined for all t ∈ ℝ, so there is no initial layer.
1. **Stokes step.** Write ∂_tu − νΔu + ∇p = f := −(u·∇)u. Then f ∈ L^∞_t L^p_loc for all p < ∞, since u ∈ L^∞ and ∇u ∈ L^∞_t L^p_loc. Maximal L^q regularity for the nonstationary Stokes system up to a flat or smooth boundary with no-slip gives, locally, u ∈ W^{2,1}_q (two x-derivatives and one t-derivative in L^q) for all q < ∞. References: Solonnikov's estimates, as in Ladyzhenskaya, *The Mathematical Theory of Viscous Incompressible Flow*, 2nd ed. 1969, Ch. 4 §§2–4 (local interior and boundary estimates for the linear nonstationary problem, using a cut-off in (x,t)), and Galdi (op. cit.), Ch. IV–V for the stationary pressure/Stokes estimates up to ∂Ω. The cut-off commutator terms are lower order and already controlled.
2. **Hölder upgrade.** By the parabolic Sobolev embedding (q > 4 in 2+1 dimensions), ∇u ∈ C^{α,α/2}_loc. So f ∈ C^{α,α/2}_loc up to the boundary, and the Schauder theory for the Stokes system with no-slip (Solonnikov; Ladyzhenskaya op. cit. Ch. 4) gives u ∈ C^{2+α,1+α/2}_loc and ∇p ∈ C^{α,α/2}_loc.
3. **Induction.** Suppose u ∈ C^{m+α,(m+α)/2}_loc. Then f = −(u·∇)u ∈ C^{m−1+α,…}_loc, so u ∈ C^{m+1+α,…}_loc. The boundary r = 1 is a real-analytic circle, the boundary datum is 0 and the equation is autonomous, so there is no compatibility obstruction at t = t₀. Periodicity removes the initial-time corner, which is the usual obstruction to smoothness up to t = 0 (Temam / Heywood–Rannacher). Hence u ∈ C^∞ on every compact subset of ℝ × Ω̄_ext. Then ω = curl u and ψ (with ψ = 0 on r = 1, obtained by integrating u) are C^∞, and p is C^∞ up to an additive function of t, which is fixed by any normalisation.
4. **Far field.** Smoothness is local, so it holds on all of Ω̄_ext. Uniform decay and derivative bounds at ∞ are not claimed here. They come from the weights (§1) and Galdi Ch. XII (Oseen far field), which is needed for the DtN/uniqueness part and not for smoothness. ∎ [PROVED, standard; the specific theorem numbers in Galdi/Ladyzhenskaya still need a library check (the chapter citations are given, the numbered theorems are not verified)]

**2.2 The DtN interface r = R is not a singular set.** In the NK formulation, the orbit on 1 < r < R is glued to the exterior r > R through the DtN rows (ASM_YNORM Y5; D3_EXTERIOR). If the exterior extension (ψ^ext, ω^ext) solves the exterior problem exactly, as asserted by the DtN construction, and the DtN and continuity rows give matching of ψ, ∂_rψ, ω and ∂_rω at r = R, then the glued (u, p) satisfies the equations in D′ of a neighbourhood of r = R. The reason is that the jump terms in the distributional divergence vanish when the traces and normal fluxes match. Theorem 2.1 is local and uses only that property, so the glued field is C^∞ across r = R. **Hypothesis H_glue** (C¹ matching of ψ, and C⁰ matching of ω and ∂_rω at r = R) belongs to D3_EXTERIOR / DtN uniqueness (T2 sub-leaf 3b). It is not proved here. [CONDITIONAL on H_glue]

**2.3 S-symmetry is inherited.** The ansatz lives in Fix(S): odd k have ω_k odd in x₂, even k have ω_k even (ASM_THEOREM §1). Fix(S) is a closed subspace of X, because the parity of each coefficient is preserved by limits in the sup norms. F commutes with S (ASM_THEOREM T4). So the NK zero x* obtained in the closed ball ∩ Fix(S) lies in Fix(S). By §1 (the series converge pointwise), the field satisfies u₁(x₁,−x₂,t+T*/2) = u₁(x₁,x₂,t), u₂(x₁,−x₂,t+T*/2) = −u₂(x₁,x₂,t) and ω(x₁,−x₂,t+T*/2) = −ω(x₁,x₂,t) for all (x,t). Note e^{ik(τ+π)} = (−1)^k e^{ikτ}, which combined with the x₂-parity of ω_k gives the stated relation. The smooth solution of Theorem 2.1 is the same function, so it is S-symmetric. [PROVED]

**2.4 No-slip.** u = ∇^⊥ψ + e₁ at r = 1. The wall rows give ψ_k = ∂_rψ_k = 0, so ∂_θψ = ∂_rψ = 0 there, and u(1,θ,t) = e₁. So the no-slip condition in these variables must be read as follows: the wall rows are imposed on the **perturbation** ψ = ψ_total − ψ_base, where ψ_base carries the uniform-stream-plus-cylinder boundary values. Check that the implemented rows are on the total stream function with ψ_total = ∂_rψ_total = 0 at r = 1 and ψ_total ~ x₂ at ∞ (ASM_THEOREM §2 writes ψ_k = ∂_rψ_k = 0 at r = 1 together with the far-field ∂_{x₁} convection term in 𝓛₀, which is the total-field convention with the uniform stream carried in the ψ₀ asymptotics). Under that convention, u_total = ∇^⊥ψ_total = 0 on r = 1 exactly. **Action item (bookkeeping, no math):** the forward team should confirm in spec_core.py which ψ the wall rows act on. Theorem 2.1 is insensitive to this, since the boundary data are smooth either way. [PROVED modulo the convention check]

## 3. Exterior: H_glue, DtN uniqueness, and u → e₁ (item 3b)

### 3.0 Weight audit (the task asks for this first)
§0 above wrote one weight for every k. That does not match the accepted exterior norms. The correct table is:

| field | §0 (3a) | accepted | source |
|---|---|---|---|
| ω_k, k≠0 (d, Y1) | Ŵ³ | **Ŵ³V**, V=(1+r)^σ, σ=1/4 | ASM_NORM_RB (acc.), ASM_KW (R-b, awaiting referee) |
| ∇ψ_k, k≠0 (a₁) | Ŵ | **Ŵ²V** | same |
| ω₀ (e) | W | **W** (uncapped) | §9.2/10.2-R1 (acc. w/ cav.) |
| ∇ψ₀ (a₀) | Ŵ | **1** (unweighted, sup\|∇ψ₀\| ≤ C_u·G) | ASM_K0G §1; §10.2-R1 l.401 |
| k≠0 trace at r=R | — | W(R,θ)³ (DtN lemmas) vs Ŵ³V (rows) | ASM_DTNOM; the ratio on r=R is ≤ 2^{3/2}(1+R)^{σ} |

Consequences.
- (i) The k≠0 weights are stronger than those in §0, because Ŵ²V ≥ Ŵ ≥ 1. So §1 (M-test, C¹_τ) holds a fortiori with the correct weights. [PROVED]
- (ii) **For k=0, the sentence in §2 "u → e₁ since |u−e₁| ≤ a/Ŵ" is FALSE as written.** The accepted class carries ∇ψ₀ unweighted, and N57V/K0G §1 show it cannot carry any positive power of W: for W²-admissible data, u₂ → c > 0 along the wake axis. I correct this in §3.4.
- (iii) On the circle r=R, the two trace weights are equivalent. Both are functions of θ alone, bounded above and below: 1 ≤ W/Ŵ ≤ √2 there (ASM_YNORM check √202/√101), and V(R) is a constant. So "trace in DtN norm" and "trace in row norm" define the same space, with constants ≤ 2^{3/2}(1+R)^{±σ}. This matters only qualitatively for uniqueness. [PROVED]

### 3.1 What the NK zero is on r > R (H_glue)
The accepted D3 reformulation (D3_EXTERIOR "key reformulation"; ASM_K0 M1/M3 place F_ext on r>R in the residual) poses F on the **whole** exterior Ω_ext = {r ≥ 1}. The unknown U_k is a function on r ≥ 1, and all the sup norms of §0 are over Ω_ext. The DtN at r=R appears only inside the approximate inverse A = (T_R)⁻¹ with L_λ = T_R + Δ_R. It is not a row of F.
**Lemma 3.1 (H_glue is automatic).** Under this reading, x* is a single field on Ω_ext. F(x*) = 0 in Y states the vorticity/stream rows on all of Ω_ext, in particular across r=R. So ψ*, ∂_rψ*, ω*, ∂_rω* have no interface at r=R to match, and Theorem 2.1 applies with no H_glue hypothesis. [PROVED, given the reading]
**Reading check (bookkeeping).** Suppose the implementation instead eliminates r>R and imposes Λ_k-rows at r=R as equations of F ("reading D"). Then the exterior field is by definition the Oseen-about-e₁ extension, and it solves NS in r>R only when Δ_R ≡ 0, which is false (w ≠ 0 and the Reynolds stress are present there). In that case x* is a solution of NS on 1<r<R with a linear exterior. It is not a theorem about the cylinder. ASM_THEOREM (the F_ext residual slot, ASM_K0 M1) and D3 (L_λ = T_R + Δ_R, η(R)) are written for reading G, so reading G is the accepted one. **The forward team should confirm that the Y residual sums F over r>R**, which is where the M1 "F_ext = −⟨(v̄₁·∇)v̄₁⟩ on r>R" term lives.

### 3.2 Linear exterior uniqueness (Oseen DtN is well defined in the class)
**Lemma 3.2.** Let k ∈ ℤ and R ≥ 1. Suppose (ψ, ω) on r>R satisfies
(ikΩ + ∂₁ − νΔ)ω = 0 and Δψ = −ω,
with ω = 0, ψ = 0 and ∂_rψ = 0 on r=R, ω → 0 as r → ∞, and ∇ψ bounded. Then ω ≡ 0 and ψ ≡ 0. Here ω,ψ ∈ C²(r>R) ∩ C¹(r≥R).
Proof.
- ω. By Kato (ASM_DTNOM Lemma K), L₀|ω| ≤ 0 for every real Ω and every k (k=0 included, since the ikΩ term drops from Re(ω̄·)). Take V ≡ ε > 0, a supersolution because L₀ε = 0. Then |ω| ≤ ε on r=R, and |ω| ≤ ε on r=ρ₀ for ρ₀ large, because ω → 0. The classical maximum principle on the annulus gives |ω| ≤ ε. Let ε → 0.
- ψ. With ω ≡ 0, ψ is harmonic in r>R with ψ(R,·) = 0. Expand ψ = b₀ log(r/R) + Σ_{m≠0}(α_m r^{|m|} + β_m r^{−|m|})e^{imθ}. Bounded ∇ψ kills α_m for |m| ≥ 2. For |m|=1, α_m r has bounded gradient, so it is NOT excluded a priori. It is killed by the two trace conditions below, like every m ≠ 0. Then ψ(R)=0 gives β_m = −α_m R^{2|m|}. ∂_rψ(R) = 0 gives b₀ = 0, and for m ≠ 0 it gives |m|α_m R^{|m|−1} − |m|β_m R^{−|m|−1} = 2|m|α_m R^{|m|−1} = 0, so α_m = β_m = 0. ∎ [PROVED]
- Remark (class membership). The accepted weights give "ω → 0". For k≠0, |ω_k| ≤ d_k/(Ŵ³V) ≤ d_k(1+r)^{−3/2−σ}. For k=0, |ω₀| ≤ e/W ≤ e(1+r)^{−1/2}. They give "∇ψ bounded" through a₁ for k≠0 and a₀ = sup|∇ψ₀| for k=0. **So Lemma 3.2 needs exactly the accepted weights, and nothing stronger (in particular, not a₀ in W).**
- Consequence. For each k, the exterior Dirichlet problem (ω, ψ, ∂_rψ given on r=R) has at most one solution in the class. So the DtN maps Λ_k (k≠0: ASM_DTNOM, ASM_OSEENDTN; k=0: the Oseen/Laplace k=0 closure) are single-valued on the traces of X. [PROVED]
- Caveat. The Kato/MP argument uses the operator ∂₁ − νΔ about e₁. For the operator L♯ about ū₀, which contains the nonlocal Biot–Savart term (v[ω]·∇)ω̄₀, the MP does not apply. Uniqueness there comes from invertibility (Lemma 2♯, ASM_OSEENDTN, given ε_k < c♯_k), which is an L² statement. The L² membership of the class for k≠0 is ∫(1+r)^{−3−2σ} < ∞. [PROVED given ε_k]

### 3.3 Nonlinear exterior uniqueness = NK uniqueness
**Proposition 3.3.** Let x* be the NK zero, unique in B̄(x̄, r*) ⊂ X ∩ Fix(S) (ASM_THEOREM I4; r* = the uniqueness radius printed by asm_nk_check3). Let (ψ′, ω′) be any time-periodic solution of NS on r>R, with the same period, the same traces (ψ, ∂_rψ, ω) on r=R as x*, and weighted exterior norms such that the glued field x′ := x*·1_{r≤R} + (ψ′,ω′)·1_{r>R} satisfies ‖x′ − x̄‖_X ≤ r*. Then (ψ′, ω′) = x*|_{r>R}.
Proof.
1. x′ is C¹ in ψ and C⁰ in ω across r=R, by the equal traces.
2. The vorticity equation holds in D′ across r=R, which needs matching ∂_rω. Taking the difference δ = x′ − x* on r>R: δ satisfies a linear equation with zero Dirichlet data. The ∂_rω jump is the only obstruction. It is excluded because F(x′) is evaluated in Y, which (Y1/Y0 flux form, ASM_NORM_RB) is tested weakly. A jump [∂_rω] would appear as a single-layer ν[∂_rω]δ_{r=R} in F(x′), and that is not in Y (sup norms). So F(x′) ∈ Y forces [∂_rω] = 0, and hence F(x′) = 0.
3. NK uniqueness then gives x′ = x*. ∎
[PROVED, modulo step 2's reading that Y is a function space with no measures, which is true for every accepted Y row (sup-weighted fluxes).]
- Remark (what is NOT claimed). This is uniqueness in the X-ball, which is the standard NK statement. Uniqueness among all time-periodic solutions with these traces in the weighted class, with no smallness, would need a contraction in the class with exterior data of size a/√(1+R) (Galdi XII / Galdi–Kyed type). That is not proved here and not needed for T1–T2. [NOT CLAIMED]
- Remark (uniform stream). The total ψ_tot = x₂ + ψ (ASM_T2REG §2.4). The x₂ = r sinθ term is the α_{±1}r mode excluded in Lemma 3.2. It sits in ψ_base, not in X, so Lemma 3.2's normalisation is the correct one.

### 3.4 u → e₁ at infinity
Write u − e₁ = ∇^⊥ψ = Σ_k ∇^⊥ψ_k e^{ikτ}.
- (a) Oscillatory part [PROVED]. sup_τ |Σ_{k≠0}∇ψ_k e^{ikτ}| ≤ Σ_{k≠0}|∇ψ_k| ≤ a₁/(Ŵ²V) ≤ a₁(1+r)^{−1−σ} → 0 uniformly in θ and t. Here Ŵ² ≥ 1+r, and a₁ := Σ_{k≠0}ρ^{|k|} sup Ŵ²V|∇ψ_k| < ∞.
- (b) Vorticity [PROVED]. |ω(x,t)| ≤ e(1+r)^{−1/2} + d(1+r)^{−3/2−σ} → 0 uniformly.
- (c) Mean velocity [GAP, precisely located]. The accepted k=0 class gives only |u₀ − e₁| ≤ a₀ := sup|∇ψ₀| < ∞, i.e. boundedness. The decay u₀ → e₁ is **not** a consequence of membership in X. K0G §1 / N57V exhibit admissible W²-flux data whose Oseen response has u₂(L,0) → c > 0 on the wake axis. What is true for the zero depends on its actual k=0 data G* = the Reynolds stress + the self-flux ω₀∇^⊥ψ₀:
  - The Reynolds part. |ω_{−j}∇ψ_j| ≤ (Ŵ³V)^{−1}(Ŵ²V)^{−1}·d·a₁ ≤ (1+r)^{−5/2−2σ}d a₁. This is W^{−2}·O((1+r)^{−1/2−2σ}), strictly better than W² [PROVED, §10.2-R1 monomial].
  - The self-flux j=0 monomial. |ω₀∇ψ₀| ≤ e a₀/W. This is only W^{−1}. It is the same OPEN BLOCKING monomial as §10.2-R1 l.401, and it is what prevents a decay proof.
  - **Lemma 3.4 (sufficient condition, ARGUED).** If the k=0 flux of the zero satisfies sup W²(1+r)^δ|G*| < ∞ for some δ > 0, then u₀ − e₁ → 0 uniformly. Argument: in N57V/K0G, the non-decaying constant comes from the heat-slice sum Σ_s (1/L)(c/νs) over slices s ~ L, i.e. from scale-invariant data. An extra (1+r)^{−δ} turns that sum into O(L^{−δ}). K0G's region split then gives |∇ψ₀(x)| ≲ C_u·(1+|x|)^{−δ′}. [ARGUED; the K0G integrals are not redone with the extra δ]
  - Hence **u → e₁ at k=0 reduces to the same V-a / slice-mean split (ASM_K0G §3) that closes the R1 Lipschitz gap.** Once that split gives a₀ with any decaying weight, (c) is PROVED by the argument in (a). No separate work is needed.
- Pointwise-in-time statement. Combining (a)–(c): u(·,t) − e₁ → 0 as |x| → ∞, uniformly in t, **conditional on (c)**. Without (c), the theorem may state "u − e₁ ∈ L^∞, ω → 0, oscillation → 0", which is PROVED.

## 4. St = Ω/π: normalisation made explicit
**Dimensional problem.**
- Cylinder diameter D_phys, free stream U_phys, viscosity ν_phys.
- Re = U_phys D_phys/ν_phys = 50.
- Shedding frequency f_phys (Hz). St := f_phys D_phys/U_phys.
**Code scalings (spec_core.py; VERIFIED in ASSEMBLY_LOG l.134, l.357).**
- Length unit L* = D_phys/2 (the cylinder radius is 1, so D = 2).
- Velocity unit U* = U_phys (so |e₁| = 1).
- Time unit t* = L*/U* = D_phys/(2U_phys).
- Then ν = ν_phys/(U*L*) = 2ν_phys/(U_phys D_phys) = 2/Re = 0.04. [PROVED]
- τ = Ωt with t dimensionless. The solution is 2π-periodic in τ, so its period is T = 2π/Ω in t-units and T_phys = (2π/Ω)·D_phys/(2U_phys).
**Strouhal.**
St = f_phys D_phys/U_phys = D_phys/(U_phys T_phys) = D_phys·2U_phys·Ω/(U_phys·2π·D_phys) = **Ω/π**. [PROVED, algebra]
Equivalently, St = f D/U in code units with f = Ω/2π, D = 2 and U = 1. If the radius were used as the length (St_a = f·1/1), it would read Ω/2π, which is half of St. The harness must use St_scale = 2 (ASM_NORM §1, accepted).
**Minimal period (needed so that "f" is THE frequency).**
- The τ-period of U* is 2π/g, where g = gcd{k : U_k* ≠ 0}.
- If ω₁* ≠ 0, then g = 1, so the minimal period is exactly 2π/Ω* and f = Ω*/2π. Otherwise the true frequency would be gΩ*, and "St = Ω/π" would be off by the factor g.
- ω₁* ≠ 0 follows from the NK enclosure provided ρ·sup Ŵ³V|ω̄₁| > r₀ (a non-triviality check of the I5 type, restricted to the k=1 d-component). This is because the d-seminorm dominates ρ^{|1|}·sup Ŵ³V|ω₁* − ω̄₁|. Indicative: ‖v̄₁‖ ≈ 0.185 ≫ r₀ ≈ 2e-5 (ASM_THEOREM l.465). [PROVED as an implication; the numbers are INDICATIVE until N closes]
- This replaces the parity argument of Cor. 1.3, which gave only "g odd".
**Enclosure.**
- |Ω* − Ω̄| ≤ ‖x* − x̄‖_X/w_Ω ≤ r₀, with w_Ω = 1 (ASM_NORM Lemma 1).
- St* ∈ [(Ω̄ − r₀)/π, (Ω̄ + r₀)/π].
- The phase condition fixes the τ-origin only, and a time translation does not change Ω. So Ω* is an invariant of the orbit, not of the representative. [PROVED]
- Sanity checks (arithmetic only): Ω_c = 0.356715 → St = 0.11355 (onset). The placeholder St = 0.1435 → Ω = 0.4508.

## 5. Status (3a + 3b)
- PROVED:
  - §1 (Wiener ℓ¹, C¹_τ, period 2π/Ω*)
  - §2 Thm 2.1 (standard; theorem numbers in citations unverified)
  - §2.3 S-symmetry
  - §3.0 (i),(iii)
  - Lemma 3.1 (H_glue automatic under the accepted global-F reading)
  - Lemma 3.2 (linear exterior uniqueness for all k, using exactly the accepted weights)
  - Prop 3.3 (exterior uniqueness in the NK ball)
  - §3.4 (a),(b)
  - §4 (St = Ω/π with explicit scalings; minimal period via ω₁* ≠ 0; enclosure)
- CORRECTION to 3a: §0/§2 used Ŵ for a₀. Under R1, a₀ is unweighted, so the §2 line "u → e₁ since |u − e₁| ≤ a/Ŵ" is invalid at k = 0. The k ≠ 0 weights are Ŵ²V/Ŵ³V (stronger than stated), and §1 is unaffected. Cor. 1.3's minimal-period argument is superseded by §4 (ω₁* ≠ 0).
- GAP: §3.4(c), decay of the mean velocity. It reduces to the same open j=0 monomial / K0G §3 split as the R1 Lipschitz gap. Lemma 3.4 is ARGUED only.
- BOOKKEEPING for the forward team:
  - Confirm reading G (Y residual includes r > R).
  - Confirm the wall rows act on the total ψ (§2.4).
- NOT CLAIMED: uniqueness without smallness in the weighted class.
- Not addressed here (other items): the user caveats ‖T‖/C_T, V′ BC, the forcing constant, ε_ell, s, C_tr, Φ_nl.
- Nothing run. No MORNING_RUNS entry.
