# mid_T2ext_LEMMA — closing (H0) of mid_T2reg_LEMMA: which exterior formulation, and why it is exact

Middle team, item mid-T2-exterior (prefix mid_T2ext_). This is pure mathematics. The only thing run was a one-line float evaluation of two weight products (§3, under 1 s). There is no MORNING_RUNS entry.
Conventions: ASM_THEOREM §0 and ASM_NORM_RB (R-b, ρ = 1, Ŵ = Ŵ_h with h = 1, V = (1+r)^σ, σ = 1/4), with 𝒟 = {r > 1}, ν = 1/25 and curl ∇^⊥ψ = ω.
Inputs:
- mid_T2reg_LEMMA (accepted with caveats; caveat 1 is the target here);
- ASM_T2REG §3 (awaiting referee: Lemma 3.1 reading G, Lemma 3.2 linear exterior uniqueness);
- D3_EXTERIOR ("key reformulation");
- ASM_K0 M1 and (K0-Y) (F_ext on r > R);
- mid_T2circ_LEMMA (awaiting referee).

## 0. Decision: option (b), "reading G"

Three sources treat F as posed on all of 𝒟, with the DtN confined to the approximate inverse:
- D3: L_λ = T_R + Δ_R is the linearisation on all of 𝒟;
- ASM_K0 M1: the residual contains F_ext = −⟨(v̄₁·∇)v̄₁⟩ on r > R;
- ASM_NORM_RB: the domain is r ≥ 1, with weights Ŵ out to infinity.

ASM_T2REG Lemma 3.1 already adopts this reading ("G"). Three texts contradict it and are corrected in §5:
1. ASM_THEOREM §2.3, line 76: "far-field closure: exact Oseen DtN at r = R" as a row of F;
2. N5.6, line 156: "the certificate lives on 1 < r < R, with DtN";
3. ASM_NORM_RB §2 (Y4)/(Y5): "DtN ω-rows / ψ-rows at r = R" listed as components of Y.

Option (a) is rejected as a route (§1). Option (b) is proved in §2. Its consequences for the construction of x̄ are in §3–4.

## 1. Why option (a) is not a route

Suppose the reading is D: the DtN rows Λ_k (Oseen about e₁) are rows of F on the annulus 𝒜 = {1 < r < R}, and x* is a zero there. Then the traces of x* at r = R satisfy, for every k,
  ∂_rω_k = Λ^ω_k(ω_k, ψ_k),  ∂_rψ_k = Λ^ψ_k(ψ_k, ω_k).
These are the Cauchy data of the linear Oseen extension E (unique in the decaying class: ASM_T2REG Lemma 3.2).

**Proposition A (obstruction).** Let U be any time-periodic NS solution on r > R with the same Dirichlet trace (ψ, ω at r = R) and with the decay of X. The glued field (x* on 𝒜, U on r > R) solves NS in 𝒟'(𝒟) if and only if U and E have the same Neumann data:
  (Λ^{NS}_k − Λ_k)(trace) = 0  for all k.   (★)
If (★) fails, then the glued field has a jump [∂_rω_k] = μ_k ≠ 0 at r = R. That jump is a vorticity single layer −νμ_kδ_{r=R}, which is a tangential-stress jump, i.e. a vortex sheet. The glued field is then not an NS solution.

Proof. In 𝒟', −νΔ of a field that is C⁰ with a jump of ∂_r across r = R equals the pointwise Laplacian minus ν[∂_r]δ_{r=R}. The same holds for Δψ in the ψ-row. Every other term is first order and adds no layer. ∎

In general (★) is a nonlinear identity between the NS and Oseen Dirichlet-to-Neumann maps. There is no reason for it to hold. Its defect is the exterior response to Δ_R-type terms (w·∇ζ, v·∇ω_U, the Reynolds stress), and D3 and ASM_K0 show these are nonzero. Nothing in the NK certificate controls it.

So the route "construct the nonlinear exterior solution and glue C^∞" requires (★), and (★) cannot be checked from the certificate. It would also require an existence theorem for the exterior time-periodic problem with prescribed large mean trace (u₀ → e₁). The Galdi–Kyed-type results are small-data results. I do NOT claim that (★) is false for this particular x*. I claim only that route (a) cannot close from the certificate. **Verdict: (a) is dropped. The formulation must be (b).**

## 2. Option (b): with F posed on 𝒟, (H0) holds exactly

**Setting G.**
- X and Y are the R-b spaces of harmonic families of fields on all of 𝒟. There are no interface unknowns.
- F = (F_ω,k, F_ψ,k, wall rows, F_phase, F_D), with the vorticity and stream rows understood in 𝒟'(𝒟):
  - F_ω,k = ikΩω_k + ∂₁ω_k + Σ_{j+l=k} ∇·(ω_l ∇^⊥ψ_j) − νΔω_k;
  - F_ψ,k = Δψ_k + ω_k.
- Y (Y0, Y1 and the ψ-rows) is a normed space of distributions.
- There are NO DtN rows in F.

**Lemma E1 (Y ↪ 𝒟' injectively).** If ‖g‖_Y = 0, then g = 0 in 𝒟'(𝒟).

Proof. Take a Y1 row. There are f_n and G_n with g = f_n + ∇·G_n and |f_n|_{C^α_{Ŵ³V}} + |G_n|_{C^α_{Ŵ³V}} → 0. Since Ŵ³V ≥ 1, we get f_n, G_n → 0 uniformly. So for every test function φ, ⟨g, φ⟩ = ∫f_nφ − ∫G_n·∇φ → 0. The Y0 row is the same with Ŵ² ≥ 1 and no Hölder part. The ψ-rows, wall rows and scalar rows are sup-type or scalar, so the argument is immediate. ∎

**Theorem E2 ((H0) holds under reading G).** Let x* ∈ X with F(x*) = 0 in Y. Then:
1. For every k, (E_k) of mid_T2reg Step 0 holds in 𝒟'(𝒟), in particular across r = R. There is no interface, because r = R is not a boundary of anything in the formulation.
2. The wall rows hold as exact traces.
3. The decay (X2)–(X3) holds on all of 𝒟: |v_k| ≤ a₁,k(1+r)^{−1−σ} and |ω_k| ≤ d_k(1+r)^{−3/2−σ}/|k| for k ≠ 0.
4. For odd k, the circulation satisfies |Γ_k(ρ)| = |∮_{r=ρ} v_k·dl| ≤ 2πρ a₁,k(1+ρ)^{−1−σ} = O(ρ^{−σ}) → 0. This is exactly the input of T2 Step 2.

So hypothesis (H0) of mid_T2reg_LEMMA is satisfied, and Lemma T2 applies verbatim.

Proof.
- Item 1 is Lemma E1 applied to each row.
- Item 2 holds because the wall rows are trace rows in Y3.
- Items 3–4 are the definitions of a₁ and d in ASM_NORM_RB §1, using Ŵ² ≥ 1+r. These seminorms are sups over 𝒟, not over 𝒜.
∎

**Proposition E3 (the precise sense in which the DtN is an exact rewriting).** Let Ũ = U̅ on r < R and Ũ = e₁ on r > R, as in D3. Let L_Ũ be the linearisation of F at Ũ on 𝒟, with the harmonic structure of D3 or ASM_OSEENDTN. Let g ∈ Y(𝒟), and let h ∈ X solve L_Ũ h = g on 𝒟. Then:
- h|_𝒜 solves the annulus problem T_R h = g|_𝒜, with the Oseen DtN rows at r = R carrying the inhomogeneities tr(E_k g|_{r>R}), where E_k is the whole-exterior Oseen solve;
- h|_{r>R} = E_k g|_{r>R} + (the homogeneous Oseen extension of the trace).

Conversely, this recipe yields a solution on 𝒟 whose ψ_k, ∂_rψ_k, ω_k and ∂_rω_k are continuous across R.

Proof. On r > R, L_Ũ is the constant-coefficient Oseen operator. The difference between h and E_k g is a homogeneous exterior Oseen solution in the class of ASM_T2REG Lemma 3.2, so it is determined by its trace. The DtN states exactly that its Neumann data match. ∎

**Corollary.** The DtN is exact only for the linear operator T_R = L_Ũ, and T_R enters only through the approximate inverse A. The difference DF(x̄) − L_Ũ consists of:
- Δ_R on r > R, which is the Z₀ defect η(R) of D3 and ASM_K0PM1;
- the interior part of DF(x̄) − L_Ũ, which is the finite-block certificate.

F(x̄) on r > R (the Reynolds stress and w-terms, F_ext) is a Y-residual term. So nothing nonlinear is ever discarded: either it is in ‖F(x̄)‖_Y or it is in Z₀/Z₂. This is the whole content of option (b). Dependency: ASM_T2REG Lemma 3.2 (awaiting referee).

## 3. What reading G demands of x̄: interface regularity (Lemma E4)

Under G, x̄ must itself be an element of X(𝒟), and F(x̄) must be computed in Y(𝒟). The forward-team object is:
- an annulus spectral field on 𝒜;
- plus an exterior extension x̄_ext (the Oseen extension of its trace, plus any explicit exterior correction u_E per ASM_K0 (K0-Y)).

Assume ψ̄ and ω̄ are continuous across R. This is automatic if x̄_ext is defined by the Dirichlet trace of the annulus field. Set J^ω_k(θ) = [∂_rω̄_k]_R and J^ψ_k(θ) = [∂_rψ̄_k]_R. For modes m ≤ M these equal the DtN-row residuals of the annulus solve, and for m > M they are 0 (mode-by-mode extension).

**Lemma E4.**
- (i) k ≠ 0. If J^ω_k ≢ 0, then ‖F(x̄)‖_Y = ∞: a single layer is not of the form f + ∇·G with G ∈ C^α, because the normal component of G would have to jump. The same holds for J^ψ_k in the ψ-row.
- (ii) k = 0. The layer −νJ^ω_0δ_{r=R} IS in Y0. It equals ∇·G with G = νJ^ω_0(θ)(R/r)1_{1<r<R}e_r (check: for φ ∈ C_c^∞(𝒟), −∫G·∇φ = −νR∮J φ(R,θ)dθ, and φ(1,·) = 0). Its cost is
  ‖·‖_{Y0} ≤ ν sup_{1<r<R} Ŵ²R/r · sup|J^ω_0| ≤ 4νR·sup|J^ω_0|,
  i.e. 8|J| at R = 50 and 32|J| at R = 200.
  **Consequence:** ASM_T2REG Prop 3.3's stated reason ("a ∂_rω jump is a single layer, which is not in the sup-norm Y") is FALSE at k = 0 under the flux-form Y0. It is correct at k ≠ 0.
- (iii) Corrector (all k). Let χ ∈ C^∞(ℝ) with χ = 1 on [0, 1/4], χ = 0 on [1/2, ∞), 0 ≤ χ ≤ 1, and set C_χ := sup_s |(sχ(s))'| + sup_s |s(sχ)''| (a fixed number). Replace
  - ω̄_ext by ω̄_ext − (r−R)χ(r−R)J^ω_k(θ), and
  - ψ̄_ext by ψ̄_ext − (r−R)χ(r−R)J^ψ_k(θ).

  The new x̄ is C¹ across R in ψ and ω. This is exactly what is needed: the remaining second-derivative jumps are bounded jumps of f, which a C^α radial primitive absorbs into ∇·G. The change in F(x̄) is supported in R < r < R+1/2. It is bounded by
  C_χ (|k|Ω + ‖ū‖_∞ + ν + |∇ω̄|_∞) ‖J_k‖_{C^{2}_θ}
  times the local weight. For k ≠ 0 that weight is
  sup_{R<r<R+1} Ŵ³V ≤ (2(2+R))^{3/2}(2+R)^{1/4},
  which is 2.85e3 at R = 50 and 3.06e4 at R = 200 (float evaluation, not interval).

  [ESTIMATE] With DtN-row residuals |J| ~ 1e-12, this contributes ~1e-8 to ‖F(x̄)‖_Y, far below the 1e-6 budget.

  [MISSING] The actual J vector: it is part of N2e (ff_/ccert_ interval DtN rows).

## 4. What reading G demands of x̄: zero circulation of the extension (Lemma E5)

x̄ ∈ X needs a₁ < ∞, i.e. |v̄_k| ≲ (1+r)^{−1−σ} for k ≠ 0. That forbids the harmonic modes log r and r^{|m|}, |m| ≥ 1, in ψ̄_k,ext.
- The r^{|m|} modes are removed by taking the decaying extension.
- The log mode is fixed by the circulation at infinity. For even k it vanishes by the x₂-parity of Fix(S). The condition for odd k is the next lemma.

**Lemma E5.** Let k ≠ 0, and let ω = ω̄_k,ext solve the homogeneous Oseen equation ikΩω + ∂₁ω − νΔω = 0 on r > R, with the exponential decay of the k ≠ 0 Oseen kernel (ASM_NORM_RB §4(i)). Then
  I_k := ∫_{r>R} ω dx = (R/(ikΩ)) ∮ (ω cosθ − ν∂_rω)|_{r=R} dθ,
and Γ_k(∞) = Γ_k(R) + I_k.

Proof. Integrate the equation over R < r < ρ and use the divergence theorem, with outward normal −e_r at r = R. The contributions at r = ρ vanish as ρ → ∞ by exponential decay. Then Stokes gives Γ(ρ) − Γ(R) = ∫_{R<r<ρ}ω. ∎

So x̄ ∈ X requires, for odd k ≠ 0, the linear trace row
  (Z_k)  ikΩ ∮_{r=R} v̄_k·e_θ R dθ + R ∮ (ω̄_k cosθ − ν∂_rω̄_k)|_R dθ = 0,
which involves only the annulus traces, i.e. finitely many Chebyshev–Fourier coefficients at m = 0. Here ∂_rω̄_k is the interior value, which equals the exterior value by §3.
- (Z_k) must be the m = 0 ψ-closure used for x̄ and for T_R. A Laplace "b₀ log r" closure would give a₁(x̄) = ∞, and then ‖x* − x̄‖_X is meaningless.
- Compatibility with mid_T2circ (wall row G_k): for the true zero, T2 Step 2 already gives Γ_k(∞) = 0 from X, so no extra row is needed in F under R-b. (Z_k) is a property of x̄ and of the range of A, not a row of F.
- At k = 0, the log mode is excluded by parity (ψ₀ is odd in x₂). The residual mean-decay gap (N57V, u₂ → c) is asm_'s and is untouched here.

## 5. Corrected text for ASM_THEOREM §2.3, N5.6 and ASM_NORM_RB (Y4)/(Y5)

**§2.3 (replace the "far-field closure" bullet and add a domain line):**
> **Domain.** F is posed on the whole exterior 𝒟 = {r > 1}. X and Y are the R-b weighted spaces of fields on 𝒟 (ASM_NORM_RB). The vorticity rows (flux form) and the stream rows hold in 𝒟'(𝒟), and the wall rows ψ_k = ∂_rψ_k = 0 at r = 1 are exact traces. **F contains no rows at r = R.** The radius R enters only through the construction of x̄ and of A:
> - x̄ = the annulus spectral field on 1 < r < R, extended to r > R by its homogeneous Oseen extension plus the explicit correction u_E (ASM_K0 K0-Y). It is made C¹ across r = R in ψ and ω by the corrector of mid_T2ext Lemma E4(iii), and it satisfies the zero-circulation rows (Z_k) (mid_T2ext Lemma E5), so x̄ ∈ X;
> - A = an approximate inverse built from T_R = L_Ũ (Ũ = x̄ on r < R, e₁ on r > R), which is exactly the annulus operator closed by the Oseen DtN (D3; mid_T2ext Prop E3).
>
> Everything nonlinear or non-constant in r > R is accounted for: F(x̄)|_{r>R} (F_ext, the Reynolds stress) is in ‖F(x̄)‖_Y (N2), and Δ_R is in Z₀ (N5.6). Consequently a zero of F is an NS solution on 𝒟, and T2 (mid_T2reg_LEMMA with (H0) discharged by mid_T2ext Thm E2) applies. A formulation that keeps the Oseen DtN as a row of F ("reading D") solves Oseen, not NS, in r > R, and is NOT the theorem (mid_T2ext Prop A).

**N5.6 (replace the header line):**
> N5.6 exterior r > R: the certificate object is the linear operator T_R on 1 < r < R with the exact Oseen DtN, used only inside A. The defect DF(x̄) − T_R on r > R (Δ_R, including the k-coupling of ASM_K0PM1) is bounded in Z₀ via η(R); the r > R part of F(x̄) is bounded in N2 (Y).

**ASM_NORM_RB §2 (Y4)/(Y5):** these are not components of Y (F has no r = R rows). Keep them, with the same weights, as the norms in which the interface data of the T_R-solve inside A are measured, i.e. as bookkeeping for ‖A‖, with ℓ₁, ℓ₂, m₁, m₂ unchanged.

## 6. Status

- PROVED:
  - Prop A (route (a) requires (★); it is dropped);
  - Lemma E1 and Thm E2 ((H0) holds under reading G; T2's decay and odd-k circulation inputs hold on all of 𝒟);
  - Prop E3 (the DtN is exact for T_R = L_Ũ; dependency: ASM_T2REG Lemma 3.2);
  - Lemma E4 (i)–(iii) (interface: the k ≠ 0 jump is fatal and the k = 0 jump is admissible in Y0, cost 4νR|J|; corrector);
  - Lemma E5 (closed-form zero-circulation row (Z_k)).
- ERROR FOUND: ASM_T2REG Prop 3.3's reason fails at k = 0 (a single layer lies in the flux-form Y0). Under reading G this is harmless for the zero x*, which has F(x*) = 0 in 𝒟'. Any uniqueness argument that relies on it at k = 0 needs another reason.
- ESTIMATED (float only): the weight products 2.85e3 (R = 50) and 3.06e4 (R = 200). The ~1e-8 corrector cost assumes |J| ~ 1e-12.
- MISSING (other teams):
  - the interval J vector (N2e);
  - C_χ for a concrete χ (a single calculus exercise);
  - forward-team confirmation that x̄ uses the (Z_k) m = 0 closure and that ‖F(x̄)‖_Y includes r > R;
  - the k = 0 mean-decay gap (asm_, N57V);
  - the referee on ASM_T2REG Lemma 3.2.
