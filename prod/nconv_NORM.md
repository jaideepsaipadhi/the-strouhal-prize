# nconv_NORM — one norm convention for Route B (item "norm-convention-fix", prefix nconv)
Mathematics plus reading code. The only run was a 1-second read of orbit_Re50_64x32_R100_K3.npy to confirm the free-stream convention. No .py file was modified. No MORNING_RUNS entry.
Labels: [P] proved here. [C] proved given a named constant. [R] read from code or data. [E] estimate.
Supersedes the conflicting parts of ASM_YNORM §2, ASM_NORM §2–3 and lipx_Z2 §1/§4/§7, as listed in §3.

## 1. THE TABLE (adopted conventions and the constants they fix)

| # | item | ADOPTED | constant / consequence | was (conflict) |
|---|---|---|---|---|
| 1 | harmonic sum | **two-sided**, Σ_{k∈Z,\|k\|≤K}, with v_{-k}=conj(v_k). Equivalently one-sided with multiplicity m_0=1, m_k=2 (k≥1) | **C_h = 1** [P, weighted Young] | lipx left 1 vs 3 open. ASM_YNORM was implicitly two-sided (ℓ₂ "±k doubling") |
| 2 | spatial weight | capped **Ŵ² = (1+r)(1+min(r−x₁,1))** everywhere. Read lipx's "W" as Ŵ | C_grad=1 and C_BS=1 do not depend on the weight [P]. Cell factor Ŵ^m(y) ≤ Ŵ^m(x)[(1+\|y−x\|)(1+2\|y−x\|)]^{m/2} [P] | lipx used the uncapped W. The osc fallback C_BS=3.757 was computed for W and does not transfer (not needed) |
| 3 | per-harmonic components | n_k = max( sup Ŵ\|∇ψ_k\| , sup Ŵ^{a_k}\|ω_k\| , sup Ŵ²\|∇ω_k\| ), with **u_k in X for all k** | **a_0 = 1, a_k = 3 (k≠0)** | ASM_YNORM: separate sums a,b,d,e, with e = sup Ŵ\|ω₀\| (same a_0=1) |
| 4 | harmonic weight | **ρ^{\|k\|}(1+\|k\|)**, ρ ≥ 1 | the Ω term needs \|k\| ≤ 1+\|k\| [P] | ASM_YNORM d used \|k\| (k≠0). (1+\|k\|) ≥ \|k\|, so the old ℓ₁ bounds stay valid |
| 5 | X norm | ‖x‖_X = Σ_{k∈Z} ρ^{\|k\|}(1+\|k\|) n_k + \|Ω\| + \|D\| = n_0 + 2Σ_{k≥1} ρ^k(1+k) n_k + \|Ω\| + \|D\| | the real Banach space {v_{-k}=conj v_k}, with DF and A real-linear | — |
| 6 | Ω, D | real scalars, **counted once**, w_Ω = w_D = 1 (no conjugate) | \|Ω−Ω̄\| ≤ r₀ and St ∈ (Ω̄ ± r₀)/π [P, ASM_NORM Lemma 1 unchanged] | — |
| 7 | Re | **fixed = 50**, not an unknown. Rows: F_U, g_D(U)−D, and one real phase row | square system (U,Ω,D) ↔ (F_U, D-row, p) | corb/orbit carry Re plus a complex amplitude row (2 real rows). That must be changed for NK, per ASM_NORM §3 |
| 8 | Y, vorticity rows | Σ_{k∈Z} ρ^{\|k\|} sup Ŵ³\|g_k\| for **all k, including k=0, in non-divergence form** | — | ASM_YNORM Y2 (k=0 flux form) is **withdrawn** (lipx §5, exk k=0 non-closure) |
| 9 | Y, DtN ω rows | weight = X-weight of the constrained field: Ŵ(R,θ)³ for k≠0 and **Ŵ(R,θ)¹ at k=0** | — | ASM_YNORM Y4 had Ŵ² at k=0. Must be Ŵ¹ now that a_0=1 |
| 10 | Y, ψ-DtN, wall, D, phase | ψ-DtN: Σ_{k∈Z} ρ^{\|k\|} sup_θ Ŵ(R,θ)\|g_k\|. D row and phase row: \|·\|, counted once | phase: \|p(h)\| ≤ C_φ n_1(h) ≤ **(C_φ/(4ρ))‖h‖_X**, since the k=1 weight is m_1·ρ·(1+1) = 4ρ [P] | ASM_NORM §3 had C_φ/ρ |
| 11 | interior Lipschitz | Lip_int = 2 C_h C_BS C_grad | **= 2** [P] | lipx "2" (two-sided) confirmed. 6 one-sided. ASM_YNORM's "1" belongs to the sum-of-seminorms X and is not valid for the max-type n_k (see §2c) |
| 12 | full Lip | **Lip = max(2, 1+ℓ₁+m₁, ℓ₂+m₂) + L_ext + L_mix** | [P given ℓ,m]. [E]: ≈ 2+m₁ | lipx's additive "2 + L_Λ + …" is a valid but cruder bound |
| 13 | Z2 | Z2 = ‖A‖_{Y→X}·Lip | — | — |
| 14 | complex modulus | n_k and the Y norms use the complex modulus \|z\| | realified certificates must use \|z\| ≤ \|Re z\|+\|Im z\| on output, and add the Re- and Im-column sums on input | code solves in real unknowns [Re X; Im X_{k≥1}] (corb.realstep) |
| 15 | free stream (code) | **In corb/orbit/omann, ψ₀ is the TOTAL stream function** (free stream included) | NK variable = ψ̃₀ = ψ₀ − r sinθ. X is a space of increments, with x̄ ∈ (r sinθ, 0, …) + X | NIGHT_LOG (lipx) assumed "u₀ = perturbation" in the code. **FALSE as coded** [R]. The fix is an exact affine shift (§4) |

## 2. The certificate formulas in this convention
Work on the one-sided storage (blocks k = 0..K as in the code). Put
  μ_X(k) = m_k ρ^k (1+k),  μ_Y(l) = m_l ρ^l,  m_0 = 1, m_{k≥1} = 2,
and give the scalar slots (Ω, D, phase, D-row) weight 1.
(a) **Y0** = ‖A F(x̄)‖_X = Σ_k μ_X(k) n_k(A F(x̄)) + |(AF)_Ω| + |(AF)_D|. The multiplicity 2 on k ≥ 1 is mandatory: omitting it underestimates Y0 by up to 2×. [P]
(b) **‖A‖_{Y→X}** ≤ max over input columns l of (1/μ_Y(l)) Σ_k μ_X(k) ‖A_{kl}‖_{(Ŵ³ sup)→n_k}, and the analogous max over the scalar input slots with μ_Y = 1. The ratio μ_X(k)/μ_Y(l) gives a **factor 2 when k ≥ 1 and l = 0, and a factor 1/2 when k = 0 and l ≥ 1**. Both factors are lost if the weights D_X and D_Y of round 7 item 8 are taken one-sided. The rows of n_k are the three families Ŵ∇ψ_k, Ŵ^{a_k}ω_k and Ŵ²∇ω_k (max, so take the max of their row sums, not the sum). [P]
(c) **Z0** = ‖I − A DF(x̄)‖_{X→X} ≤ max over columns l of (1/μ_X(l)) Σ_k μ_X(k) ‖(I−A DF)_{kl}‖. The Ω and D columns and rows have weight 1. The k=0 block is real, so there is no Im column. [P]
(d) **Z2**: D²F[h,g]_k = Σ_{j+l=k}(u^h_j·∇ω^g_l + u^g_j·∇ω^h_l) + ik(h_Ω ω^g_k + g_Ω ω^h_k). Pointwise, Ŵ³|u_j·∇ω_l| ≤ n_j n_l. Young (two-sided) gives C_h = 1. Hence ‖D²F_int[h,g]‖_Y ≤ 2FhFg + αFg + βFh ≤ 2(F+α)_h(F+β)_g, where F = field part and α, β = |Ω| parts. The constant 2 is sharp for this max-type norm: take h = g with α = 0, and the ratio is 2F²/F². [P]
  The DtN rows add (ℓ₁+m₁)(α_hF_g + α_gF_h) + (ℓ₂+m₂)α_hα_g (ASM_YNORM §3, whose |k| weight is dominated by 1+|k|). Collecting monomials gives item 12. [P given the constants]
  Option, not adopted: with a sum of the three families in place of the max, Lip_int = 1 (distinct monomials), but ‖A‖ grows by up to 3×. Choose it only if a single row family dominates ‖A‖. Switching would change items 3, 11 and 12 only.
(e) **Radii polynomial**: p(r) = Y0 − (1−Z0)r + (Z2/2)r², all in the one X of item 5.

## 3. Changes to existing docs (not edited; listed here)
- lipx_Z2 §1: W → Ŵ. §4/§7: fix C_h = 1 and Lip_int = 2. Delete "6 / 22.5" as alternatives in force. §0 Lip becomes item 12.
- ASM_YNORM §2: X becomes item 5. Y2 is withdrawn (item 8). Y4 at k=0 uses Ŵ¹. Lip_int "1" → 2 (item 11).
- ASM_NORM §3: C_φ/ρ → C_φ/(4ρ). §2: X as item 5. Lemma 1 and Lemma 2 are unchanged. Lemma 2's d(x̄) is now Σ_{k∈Z}ρ^{|k|}|k| sup Ŵ³|ω̄_k| ≤ ‖x̄‖ field part.
- NIGHT_LOG line 523 premise: in the code u₀ is total, not perturbation. See §4.
- The round-7 item-8 comparison-matrix certificates must use D_X = diag(μ_X), D_Y = diag(μ_Y) (item 14 for the Re/Im split).

## 4. Free-stream convention, read from the code [R]
- orbit.resid (used by corb and ladjac): U[k] = (∂_θψ_k/r, −∂_ξψ_k/r) is taken from P[0] = ψ₀ with **no added e₁**. The k=0 advection is Σ_j U_j·∇ω_{−j} only.
- Wall row G[0] = ψ_k(1) = 0. Outer ψ row at k=0: ∂_ξψ₀ + Λψ₀ = R(sinθ + Λ sinθ) + R s_src D, i.e. (∂_ξ+Λ)(ψ₀ − r sinθ) = R s_src D, using ∂_ξ(r sinθ) = r sinθ.
- Data check (orbit_Re50_64x32_R100_K3.npy): max|ψ₀| on the wall is 6e-37, and on the outer ring ψ₀ ranges over ±95.95 ≈ R_ring sinθ. So **ψ₀ is the total stream function** and u₀ → e₁ at infinity. Ω̄ = 0.38249, D̄ = 1.5195, Re = 50.
- Consequence: sup Ŵ|u₀| = ∞ for the total u₀, so the code's ψ₀ is not in X. The fix is exact: set ψ̃₀ = ψ₀ − r sinθ (the Stokes/cylinder part stays in ψ̃₀). Then
  u₀·∇ω = e₁·∇ω + ũ₀·∇ω. The first term is linear (the "d1 ω" of lipx) and the second is bilinear. D²F does not change (the shift is affine), so Z2 and Lip are unchanged. Y0 is unchanged (F(x̄) is the same number). Z0 and ‖A‖ are unchanged as operators, because DF(x̄) is the same matrix. **Only the evaluation of ‖x̄‖ and the X-membership of the orbit use ψ̃₀.** The shifted wall datum ψ̃₀(1) = −sinθ is affine and fixed. [P]
- Remaining check [E]: whether Ŵ|ũ₀| is bounded depends on the Oseen wake (|ũ₀| ≲ Ŵ^{-1}). That is lipx §1's asymptotic claim, not verified on x̄.

## 5. Status
Proved: C_h = 1 (two-sided), Lip_int = 2 (sharp for max-type n_k), Lip = max(2, 1+ℓ₁+m₁, ℓ₂+m₂) + L_ext + L_mix, the μ_X/μ_Y weights for Y0/Z0/‖A‖, the phase constant C_φ/(4ρ), and the Ŵ cell factor.
Read or verified from code: the one-sided storage k = 0..K (k=0 real), real unknowns [Re; Im_{k≥1}], and ψ₀ total.
Missing (unchanged): ℓ₁ [E ≈ 1], m₁, m₂, L_ext, L_mix, ‖A‖ including the gradient rows (k=0: N5.7), C_φ on x̄, and making corb's Re-free square system concrete.
