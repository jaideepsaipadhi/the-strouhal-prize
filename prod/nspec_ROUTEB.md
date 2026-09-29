# nspec_ROUTEB — consolidated Route B Newton–Kantorovich specification (item "norm-consolidate", prefix nspec)
Math and documentation only. Nothing was run. No .py file was touched, no old doc was edited, and there is no MORNING_RUNS entry (no computation closes anything here).
This file applies every change listed in nconv_NORM §3 (referee: ACCEPTED_WITH_CAVEATS, NIGHT_LOG l.601). **Where ASM_YNORM, ASM_NORM or lipx_Z2 disagree with this file, this file governs.**
Labels: **[P]** proved (here or in the cited accepted doc). **[R]** read from code or data. **[E]** estimate. **[OPEN]** missing. **[DECIDED]** a convention choice (it has no truth value).

## 0. Setting
- Units [R, ASM_NORM §1]: cylinder radius 1, U∞ = 1, ν = 2/Re = 0.04, **Re = 50 is fixed** (not an unknown). τ = Ωt ∈ [0,2π), and St = Ω/π (D_cyl = 2). Harness: St_scale = 2, Om_weight = 1.
- Coordinates: polar (r,θ), ξ = log r. Outer artificial boundary r = R = 100 with Oseen DtN closure.
- Unknowns: x = (U, Ω, D) with U = (ψ_k, ω_k)_{|k|≤K}, v_{−k} = conj(v_k), and ψ₀ replaced by the **shifted** ψ̃₀ (§1).
- Equations: F(x) = (F_U(U,Ω) [vorticity rows, ψ rows, wall rows, DtN ω rows, DtN ψ rows],  g_D(U) − D,  p(U)), where
  p(U) = Im Σ_j conj(φ_j) ω̂₁(z_j) is a **single real phase row** [DECIDED, ASM_NORM §3]. The system is square: (U,Ω,D) against (F_U, D-row, p). corb/orbit currently carry Re plus a complex amplitude row (2 real rows). That must be changed before NK [OPEN, implementation].
- Storage [R]: one-sided blocks k = 0..K. The k=0 block is real, and the real unknowns are [Re X; Im X_{k≥1}] (corb.realstep).

## 1. Affine free-stream shift [P, R]
In corb/orbit/omann, ψ₀ is the **total** stream function [R: wall max|ψ₀| = 6.25e-37, outer-ring max ψ₀ = 95.95 ≈ R sinθ; confirmed by the referee]. Define
  **ψ̃₀ := ψ₀ − r sinθ**,  ũ₀ = ∇^⊥ψ̃₀ = u₀ − e₁.
- Then u₀·∇ω = e₁·∇ω + ũ₀·∇ω. The first term is linear (∂_{x₁}ω) and the second is bilinear. [P]
- Shifted rows: wall ψ̃₀(1,θ) = −sinθ (fixed affine datum). Outer ψ row at k=0: (∂_ξ + Λ)ψ̃₀ = R s_src D, using ∂_ξ(r sinθ) = r sinθ. [P from the code's row]
- **Invariants under the shift [P]:** F(x̄), and hence Y0; DF(x̄) as a matrix, and hence Z0 and ‖A‖; D²F, and hence Lip and Z2. Only ‖x̄‖_X and the X-membership of the orbit use ψ̃₀.
- X-membership: sup Ŵ|ũ₀| < ∞ requires |ũ₀| ≲ Ŵ^{−1} (Oseen wake). **[E]**, not checked on x̄.
- NIGHT_LOG l.523 ("u₀ = perturbation in code") is false as coded. Every statement built on it must be read through this shift.

## 2. Weight, X, Y
### 2.1 Weight [DECIDED]
**Ŵ(x)² = (1+r)(1 + min(r − x₁, 1))** everywhere (interior and DtN rows). On r = R: Ŵ³ ∈ [1.02e3 (θ=0), 2.87e3], with circle ratio 2^{3/2} = 2.83 [P, hand].
Cell factor: Ŵ^m(y) ≤ Ŵ^m(x)[(1+|y−x|)(1+2|y−x|)]^{m/2} [P].
ρ ≥ 1 [DECIDED].

### 2.2 X (nconv items 1, 3, 4, 5, 6, 14) [DECIDED]
Per harmonic, with the complex modulus:
  **n_k = max( sup Ŵ|∇ψ_k| , sup Ŵ^{a_k}|ω_k| , sup Ŵ²|∇ω_k| ),  a₀ = 1, a_k = 3 (k≠0)**, with ψ̃₀ in place of ψ₀ at k=0.
  **‖x‖_X = Σ_{k∈Z,|k|≤K} ρ^{|k|}(1+|k|) n_k + |Ω| + |D| = n₀ + 2Σ_{k=1}^K ρ^k(1+k) n_k + |Ω| + |D|.**
This is a real Banach space {v_{−k} = conj v_k}, and DF and A are real-linear. Ω and D are counted once (w_Ω = w_D = 1). There are **no graph terms** (ASM_NORM's G(U) and ASM_YNORM's graph terms are dropped). Is it a norm? Yes: sup Ŵ|∇ψ_k| plus the wall value ψ_k(1) fixed by the wall row (ψ_k(1) = 0 for the increment) determine ψ_k, and ω_k is controlled directly. [P]
Tail: the κH¹ tail block (ASM_LIPSCHITZ §6) is **not** part of this X. If it is kept, it enters only through L_mix [OPEN].

### 2.3 Y (nconv items 8, 9, 10) [DECIDED]
- (Y-ω) vorticity rows, **all k including k = 0, non-divergence form**: Σ_{k∈Z} ρ^{|k|} sup Ŵ³|g_k|. The k=0 flux form (old Y2) is **withdrawn**.
- (Y-ωDtN) DtN ω rows at r = R: Σ_{k∈Z} ρ^{|k|} sup_θ Ŵ(R,θ)^{a_k}|g_k|, i.e. **Ŵ³ for k≠0 and Ŵ¹ at k=0**.
- (Y-ψDtN) DtN ψ rows at r = R: Σ_{k∈Z} ρ^{|k|} sup_θ Ŵ(R,θ)|g_k|.
- (Y-D), (Y-p): |g_D − D| and |p|, counted once, weight 1.
- (Y-ψint), (Y-wall): interior ψ rows (Δψ_k + ω_k) and wall rows. They are affine and do not enter Lip. **nconv did not fix their weight [OPEN, flagged §6 F1].** Proposed here [DECIDED unless the referee objects]: interior ψ rows Σρ^{|k|} sup Ŵ^{a_k}|g_k| (the weight of the ω they balance); wall rows Σρ^{|k|} sup_θ|g_k| (Ŵ(1,θ) ∈ [√2, 2] is bounded on the wall, so any fixed choice there is equivalent up to a factor ≤ 2^{3/2}).
- The same one-sided/two-sided rule applies: μ_Y(l) = m_l ρ^l.

### 2.4 Multiplicity weights for certificates (nconv item 14, §2)
  **μ_X(k) = m_k ρ^k (1+k),  μ_Y(l) = m_l ρ^l,  m₀ = 1, m_{k≥1} = 2.** Scalar slots (Ω, D, D-row, phase row) have weight 1.
Realified certificates: bound the output modulus by |z| ≤ |Re z| + |Im z|, and on input add the Re- and Im-column sums. This is valid, and costs at most √2 [P].

## 3. Certificate formulas
Fix x̄ (the orbit with ψ̃₀) and an approximate inverse A: Y → X.
- **Y0** = ‖A F(x̄)‖_X = Σ_{k=0}^K μ_X(k) n_k((AF)_k) + |(AF)_Ω| + |(AF)_D|. The factor 2 on k ≥ 1 is mandatory. [P as a formula; value OPEN, needs x̄ and A]
- **‖A‖_{Y→X}** ≤ max{ max_l (1/μ_Y(l)) Σ_k μ_X(k)‖A_{kl}‖_{row_l→n_k} ; the same for scalar input slots with μ_Y = 1 } + (the analogous rows for the Ω, D outputs). Each ‖A_{kl}‖_{row→n_k} is the **max** over the three row families Ŵ∇ψ_k, Ŵ^{a_k}ω_k, Ŵ²∇ω_k (max of the row sums, not their sum). The ratio μ_X/μ_Y gives ×2 (k≥1, l=0) and ×½ (k=0, l≥1). Round-7 item-8 comparison matrices must use D_X = diag(μ_X), D_Y = diag(μ_Y). [P as a formula; value OPEN; the gradient rows at k=0 are leaf N5.7]
- **Z0** = ‖I − A DF(x̄)‖_{X→X} ≤ max_l (1/μ_X(l)) Σ_k μ_X(k)‖(I − A DF)_{kl}‖, with weight 1 for the Ω and D columns and rows. The k=0 block is real (no Im column). [P as a formula; value OPEN]
- **Phase row**: |p(h)| ≤ C_φ sup Ŵ³|h_{ω,1}| ≤ C_φ n₁(h) ≤ **(C_φ/(4ρ))‖h‖_X**, where C_φ := Σ_j |φ_j| Ŵ(z_j)^{−3} (the k=1 weight is m₁ρ(1+1) = 4ρ). [P; C_φ value OPEN, finite by construction]
- **Z2** = ‖A‖_{Y→X} · Lip with
  **Lip = max(2, 1 + ℓ₁ + m₁, ℓ₂ + m₂) + L_ext + L_mix.**
  Derivation [P given ℓ,m]: D²F_int[h,g]_k = Σ_{j+l=k}(u^h_j·∇ω^g_l + u^g_j·∇ω^h_l) + ik(h_Ω ω^g_k + g_Ω ω^h_k). Pointwise, Ŵ³|u_j·∇ω_l| ≤ n_j n_l. Two-sided weighted Young gives C_h = 1 (C_BS = C_grad = 1). |k|·sup Ŵ³|ω_k| ≤ (1+|k|)n_k. So ‖D²F_int[h,g]‖_Y ≤ 2F_hF_g + α_hF_g + α_gF_h, with F the field part and α = |Ω-part|. The DtN rows add (ℓ₁+m₁)(α_hF_g + α_gF_h) + (ℓ₂+m₂)α_hα_g. Comparing coefficients with (F_h+α_h)(F_g+α_g) gives the max. Lip_int = 2 is sharp for the max-type n_k (h = g, α = 0).
  DtN constants (ASM_YNORM §3 definitions, kept): Λ′*_k = sup_{|Ω−Ω̄|≤r}‖∂_ΩΛ_k‖ on L^∞(Ŵ(R,·)³), Λ″*_k likewise; ℓ₁ = sup_{k≠0}Λ′*_k/|k|; ℓ₂ = Σ_{k≠0}ρ^{|k|}Λ″*_k t_k(ω̄), with t_k(ω) = sup_θ Ŵ(R,θ)³|ω_k(R,θ)| ≤ n_k. m₁, m₂ are the same quantities for M_k: L^∞(Ŵ³) → L^∞(Ŵ). The k=0 DtN rows are Ω-free. Because |k| ≤ 1+|k|, the old bounds in ASM_YNORM stay valid.
- **Radii polynomial**: p(r) = Y0 − (1 − Z0) r + (Z2/2) r². Existence and local uniqueness hold on B(x̄, r) for r in the negative set of p. A root exists iff (1 − Z0)² > 2 Z2 Y0 [P].
- **Enclosures** [P, ASM_NORM Lemma 1, unchanged]: |Ω* − Ω̄| ≤ r₀ and |D* − D̄| ≤ r₀. **St* ∈ [(Ω̄ − r₀)/π, (Ω̄ + r₀)/π].** Old-orbit value [R, uncertified]: Ω̄ = 0.38249, which gives St ≈ 0.12175.
- **Ω-column** [P, ASM_NORM Lemma 2 restated]: ‖D_ΩF_int(x̄)‖ ≤ d(x̄) := Σ_{k∈Z}ρ^{|k|}|k| sup Ŵ³|ω̄_k| ≤ field part of ‖x̄‖_X.
- **Phase necessity/sufficiency** [P, ASM_NORM Props 3–4, unchanged]: the proofs use only T_s-invariance of each n_k (modulus-based, so it holds) and the nonnegative-sum structure of ‖·‖_X (it holds).

## 4. Constant ledger
| constant | value | label |
|---|---|---|
| C_h (two-sided Young) | 1 | [P] |
| C_BS (u_k ∈ X, all k) | 1 | [P] |
| C_grad | 1 | [P] |
| Lip_int | 2 (sharp for max-type n_k) | [P] |
| Lip formula max(2,1+ℓ₁+m₁,ℓ₂+m₂)+L_ext+L_mix | — | [P given the constants] |
| ℓ₁ | ≈ 1 (principal symbol |∂_Ωκ_k| ≤ |k|) | [E] |
| ℓ₂ | ≈ 7.4e-4·ρ | [E, indicative; inferred npy layout] |
| m₁, m₂ | — | [OPEN] (downstream layer length ~171 > R) |
| L_ext, L_mix | L_ext = L_mix = 0 if the exterior nonlinearity is not in F and there is no tail block; else [OPEN] | [DECIDED option] / [OPEN] |
| Lip (estimated) | ≈ 2 + m₁ | [E] |
| phase constant | C_φ/(4ρ) | [P]; C_φ on x̄ [OPEN] |
| Ŵ³ on r=R | 1.02e3 … 2.87e3, ratio 2.83 | [P] |
| cell factor | [(1+h)(1+2h)]^{m/2} | [P] |
| realification loss | ≤ √2 | [P] |
| ‖A‖_{Y→X} incl. gradient rows | ~150 (NIGHT_LOG, pre-convention) | [E, indicative] / [OPEN] |
| Z0, Y0 | — | [OPEN] (need a converged x̄ and A) |
| sup Ŵ|ũ₀| < ∞ on x̄ | — | [E] (Oseen asymptotics) |
| H1 (Fredholm index 0 in Ŵ spaces), N5.7 | — | [OPEN] |
| Indicative feasibility | Lip≈5, Z2≈750, Z0=0.5 ⇒ need Y0 < 1.7e-4 | [E], pre-convention, **not a claim** |

## 5. Changes applied relative to the old docs (nconv §3, every item)
1. lipx_Z2 §1: W → Ŵ. §4/§7: C_h = 1, Lip_int = 2. "6 / 7.51 / 22.5" are no longer alternatives in force. §0 Lip replaced by §3 above (max form). — applied.
2. ASM_YNORM §2: X replaced by §2.2. Y2 withdrawn (§2.3). Y4 at k=0 uses Ŵ¹. Lip_int "1" → 2. — applied.
3. ASM_NORM §3: C_φ/ρ → C_φ/(4ρ). §2: X replaced by §2.2. Lemmas 1 and 2 unchanged, with Lemma 2's d(x̄) two-sided. — applied.
4. NIGHT_LOG l.523: u₀ is total, and the fix is §1. — applied.
5. Round-7 item 8: D_X = diag(μ_X), D_Y = diag(μ_Y), with realification per §2.4. — applied.

## 6. Leftover inconsistencies in the old docs relative to this spec
**ASM_YNORM**
- Y1. §0/§6 "Lip = max(1+ℓ₁+m₁, ℓ₂+m₂, **1**)": the interior entry must be **2**. §4 item 1 ("adopt 1", monomial count) is valid only for its sum-of-seminorms X (a+b+c+d+e), not for the max-type n_k.
- Y2. §2 X = a+b+c+d+e+|D|+graph terms (a sum of seminorms, d with weight |k|, e = sup Ŵ|ω₀| separate): replaced by the max-type n_k with (1+|k|) and no graph terms.
- Y3. §2 (Y2) k=0 flux form: withdrawn. §2 (Y4) k=0 weight Ŵ²: must be Ŵ¹.
- Y4. §2 (Y3) "graph/elliptic norms of §8.2" for ψ/wall rows: undefined here, replaced by the §2.3 proposal (see F1).
- Y5. §5 option w_Ω = 1+ℓ₁+m₁ "Lip = 1": under the max-type X the floor is 2, not 1.
- Y6. §4 item 2 "|k| is adopted": now (1+|k|). The bounds carry over, since |k| ≤ 1+|k|.

**ASM_NORM**
- N1. §2 X = a+b+c+d+e+w_D|D|+G(U): replaced by §2.2 (no G). The proof that it is a norm is restated in §2.2.
- N2. §3 |p(h)| ≤ (C_φ/ρ)d(h): must be (C_φ/(4ρ))‖h‖_X.
- N3. §5 Prop 4 cites "ASM_YNORM §0 centred Lipschitz". It must use the Lip of §3 here (floor 2). The logic is unchanged.
- N4. §3 "FLAG 'fixRe'": still unresolved in code. The corb/orbit border carries Re plus 2 amplitude rows (see §0).
- N5. §1 harness row "Om_bar = forward team's Ω": the old orbit has Ω̄ = 0.38249 [R] (ASM_NORM's placeholder was 0.4508). This is not a conflict, just an update.

**lipx_Z2**
- L1. Uses the uncapped W = √(1+r)√(1+r−x₁) throughout, and the "units B" header. Read it as Ŵ. The osc fallback C_BS = 3.757 was computed for W and does not transfer. It is not needed.
- L2. §0/§7 additive "2 + L_Λ + L_ext + L_mix": valid but cruder. Replace it with the max form. "L_Λ(r) ≈ 2 + 1.3e-7r" is a differently normalised object from ℓ₁+m₁ (it includes the interior-coupling count). Do not add it to the max form.
- L3. §1 Y: "ψ/wall/DtN rows as in ASM_YNORM". That imports the withdrawn Y2 and the Ŵ² k=0 DtN weight. Use §2.3.
- L4. §1 consistency check "W|u₀| O(1)" presumes the perturbation u₀. It holds only for ũ₀ (§1), and then only as [E].
- L5. §4 "Use the constant matching whatever ASM_NORM fixes": now fixed, two-sided, C_h = 1.
- L6. §7 indicative numbers (Lip ≈ 5, ‖A‖ ≈ 150) predate the μ weights. ‖A‖ can change by factors of 2 or ½ per block (§3).

**Found here (not in nconv)**
- F1. nconv fixed no Y weight for the interior ψ rows and the wall rows. §2.3 proposes one. This is affine, so Lip is unaffected, but ‖A‖ depends on it. The referee should confirm.
- F2. The κH¹ tail block and graph terms are absent from X. If a tail is used, X must be extended, and L_mix together with the ‖A‖ tail rows are defined relative to that extension [OPEN].
- F3. ℓ₂ is defined via t_k(ω̄) at the centre. For the Lipschitz constant on the ball, the term Λ′(Ω)δ_ω h_Ω is covered by ℓ₁ with sup over |Ω−Ω̄| ≤ r. So Λ′*, Λ″*, and hence ℓ, m, depend on r. The radii-polynomial step must use their values at the r being tested [P, a bookkeeping point].

## 7. Status
Complete as a specification: X, Y (except the F1 weights, proposed), μ weights, Y0/Z0/‖A‖/Z2/phase formulas, the affine shift, and the enclosure. Every [P] item was checked by hand against nconv, ASM_YNORM §3 and ASM_NORM §§2–5 under the new X.
Open (unchanged by this item): ℓ₁ (E ≈ 1), m₁, m₂, L_ext, L_mix, ‖A‖ incl. the gradient rows (N5.7), C_φ and p(v̄) on x̄, H1, sup Ŵ|ũ₀| on x̄, the Re-fixed square border in code, and a converged x̄ for Y0 and Z0.
