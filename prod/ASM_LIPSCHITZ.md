# ASM_LIPSCHITZ — Lipschitz constant of DF on B(x̄, r) (assembly item asm-lipschitz, prefix asm_lip_)

Pure mathematics, plus one read of existing data (the orbit .npy, under a second). Nothing was run beyond that. No MORNING_RUNS entry is proposed: no small computation would close a gap here with certainty (see §7).
Conventions follow ASM_THEOREM §0, §2 and §8: ν = 1/25, W = √(1+r)√(1+r−x₁), Fourier in s = Ωt.

## 0. Summary
Z₂ = ‖A‖_{Y→X}·Lip, with

  **Lip(r) = 2 + L_Λ(r) + L_ext + L_mix**   (with the norm of §1 and option (a) for D),

- 2 comes from the interior rows (bilinear J plus Ω∂_s). **PROVED**, and it holds for all r.
- L_Λ(r) comes from the Ω-dependence of the k ≠ 0 Oseen DtN rows. F is **not** exactly quadratic there, which corrects ASM_THEOREM §8.1. L_Λ(r) ≈ 2 + O(10⁻⁶ r)·(row scale). **ESTIMATE**, reduced to named evaluations.
- L_ext comes from the exterior nonlinear forcing, if it is kept inside F. ESTIMATE ~0.02, with one gap near r = R. **MISSING (rigorous).**
- L_mix is the X_fin/X_tail norm compatibility. It is reduced to the embedding constants C_H and β_N. **MISSING numbers.**

**Main structural result:** put sup W|∇ψ_k| directly in X. Then the Biot–Savart constant C_BS (ASM_THEOREM leaf N4c) **disappears from the Lipschitz bound**. The replacement for 2(C_BS+1) is exactly 2. This is necessary as well as convenient: with ω₀ weighted by W, C_BS = ∞ (§2).

## 1. The grad-ω decision: add sup W²|∇ω_k| to X (not the fixed-point form)
X-norm per harmonic (a max over the pieces):

  n_k(ψ_k, ω_k) = max( sup W|∇ψ_k| , sup W^{a_k}|ω_k| , sup W²|∇ω_k| ),  with a₀ = 1 and a_k = 3 for k ≠ 0.

  ‖x‖_X = Σ_k ρ^{|k|}(1+|k|) n_k + |Ω| + |D| (+ the graph term ‖𝓛₀ω‖_Y of ASM_THEOREM §8.2).

  ‖g‖_Y = Σ_k ρ^{|k|} sup W³|g_k| on the vorticity rows, plus the boundary/DtN rows (§4), plus |·| on the phase and D rows.

Why not the fixed-point form T = x − AF with ∇ω left out of X:
- D²F[h, g] contains ∇^⊥ψ^h·∇ω^g. If X controls only ω in weighted sup, this is a derivative of an L^∞ function, i.e. a W^{−1,∞} object.
- Z₂ = ‖A D²F‖ would then need A: W^{−1,∞}_{W³} → X, i.e. a smoothing weighted inverse. Its bound is a harder, new certificate.
- The fixed-point form does not remove the loss. It only relocates it into A.
- Adding sup W²|∇ω_k| costs only this: A must map Y into the ∇ω seminorm.
  - On the finite block, ∇ of the polynomial/FD representation is an exact linear map.
  - On the tail, it is included in the round-7 tail constant (the H¹ part already carries ∇).
  - The graph norm (§8.2) keeps DF(x̄): X → Y bounded.

**Decision: add sup W²|∇ω_k| to X, for all k. W² suffices for every k (§3).**

## 2. The ψ-velocity term: C_BS is eliminated, and it had to be
ψ is an independent unknown, and Δψ_k + ω_k = 0 is a row of F. So X may carry sup W|∇ψ_k| itself, and the relation between ψ and ω is enforced by the equation, not by the norm.

C_BS would have been infinite. Take k = 0 with ω₀ ~ W⁻¹. Off the wake, W ≈ r, so |ω₀| ~ r⁻¹, and the Biot–Savart integral ∫|x−y|⁻¹|ω₀(y)|dy ≥ ∫^R r⁻¹·r⁻¹·r dr = log R, which diverges. The true k = 0 velocity decays like W⁻¹ (Oseen wake: r^{−1/2} in the wake, r⁻¹ off it) only because of the Oseen structure (the drag Oseenlet), not because of ∫|x−y|⁻¹|ω|.

So the decay of u₀ belongs to the **linear inverse** (A must map Y → sup W|∇ψ₀|, which is leaf N5.7) and not to the Lipschitz constant. **Leaf N4c (C_BS) is closed by removal.** Tell the owners of N5.7 / ff_ that their k = 0 inverse bound must include sup W|∇ψ₀|.

## 3. Interior rows (vorticity equation, ψ rows, wall rows): Lip_int = 2, PROVED
F_ω,k = ikΩω_k + Σ_{j+l=k} ∇^⊥ψ_j·∇ω_l + ∂₁ω_k − νΔω_k. The ψ rows and the wall (Thom/Wood) rows are affine. On these rows D²F is exact and constant:

  D²F[h, g]_k = Σ_{j+l=k} (∇^⊥ψ^h_j·∇ω^g_l + ∇^⊥ψ^g_j·∇ω^h_l) + ik(h_Ω ω^g_k + g_Ω ω^h_k).

Pointwise, W³|∇^⊥ψ_j·∇ω_l| = (W|∇ψ_j|)(W²|∇ω_l|) ≤ n_j n_l. Sum with ρ^{|k|} ≤ ρ^{|j|}ρ^{|l|}:

  ‖B(h, g)‖_Y ≤ (Σρ^{|j|}n^h_j)(Σρ^{|l|}n^g_l) ≤ a·b,  where a = ‖h_{ψω}‖ and b = ‖g_{ψω}‖.

Ω-term: sup W³|k ω_k| ≤ |k| n_k, since a_k = 3 for k ≠ 0. For k = 0 the term vanishes, so the weaker a₀ = 1 is harmless. Hence ‖ik h_Ω ω^g‖_Y ≤ |h_Ω|·b.

Total: 2ab + αb + βa ≤ 2(a+α)(b+β) ≤ 2‖h‖‖g‖. So

  **‖D²F_int‖_{X×X→Y} ≤ 2, and ‖DF_int(x) − DF_int(y)‖ ≤ 2‖x − y‖ for all x, y (no radius restriction).** [PROVED]

Remarks:
- If a max-combination is used for (fields, Ω, D) instead of a sum, the constant becomes 4.
- The free stream in ψ₀ is affine and contributes nothing.

## 4. Far-field (DtN) rows. F is NOT quadratic in Ω here (correction to ASM_THEOREM §8.1)
At r = R, harmonic k:
- ω-row: ∂_rω_k − Λ_k(Ω)ω_k = 0;
- ψ-row: ∂_rψ_k − Λ^Lap ψ_k − M_k(Ω)ω_k = 0.

Here M_k is the exterior Biot–Savart of the Oseen-periodic exterior vorticity; for k = 0 it is augmented by the D-column. Λ^Lap is Ω-free. For k = 0, Λ₀ and M₀ are Ω-free, because the symbol is ikΩ = 0. So the Ω-dependence sits only in the k ≠ 0 rows, and there it is analytic, not polynomial:

  ζ = e^{x₁/2ν}φ, (Δ − κ_k²)φ = 0, κ_k² = 1/(4ν²) + ikΩ/ν, so κ_k = (1/2ν)√(1 + 4iνkΩ).

  ∂_Ωκ_k = ik/(2νκ_k), so |∂_Ωκ_k| = k/|1+4iνkΩ|^{1/2} ≤ k.
  ∂²_Ωκ_k = b²/(4κ³) with b = k/ν, so |∂²_Ωκ_k| ≤ 2νk² = 0.08k².

Exact representation (for a rigorous bound): ∂_ΩΛ_k g = ∂_r w|_R, where (ikΩ + ∂₁ − νΔ)w = −ik ζ_g outside B_R, w = 0 at r = R and w → 0 at infinity. This is the exterior Oseen-periodic Dirichlet resolvent applied to the extension of g.

Named evaluations:
- Λ′_k := sup over Ω ∈ [Ω̄ ± r] of ‖∂_ΩΛ_k‖, from (trace in the X-weight W³) to (the DtN-row Y-weight); M′_k likewise; Λ″_k and M″_k for the second derivative.
- Principal-symbol estimate: Λ′_k ≈ |∂_Ωκ_k| ≤ k. At the principal-symbol level, the conjugation by e^{R cosθ/2ν} changes nothing, since a scalar commutes with it. The m²/(κR)² correction conjugates to (∂_θ + a sinθ)²/(κR)² with a = R/2ν, which is O(1)·k. [ESTIMATE]

Lipschitz of DF on the DtN rows over B(x̄, r):

  DF(x)h − DF(x̄)h = [∂_ΩΛ(Ω)ω − ∂_ΩΛ(Ω̄)ω̄]h_Ω + [Λ(Ω) − Λ(Ω̄)]h_ω  (and the same with M).

  **L_Λ(r) ≤ 2·sup_k (Λ′_k + M′_k)/(1+|k|) + r·Σ_{1≤k≤K} ρ^k (Λ″_k + M″_k)·|ω̄_k|_{R-trace}.**

- The first term is ≈ 2 by the symbol estimate. The factor (1+|k|) in X absorbs the k.
- The second term needs x̄ only (k ≤ K). It is ≲ 0.08·r·Σk²|ω̄_k(R)|·(row scale).

**Data read (orbit_Re50_64x32_R100_K3.npy, last radial row = r = R assumed):**
- Tail scalars: D̄ = 1.51955, Ω̄ = 0.382494, Re = 50. The last scalar is Re, not a third unknown.
- Blocks are ordered (ψ_k, ω_k), k = 0..3.
- Outer-ring max|ω̄_k|: k = 1: 1.6e-6, k = 2: 1.5e-12, k = 3: 4.7e-13.

So Σk²|ω̄_k(R)| ≈ 1.6e-6, and the second term is ≈ 1.3e-7·r·(row scale). Even with a worst-case W(R)³ ≤ 2.9e6 row scale, it is ≤ 0.4r, and on the wake side it is much smaller. [INDICATIVE: the layout was inferred and the row scale is not fixed]

**Row scaling: MISSING design decision.** The DtN-row Y weight must be the same one used in Z₀/‖A‖. Recommendation: use the X-weight of the trace, W(R,θ)³ for k ≠ 0 and W² for the ∂_r ω rows. Then Λ′_k/(1+k) ≤ ~1 is scale-free.

## 5. Border and phase unknowns
- F_D = D − 𝒟[ω₀] is linear, so it contributes 0.
- The phase row ⟨ω₁, ∂_sω̄₁⟩ is linear, so it contributes 0.
- D in the k = 0 DtN rows (the D-column) is linear, so it contributes 0.
- **Option (b) only:** if the interior ψ₀ is split as D·𝔒 + ψ̃₀, the bilinear term gains J(D𝔒, ω), with L_D = 2C_𝔒, where C_𝔒 = sup W|∇^⊥𝔒_drag|. This is finite, since the Oseenlet velocity decays like W⁻¹. Under option (a) of ASM_THEOREM §2.1, which is recommended and matches d3q9, **L_D = 0.**

## 6. Remaining terms
**L_ext, the exterior nonlinearity, if the exact theorem keeps it in F as an exterior forcing E(x) in the DtN rows.** E is quadratic in the exterior fields, which are linear in the traces. Using ROUTE_B_MATH Lemma A, recomputed at ν = 0.04 with Ω = 0.3825:
- c₁ = νΩ² = 5.85e-3, and K_ext = (2π)⁻¹√(ν/R)·2/c₁ = 1.09 at R = 100.
- A₁ ≤ n₁/W(R) with W(R) ≥ √101 ≈ 10.

This gives L_ext ≈ 2·1.09·(1/100) ≈ 0.022 in sup-u units. [ESTIMATE]

GAP: Lemma A bounds the response at |x| ≤ R₀/2. At the row r = R itself, the potential kernel integral ∫ds/(s − R) diverges logarithmically near s = R. A near-field bound for sources in R < |y| < 2R is needed, or the rows must be moved inward. **MISSING (math).**

**L_mix, the tail-norm compatibility.** Tail components carry κ‖Qv‖_{H¹}. In the bilinear term:
- The ∇ψ_tail factor: ω ∈ H¹ ⇒ ∇ψ ∈ H² ⊂ L^∞, with constant C_H (a weighted Sobolev embedding).
- The ∇ω_tail factor lies only in L². So products with a tail ∇ω must land in the L²-type tail Y.
- Projecting back onto the finite sup block costs a Bernstein factor β_N ≤ √(#modes).

  L_mix ≤ 2·max(C_H, β_N·C_H)/κ.

C_H and β_N are named and not computed. If κ is chosen ≥ 2β_N C_H, then L_mix ≤ 1. **MISSING numbers.** They are pure analysis; there is no run.

## 7. Status table
| piece | value | status |
|---|---|---|
| grad-ω decision | add sup W²\|∇ω_k\| to X | DECIDED, justified in §1 |
| C_BS (N4c) | eliminated (sup W\|∇ψ_k\| is put in X) | PROVED; its burden moves to N5.7 |
| Lip_int | 2 (4 with a max-norm) | PROVED |
| L_Λ(r) | ≈ 2 + ≤ 1.3e-7·r·scale | ESTIMATE; named Λ′, M′, Λ″, M″ |
| L_D | 0 (option a) / 2C_𝔒 (b) | PROVED / named |
| phase, F_D, ψ, wall rows | 0 | PROVED |
| L_ext | ~0.02 | ESTIMATE; near-field gap MISSING |
| L_mix | 2 max(C_H, β_N C_H)/κ | reduced; numbers MISSING |
| **Lip(r)** | **≈ 4 + L_ext + L_mix ≈ 5** | the interior part is rigorous; the rest is estimated |

NK check (INDICATIVE): Z₂ ≈ 5‖A‖. With ‖A‖ ~ 75, the condition (1 − Z₀)² > 4Z₂‖A‖‖F(x̄)‖ needs ‖F(x̄)‖_Y ≲ 2e-6 (for Z₀ ≈ 0.5). The expected spectral residual is ~1e-10.

No MORNING_RUNS entry: the remaining items are analytic constants or design decisions, and no small computation is certain to close any of them.
