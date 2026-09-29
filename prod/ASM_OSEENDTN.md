# ASM_OSEENDTN — exterior operator linearized about the mean flow ū₀ (asm_oseendtn_, round 1, awaiting referee)

Pure math. The only computation was a <1 s evaluation of the closed-form numbers in §3 (inline python, not saved; floating point).
No MORNING_RUNS entry. Conventions follow ASM_ETACOUP: ν = 0.04, Ω = 0.3825, λ_k = ikΩ, ū₀ = e₁ + w̄₀, F_D ≈ 1.4.

## 1. Reformulation
Row k ≠ 0 of DF(x̄) restricted to r > R, with the m = 0 terms moved INTO the operator:
  L♯_k ω := ikΩ ω + (ū₀·∇)ω − νΔω + (v[ω]·∇)ω̄₀,   v[ω] = ∇^⊥Δ⁻¹ω (Biot–Savart of ω·1_{r>R}),
  with ω = 0 on r = R (the homogeneous exterior block P_ee) and decay at ∞.
The remaining exterior perturbation is only m = ±1, ±2 (m = ±1 as already handled in ASM_SCHUR §4 / Prop. D via K_ext·A₁²;
m = ±2 via ASM_ETACOUP Lemma with A₂ (dipole, ~r⁻²) and G₂ (exponentially small)). The term η_coup (m = 0) no longer exists.

## 2. The DtN map about ū₀ (PROVED, algebra)
Write P = [[P_ii, P_ie],[P_ei, P_ee]] for the split r < R | r > R, with P_ee = L♯ (+ m=±2 part).
  Λ♯_k := P_ie (P_ee)⁻¹ P_ei (exterior DtN about ū₀),   Λ^{e1}_k := P_ie (L^{e1}_k)⁻¹ P_ei (the certified Oseen DtN).
Second resolvent identity, with V₀ := L♯ − L^{e1} = (w̄₀·∇) + (v[·]·∇)ω̄₀:
  Λ♯ − Λ^{e1} = − P_ie (L♯)⁻¹ V₀ (L^{e1})⁻¹ P_ei.            (DtN-diff)
Meaning: the boundary response is changed only by what V₀ generates in the wake AND is read back at r = R (P_ie is local at
the trace). Downstream-generated vorticity returns upstream only by diffusion (Oseen upstream factor e^{−(r+x₁)/2ν}) or by the
Biot–Savart velocity, which for an oscillating harmonic of wavenumber ≈ kΩ decays over ≈ 1/(kΩ). This is why the DtN
difference can be small even though the whole-wake coupling η_coup ≈ 900 is not: the Neumann in ASM_SCHUR §4 summed the
full downstream mass ‖K_1‖_{L¹} ≈ 1/c₁, while (DtN-diff) only sees the reflected part. [the "why" is ARGUED, not proved]

## 3. Lemma 2♯ (numerical-range bound for L♯_k) — PROVED given ε_k
Let ε_k(R) := sup_ω |⟨(v[ω]·∇)ω̄₀, ω⟩| / ‖ω‖²_{L²(r>R)} and U := sup_{r>R}|ū₀|. Then for k ≠ 0
  ‖(L♯_k)⁻¹‖_{L²→L²} ≤ 1/(c♯_k − ε_k),   c♯_k := ν t*²,  t* = (√(U² + 4ν|k|Ω) − U)/(2ν),   provided ε_k < c♯_k.
Proof. z = ⟨L♯ω, ω⟩. div ū₀ = 0 and ω|_{r=R} = 0 ⇒ Re⟨(ū₀·∇)ω, ω⟩ = 0 and |Im| ≤ U‖∇ω‖‖ω‖. With t = ‖∇ω‖/‖ω‖:
Re z ≥ (νt² − ε)‖ω‖², |Im z| ≥ (|k|Ω − Ut − ε)‖ω‖². So ‖L♯ω‖‖ω‖ ≥ |z| ≥ (min_t max(νt², |k|Ω − Ut) − ε)‖ω‖² =
(c♯ − ε)‖ω‖². The adjoint (−ū₀ advection, transposed stretching, same ε) obeys the same bound, so L♯ is invertible
(standard closed-range + injective adjoint; domain details at infinity ASSUMED standard). ∎
Values (U = 1 / U = 1.05): c♯₁ = 5.68e-3 / 5.17e-3 (1/c♯₁ = 176 / 194), c♯₂ = 2.21e-2, c♯₃ = 4.83e-2, c♯₄ = 8.37e-2, c♯₈ = 0.304.
Check: c♯_k ≈ νk²Ω² = c_k of ASM_ETACOUP, i.e. 1/c♯ reproduces the Oseen ‖K_k‖_{L¹} scale. The large factor is structural
(slow downstream decay of the k-th harmonic), not a loss of this method.

Required input ε_k(R) — MISSING. ε_k is NOT finite on plain L²(r>R): Biot–Savart L² → L^∞ fails logarithmically in 2D.
It needs either a weighted L² pair (Kelvin: Γ_k = 0 for k ≠ 0 gives a dipole v, so v ∈ L²; a Hardy-type ‖v‖ ≤ C‖(1+|x|)ω‖
is the natural candidate) or an H¹ interpolation. ESTIMATE (wake scaling, v ≈ ω/(kΩ) for the resonant part, Oseen wake
|∂_yω̄₀| ≤ 24.7·x^{−3/2}):  ε_k(R) ≈ 24.7 R^{−3/2}/(kΩ):  ε₁(200) ≈ 0.023 > c♯₁ = 0.0057 (FAILS),  ε₂(200) = 0.011 < 0.022,
ε_{k≥3}(200) fine. Threshold ε_k < c♯_k: R ≳ 505–540 (k=1), 130 (k=2), 60 (k=3), 35 (k=4). [ESTIMATE, Oseen asymptotics]
Compare: the sup-weight Neumann of ASM_ETACOUP needed R ~ 10⁷–10⁸. A weighted-in-x₁ multiplier e^{−γx₁} adds γ/2 − νγ²/2
to Re z (would lower the k=1 threshold) but makes Biot–Savart unbounded for downstream sources; not pursued to a proof.

Norm mismatch (MISSING): Lemma 2♯ is L²; X/Y use sup weights W³|ω_k|, W²|∇ω_k|. A transfer L² → weighted sup
(parabolic-type local smoothing on unit balls plus the ETACOUP weight-transfer (iii)) is needed, like Lemma 2 Step 2.

## 4. ASM_SCHUR §4 Schur step without η_coup
S := P_ii − Λ♯ = (P_ii − Λ^{e1}) − (Λ♯ − Λ^{e1}) − Λ_{±2}, where a_R := ‖(P_ii − Λ^{e1})⁻¹‖ is the existing certificate.
  a_S := ‖S⁻¹‖ ≤ a_R / (1 − a_R(δΛ + η_{±2})),   δΛ := ‖Λ♯ − Λ^{e1}‖ ≤ ‖P_ie‖·e♯·‖V₀(L^{e1})⁻¹P_ei‖,
  e♯ := ‖P_ee⁻¹‖ ≤ 1/(c♯_k − ε_k − η♯_{±2}),
  ‖P⁻¹‖ ≤ a_S(1 + e♯‖P_ie‖)(1 + e♯‖P_ei‖) + e♯.                                  [PROVED, block algebra]
k = 0 row: unchanged (Prop. D nested Schur); k ≠ 0 ← k = 0 is now inside P_ee, so no η_coup term appears anywhere.
η_{±2}: ASM_ETACOUP Lemma with m = ±2 only (G₂ exp small; A₂ ~ D/r² dipole) — INDICATIVE small at R = 200, but with
the kernel constants M♯ replacing M0/M1 (not yet derived in the sup norm).
Open quantitative risk: δΛ. The honest estimate δΛ ≈ C·G(R)/(kΩ)² with G(200) = 8.7e-3 gives ≈ 0.06·C at k=1 with an
unknown trace constant C; with a_R ~ 50 this is O(C), so closure is NOT established.

## 5. Status
| piece | status |
|---|---|
| reformulation, (DtN-diff) identity, block bound §4 | PROVED (algebra) |
| Lemma 2♯: ‖(L♯_k)⁻¹‖_{L²} ≤ 1/(c♯_k − ε_k), c♯ explicit | PROVED given ε_k (invertibility at ∞ assumed standard) |
| ε_k(R) weighted Biot–Savart–stretching constant | MISSING (estimate: k=1 needs R ≳ 500) |
| δΛ bound (reflected part) and trace constants | MISSING (argued small; estimate O(C)) |
| L² → X/Y sup-weight transfer | MISSING |
| η_coup | ELIMINATED (m=0 inside P_ee) |
No MORNING_RUNS entry: no small computation is certain to close any of these gaps; they are mathematical.
