# 194 — Items 9/11 (+ the merged high-k resolution item): the high-k ring-decay lemma

Setting (per harmonic k, time-mean linearisation, 184/192 caveat): core domain D = {1 < r < R₂}, Dirichlet at r = 1 and at R₂ (172 edge
split: Dirichlet for |k| ≥ 120). Operator (iΩk + A)u + ∇p = f, div u = 0, Au = −νΔu + (Ū·∇)u + (u·∇)Ū, ∇·Ū = 0, Ū = 0 on r = 1.
Data f = Π₁y: solenoidal, f·n = 0, supported in r ≤ ρ_b, **with compactly supported stream function** ψ_f (v30 stream partition).
E_c(k)y = the ring residual of 𝒞_{χ₁}u on S₁ = [ρ_c′, ρ_c], measured in L² mod gradients = ‖R‖_{H⁻¹} of the vorticity residual
R = [ℒ, χ₁]ψ (pressure-free). Constants: U∞ := sup|Ū| = 1.2355 (pol_k16 mean, N192, IND), g := sup|∇Ū| ≤ ‖ω̄‖∞ + … (IND ≈ 8), ν = 2/65.
K := Stokes inverse on D (Dirichlet), ‖u‖₋₁ := ‖∇Ku‖ (= ‖u‖_{H⁻¹}), B := ‖f‖_{L²}.

**Step 1 (L² and H¹ energy).** Test with ū: Ωk‖u‖² ≤ B‖u‖ + g‖u‖², ν‖∇u‖² ≤ B‖u‖ + g‖u‖². For Ωk > 2g:
  ‖u‖ ≤ B/(Ωk − g),  ‖∇u‖ ≤ B/√(ν(Ωk − g))·√(1 + g/(Ωk − g)).
**Step 2 (split off the leading term).** u = f/(iΩk) + u₁ (f is solenoidal, f·n = 0, so f/(iΩk) is admissible except for the Dirichlet
trace — f = 0 near r = 1? only f·n = 0 is guaranteed; see Gap G1). u₁ solves (iΩk + A)u₁ + ∇p₁ = −Af/(iΩk). On S₁, f = 0 and
ψ_f = 0, so **u = u₁ and ψ = ψ₁ on S₁** — the O(1) plateau of the field partition (182: 1.42) is exactly the ψ_f/(iΩk) term, removed here.
**Step 3 (H⁻¹ energy for u₁, no Poincaré constant).** Test with Ku₁ (⟨u₁, Ku₁⟩ = ‖u₁‖₋₁², ⟨−νΔu₁, Ku₁⟩ = ν‖u₁‖², solenoidal):
- advection: ⟨(Ū·∇)u₁, Ku₁⟩ = −⟨u₁, (Ū·∇)Ku₁⟩ and ⟨(u₁·∇)Ū, Ku₁⟩ = −⟨Ū, (u₁·∇)Ku₁⟩ (div u₁ = 0, Ku₁ = 0 on ∂D), each ≤ U∞‖u₁‖‖u₁‖₋₁;
- data: ⟨νΔf, Ku₁⟩/(Ωk) = −ν⟨f, u₁⟩/(Ωk) (−Δ_S K = I on solenoidal fields; ⟨f, ∇π⟩ = 0), advection of f likewise ≤ 2U∞B‖u₁‖₋₁/(Ωk).
Imaginary part, with a := 2U∞ and ‖u₁‖ ≤ ‖u‖ + B/(Ωk) ≤ 2B/(Ωk − g) =: b₁:
  Ωk‖u₁‖₋₁² ≤ νBb₁/(Ωk) + aB‖u₁‖₋₁/(Ωk) + a b₁‖u₁‖₋₁
  ⇒ **‖u₁‖₋₁ ≤ a(B/Ωk + b₁)/(Ωk) + √(νBb₁)/Ωk = O(k⁻²)·B + O(k^{−3/2})·B.**
**Step 4 (the ring residual).** R = −iΩk[Δ, χ]ψ₁ + ν[Δ², χ]ψ₁ + (advection commutators) on S₁, all of ψ₁ = ψ on S₁:
- iΩk term: [Δ,χ]ψ = 2∇·(ψ∇χ) − ψΔχ ⇒ ‖·‖_{H⁻¹} ≤ C_χ‖ψ₁‖_{L²(S₁)} ≤ C_χ c_eq‖u₁‖₋₁, so this term is ≤ Ωk C_χ c_eq‖u₁‖₋₁ = **O(k^{−1/2})B**;
- viscous: ≤ ν C_χ′(‖ω₁‖ + ‖∇u₁‖ + ‖u₁‖)_{S₁} ≤ ν C_χ′·2‖∇u‖ + … = **O(k^{−1/2})B** (√ν/√(Ωk));
- advection: ≤ C_χ″ U∞‖u₁‖_{S₁} + … = **O(k⁻¹)B**.
**Lemma 194 (structure PROVED modulo G1–G3).** For Ωk > 2g: ‖E_c(k)‖ ≤ c₁(Ωk)^{−1/2} + c₂(Ωk)^{−1}, with explicit c₁, c₂ in terms of
U∞, g, ν, C_χ, C_χ′, C_χ″, c_eq. The same proof applies to E_{e→c} (exterior L_w, whole plane: Steps 1–3 use no Poincaré constant, so
they hold on the unbounded domain; S₂ = [20, 24], data on r ≥ ρ_a).
**Plug-in (IND) at k = 120** (Ωk = 52.4, a = 2.47, g ≈ 8, b₁ = 0.045B): ‖u₁‖₋₁ ≤ [2.47(0.019 + 0.045) + √(0.0308·0.045)]/52.4·B
= (3.0e-3 + 7.1e-4)B = 3.7e-3B. With C_χ ≈ 0.3 (χ log-smoothstep on [37,50]: |∇χ| ≤ 0.135, |Δχ| ≤ 0.02) and c_eq ≈ 1–3:
iΩk term ≈ 52.4·0.3·c_eq·3.7e-3 ≈ (0.06–0.17)·B; viscous ≈ 2·0.3·√(0.0308/44.4)·B ≈ 0.016B; advection ≈ 0.3·1.24·0.045B ≈ 0.017B.
**‖E_c(120)‖ ≲ 0.09–0.21**, decaying like k^{−1/2}; measured (192/193): 0.013–0.015 — consistent (bound ≥ measured by ×6–15).
**Items 9/11:** the ζ(k≥120) majorant ρ_R·x·y ≤ 0.2·(0.21)² ≈ 9e-3 ≪ 0.5 **uniformly in k ≥ 120**, and monotone (k^{−1/2}), so the
"monotone decay beyond resolved k" and the Stokes-layer resolution issue are both replaced by an analytic bound — once G1–G3 are closed.

## Gaps (to certify)
- **G1** Step 2 needs f/(iΩk) ∈ the solution space: f·n = 0 holds, but the tangential trace of f at r = 1 need not vanish (Dirichlet on u).
  Fix: Π₁y data vanish near r = 1? Not in general. Use u = f̃/(iΩk) + u₁ with f̃ := f minus a boundary-layer corrector of width
  √(ν/Ωk) (standard Stokes-layer corrector; adds O(k^{−1/4})·(trace of f) — needs a trace bound on f, i.e. f ∈ H^{1/2+} near the wall, or
  the core data are supported away from r = 1). OPEN.
- **G2** c_eq: ‖ψ‖_{L²} ≤ c_eq‖∇^⊥ψ‖_{H⁻¹} on D with ψ = 0 on r = 1, R₂ (biharmonic-type regularity; ~1–3 expected). OPEN (1-D per mode, explicit).
- **G3** the time-dependent coefficients (harmonics ū_j, j ≠ 0 couple k to k ± j): the same energy estimates hold in L²(τ) with U∞, g
  taken as sup over (τ, x) (memory: time-Hilbert pairing, the sectorial tail lemma); the split in Step 2 then leaves ū_j-coupling terms
  of the same order as the advection terms. To be written. Also U∞, g, C_χ are float values (IND).

## Referee 194 — status: STRUCTURE PLAUSIBLE, STEP 4 INVALID AS STATED, DECAY RATE UNPROVEN
- Step 1 ACCEPT (g must be a certified sup, not "≤ ‖ω̄‖∞ + …").
- Step 2 AMEND: needs f ∈ H¹ (−νΔf appears) and ρ_b < ρ_c′ (stated now: 34.7 < 37).
- Step 3 AMEND: advection IBPs and the quadratic solution correct (3.7e-3B checks); but ⟨−Δf, w⟩ = ⟨f, −Δw⟩ + ∫_{r=1} f_θ∂_r w_θ —
  a surviving wall term since f ∉ H¹₀ (second face of G1).
- **Step 4 first bullet REJECTED:** ‖ψ‖_{L²} ≤ c_eq‖∇^⊥ψ‖₋₁ is FALSE for the solenoidal dual norm ‖∇Ku‖ — it only tests ψ against Δ²φ,
  φ ∈ H²₀, which annihilates harmonic functions (r^{±m}e^{imθ}), so c_eq = ∞ (per mode, 2-D harmonic kernel; localising to S₁ doesn't help).
  The full Dirichlet H⁻¹ norm would work but re-introduces the pressure pairing and a Bogovskii (Poincaré-like) domain constant. Falling
  back to ‖ψ₁‖ ≲ ‖u₁‖ gives Ωk·O(k⁻¹) = O(1): no decay. Viscous and advection bullets ACCEPT.
- Plug-in / "ζ ≤ 9e-3 uniformly" REJECTED (rests on c_eq; E_{e→c} not computed; exterior Dirichlet-Stokes inverse hits the Stokes paradox).
- Gap list completed: G1′ wall term + f ∈ H¹; G2 reclassified (norm change + pressure, not a 1-D constant); G4 certified constants (g);
  G5 exterior version (Stokes paradox, separate E_{e→c}); G6 support separation.
Repair directions (next round): (a) estimate ψ₁ on S₁ locally via the vorticity equation with a cutoff between ρ_b and ρ_c′ (the harmonic
kernel is exactly what a local estimate must exclude: the far-field harmonic part of ψ₁ is controlled by the moments of ω₁ = curl u₁,
which Step 3's machinery can bound); (b) the full H⁻¹ norm with an explicit Bogovskii constant on the annulus [ρ_b, R₂].
