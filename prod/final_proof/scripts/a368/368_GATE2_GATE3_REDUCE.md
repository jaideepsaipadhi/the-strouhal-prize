# 368 — Gate 2 and K_tr under the sharp budget (366): what each open item must now deliver (arithmetic, seconds)

Gate 2 (Z₁ allowance 0.340 realistic / 0.387 optimistic; current 0.089; one shared spare ≈ 0.25):
1. G FD→continuum remainder (359 §5.1). Z₁ = 0.0851 + 0.03645(τ_eff − 0.188), τ_eff = 0.188·P·G/1.00567 ⇒ G_max = 38.2 (45.0).
   Certified discrete G = 1.5302 ⇒ tolerates a continuum/discrete ratio ≤ ×25 (using the whole spare; ×10 leaves 0.15 spare).
   Requirement becomes a CRUDE a-priori bound (e.g. μ_R ≤ ~10–20), not 3-digit convergence. REDUCED (lemma owed, but crude).
2. ∫_tail Lφ boundary channel and analytic Q_L ≤ 0 (359 §5.2–3): both enter through μ_R ⇒ same ×10–25 tolerance. REDUCED.
3. Core half at k ≠ 0 (361: Ĝ_core 2.86 proxy): increment = 0.105·0.165·Ĝ·1.04·6.97e-3·0.26/(1 − g₁), g₁ = 7.25e-3·Ĝ.
   Ĝ = 30 → 1.3e-3; 70 → 4.6e-3; 100 → 1.2e-2. Binding constraint is Schur invertibility g₁ < 1 ⇒ Ĝ_core < 138; target Ĝ ≤ 70.
   REDUCED to one orbit-side number (corejac361.py, ~20 min, small) with ×24 headroom over the proxy.
4. k = 0 border = V82 row S3 (ring loop): budgeted via ρ_h; with the spare, ρ_h,0 ≤ 1.1e-5. Orbit output (gate 3).

K_tr L¹ rows (367 addendum): crude barrier bound is rigorous but expensive: |ω| ≤ Mφ (M = sup_ring W|ω|) gives
∫_line φ dy = 159.3 ⇒ L_f ≤ 908·M, L_d ≤ 600·M (vs coefficients ~1.4 on the sup rows) ⇒ ×15–600, exceeds the K_tr tolerance 2.2.
⇒ L-rows need the Poisson-kernel line-mass lemma, OR (cheaper) evaluate the L-rows of the residual-induced trace directly on the final
orbit (Δτ on the line from the exterior Oseen solve of the ring residual — a linear solve, orbit-side). OPEN.

## Addendum: the G continuum remainder (359 §5.1) — structure + float evidence (rnorm*.py, seconds)
- L = ∂² + (η/2)∂ + 1 confirmed from the identity JFLφ = −φ + ηf/2 (checked by hand). Every L in 𝓡 sits to the right of K = φ̂_D′JF,
  so the continuum 𝓡 is a BOUNDED operator on L²_w(odd): K𝓖_ε = Σ_n (−sε)ⁿ K Mⁿ L + sεK(I+sεM)⁻¹N, M = G + K.
- Float operator norms (grid-independent, n 801 vs 1601): ‖K‖ 1.55, ‖G+K‖ 1.60 (ε₀‖M‖ = 0.268 < 1), ‖N‖ 1.22, ‖KL‖ 0.49,
  ‖KML‖ 0.90, ‖KM²L‖ 0.78 (no growth); ‖K𝓖_ε₀‖ 0.59/0.42; μ_R 0.144 (s=−1) / 1.19 (s=+1) — agrees with 356/359.
- Crude sign-agnostic bound from these: ‖K𝓖‖ ≤ 0.49 + ε₀·0.9/(1−0.268) + ε₀‖K‖‖N‖/(1−0.268) ≈ 1.13 ⇒ μ_R ≤ ‖N‖ + ¼ + 1.13 ≈ 2.6
  ⇒ G ≤ (1+ε₀·1.77)(1−ε₀)^{-½}·exp(2ε₀·2.6/(1−ε₀)) ≈ 4.0, vs G_max 38: ×9.5 margin. So the remainder question is SETTLED IND.
- Rigour: needs certified operator norms of explicit Gaussian-kernel integral operators (no discretisation). Hilbert–Schmidt is too crude
  (HS‖K‖ 38.8 ⇒ ε₀‖M‖ 6.7, Neumann fails). Route: weighted Schur test (sup_η ∫|k(η,σ)|h(σ)/h(η)·√(w(η)/w(σ)) dσ with h = w^{-1/2}·poly),
  each a 1-D arb integral. Status: REDUCED to ~6 arb Schur integrals; the ∫_tail and Q_L items (359 §5.2–3) are subsumed (crude μ_R does
  not use Q_L; tail enters through the same norms).

## Addendum 2: L-free form of K𝓖 (PROVED; float-checked, chi.py)
Let S := JF, χ := Sψ where (I + sε(G+K))ψ = (L + sεN)φ. Two integrations by parts (F(Gψ) = G·Fψ + F(G′Fψ), J(Gu) = G·Ju − J(G′Ju),
Fψ = χ′) give the commutation identity
    S(Gψ) = 𝒢̃χ,   𝒢̃ := G − 2J∘G′ − S∘G″      (float check: 3e-5, FD error)
and SLφ = Bφ, B := −I + (η/2)F. Applying S to the ψ-equation:
    χ = (I + sε(𝒢̃ + S∘φ̂_D′))⁻¹ (B + sε S N) φ,   K𝓖_εφ = φ̂_D′ χ.
No L and no discretisation anywhere: this is 359 §5.1's "L-free form of K𝓖". Float: ‖K𝓖‖ 0.600 (s=−1) / 0.428 (s=+1) vs direct-FD 0.591 / 0.416.
Function space: χ is not in L²_w (S maps odd φ to functions → const at ∞), so take χ ∈ L²_v with v = min(w, (1+η²)⁻¹);
then ‖φ̂_D′χ‖_w ≤ sup(φ̂_D′²w/v)^{½}‖χ‖_v (finite: ~η⁶e^{−η²/4}).
Remaining for rigour: Schur-test (arb) norms of B: w→v, SN: w→v, 𝒢̃ and S∘φ̂_D′ on L²_v (Neumann needs ε₀‖·‖ < 1), plus ‖N‖_w, c_S.
All explicit kernels on the half-line (odd symmetry). Tolerance ×9.5 (G ≤ 38 allowed vs ≈4 crude).
