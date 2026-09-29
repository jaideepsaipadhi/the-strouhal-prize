# mid_tauR — τ_R: DtN-row defect of u = E∗f (f from mid_asm7_LEMMA_A_LEAF) at r = R
Status: MATH (hand). No runs, no numerics beyond 1/ν = 25. No MORNING_RUNS entry.
Setting: -νΔu + ∂₁u + ∇p = f, div u = 0, k = 1/(2ν); u = E∗f, ω = curl u, ψ streamfunction.
f = −1_A G, A = {R0<|y|<R}, G = (a·∇)b + (b·∇)a (a,b ∈ {v̄±1, h±1}), i.e. the SAME f as (A-bil) (Lamb split
∇φ + V is only a device for the sup bound; for regularity use f itself).
k=0 DtN rows at r=R (ASM_LIPSCHITZ §4, weights ASM_YNORM_K0DTN): ω-row ∂_rω − Λ0ω; ψ-row ∂_rψ − Λ^Lap ψ − M0ω (+D col).
"Defect" := value of these rows on u when the interior side uses the INNER limit r→R⁻ and Λ0, Λ^Lap, M0 are the
exterior (decaying) DtN maps.

## Lemma T1 (exterior exactness). If supp f ⊂ closed B_{R1}, R1 ≤ R, then on r>R1 the pair (ω, ψ) of u = E∗f is in the
range of the exterior DtN maps: ∂_rω⁺ = Λ0 ω and the ψ-row holds with the OUTER limits.
Proof. ω = curl E ∗ f; curl E(x−y) is a finite combination of ∂-derivatives of e^{k(x1−y1)}K0(k|x−y|). So
φ := e^{−kx1}ω = Σ ∂^α[K0(k|·|)] ∗ (e^{−ky1} f) (compactly supported distribution). Graf's addition theorem for K0 (valid
|x|>|y|) expands each term as Σ_m c_m K_m(kr)e^{imθ} on r>R1, which is exactly the class on which Λ0 is defined
(ζ = e^{kx1}φ, (Δ−k²)φ=0, decaying; mid_extdebyenorm / ASM_LIPSCHITZ §4). Hence ∂_rω⁺ = Λ0ω.
ψ: Δψ = −ω; ψ = BS[ω 1_{r>R}] + harmonic in r>R; u = O(r^{-1/2}) so the harmonic part is c0 log r + const + Σ_{m≠0} α_m r^{-|m|}e^{imθ};
m≠0 is exactly Λ^Lap, M0 is exactly the BS part, and the m=0 piece is the D-column/circulation entry. ∎
CAVEAT (T1-m0): the m=0/D-column match requires the D unknown and the circulation constant of the row convention
(ASM_K0COMPAT (M)) to be set to u's own net force/circulation. Not re-derived here (convention not read in full).

## Lemma T2 (jump across the sharp cut, R1 = R). f ∈ L^∞ with compact support ⇒ u ∈ W^{2,p}_loc ∀p<∞ ⇒ u, ∇u
continuous (C^{1,α}) across r=R. Hence u, ω = curl u, ψ, ∂_rψ = −u_θ are continuous: the ψ-row defect is ZERO and
the Dirichlet traces of ω are equal from both sides. The ONLY jump: curl(1_A G) = 1_A curl G + ∇1_A × G and on r=R,
∇1_A = −e_r δ(r−R), e_r×G = G_θ; so the ω-equation −νΔω + ∂₁ω = curl f carries a single layer of density ±G_θ(R,θ),
no δ' (f is a function). Therefore [ω] = 0 and
    ν[∂_rω](R,θ) = ± G_θ(R,θ),    G_θ = e_θ·[(a·∇)b + (b·∇)a].
In particular there is NO single-layer gradient jump in u (the concern in the task): ∇u is continuous; the
normal-layer in the Lamb split (φ n δ) is a pure pressure jump [p]=φ, cancelled against the V-part in G.

## Theorem τ_R. With the sharp cut at R and the ω-DtN row weighted by Ŵ(R,θ) (ASM_YNORM_K0DTN):
  defect_ω(θ) = ∂_rω⁻ − Λ0ω = ∂_rω⁻ − ∂_rω⁺ = ∓G_θ(R,θ)/ν,   defect_ψ ≡ 0 (mod T1-m0).
  ‖defect‖_Y4 = (1/ν) sup_θ Ŵ(R,θ)|G_θ(R,θ)| ≤ (1/ν)(a_a g_b + a_b g_a),   g_a := sup_{r=R} |∇a| (one-sided, r→R⁻),
using Ŵ|a| ≤ a_a on the closed annulus (H2). Quadratic (Y0) case a = v̄1, b = conj v̄1:
  Y0^{A,DtN} ≤ (2/ν)·a1·g1 = 50·a1·g1   (ν = 0.04).
Z0 case (DF, factor 2 of mid_asm7 §2): ≤ (2/ν)(a1 g_h + a_h g1) = 50(a1 g_h + a_h g1), g_h = sup_{r=R}|∇h1|.
So τ_R is NOT a multiplier on sup|u|: the DtN-row cost is a separate additive term, and the sup-bound (A-quad)
contributes nothing to the DtN rows (Dirichlet traces agree). "× b_in" on (A-quad) is WRONG for the DtN block; the
correct DtN block entry is the one above.

## Alternative: margin cut (R1 < R) ⇒ τ_R = 0 exactly (T1), and (A-bil) holds with K_Γ(R1) (K_Γ decreasing, so
K_Γ(R−1) ≈ K_Γ(R)). Price: the strip source 1_{R1<|y|<R}G is no longer in E∗f and must be booked in the interior
k=0 vorticity rows (weight W³ on curl G ⇒ needs ∇ω̄1, ∇h: b-seminorms). A smooth cutoff χ is equivalent to a
χ'-weighted average of margin cuts: sup bound ≤ K_Γ(R−δ), τ_R = 0 if supp χ ⊂ B_{R−δ'}, same strip-booking price.
Recommendation: sharp cut + Theorem τ_R (g1 is x̄-data at r=R; ω̄1(R) ~1.6e-6 at R=100 suggests g1 tiny, INDICATIVE).

## Verified vs open
PROVED (hand): T1 (mod T1-m0), T2, Theorem τ_R, constant 1/ν.
OPEN: (i) T1-m0 D-column/circulation match; (ii) g1 = sup_{r=R}|∇v̄1| from x̄ (evaluation, forward team; needs the
velocity gradient, not in X); (iii) g_h for Z0: X does not obviously control sup_{r=R}|∇h| (∇∇ψ) — if not, the Z0
DtN entry needs an X-row for ∇u at r=R or the margin-cut route; (iv) whether the interior FD rows use the inner limit
(assumed); (v) ω-row weight if R1 repair (W instead of Ŵ): bound unchanged since W|a| convention analogous.
