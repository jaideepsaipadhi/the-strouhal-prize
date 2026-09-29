# ASM_U0S3H: Hölder part of the Lamb re-gauge Lip bound (asm_u0s3h_, round 1, awaiting referee)
Pure math. Only a <1 s evaluation of the closed forms below. No MORNING_RUNS entry.
Notation: ASM_U0S2 (E={r≥R}, W²=(1+r)(1+s), u,v div-free k=0 velocities) and ASM_NORM_RB (|F|_{C^α_w} = sup|wF| + θ_H[wF]_α, pairs |x−y|≤1, weight inside, 0<α<1, 0<θ_H≤1).

## 1. Seminorms (k=0 exterior velocity rows on E)
A₁ = sup|u₁|,  A₂ = sup(1+r)^{1/2}|u₂|   (sup only; their Hölder parts are DERIVED in §2)
𝔇₁ = |∂₁u|_{C^α_{W²}} = D₁ + θ_H H₁,  H₁ = [W²∂₁u]_α
𝔇₂ = |∂₂u|_{C^α_{W²(1+r)^{-1/2}}} = D₂ + θ_H H₂,  H₂ = [W²(1+r)^{-1/2}∂₂u]_α
‖u‖ = max(A₁, A₂, 𝔇₁, 𝔇₂). The only NEW seminorms beyond U0S2 are H₁, H₂. C^α of u₁ and of (1+r)^{1/2}u₂ are NOT extra rows.

## 2. Hölder of the undifferentiated factors [PROVED]
Path lemma: for x,y∈E, |x−y|≤1, the polar path (r,θ linear) stays in E and has length ≤ κ_R|x−y|, with
κ_R² = (1+1/R)·((Δθ/2)/sin(Δθ/2))², Δθ ≤ 2 arcsin(1/2R). (Uses r_max²/(r_x r_y) ≤ 1+1/R and |x−y|² = Δr² + 4r_x r_y sin²(Δθ/2).)
κ_50 ≤ 1.01000, κ_200 ≤ 1.00250.
Since |x−y|^{1−α} ≤ 1, [f]_α ≤ κ_R sup_E|∇f|.
- |∇u₁|: |∂₁u₁| ≤ D₁W⁻² ≤ D₁/(1+R); |∂₂u₁| ≤ D₂(1+r)^{1/2}W⁻² = D₂(1+r)^{-1/2}(1+s)^{-1} ≤ D₂/√(1+R).
  ⇒ [u₁]_α ≤ κ_R( D₁/(1+R) + D₂/√(1+R) ).
- f₂ = (1+r)^{1/2}u₂: ∇u₂ = (∂₁u₂, −∂₁u₁) (div-free), so |∇u₂| = |∂₁u| ≤ D₁W⁻² exactly (no √2). |∇(1+r)^{1/2}| u₂ ≤ A₂/(2(1+r)).
  ⇒ [(1+r)^{1/2}u₂]_α ≤ κ_R( D₁/√(1+R) + A₂/(2(1+R)) ).

## 3. The bound [PROVED, given the seminorms]
Exact weight splitting: W² u·∇v = u₁·(W²∂₁v) + ((1+r)^{1/2}u₂)·(W²(1+r)^{-1/2}∂₂v). Weights match EXACTLY, so no L_q / c* factor (unlike Y0R §3). With [fg]_α ≤ [f]_α sup|g| + sup|f|[g]_α:
 θ_H[W²u·∇v]_α ≤ θ_H(A₁H₁(v)+A₂H₂(v)) + θ_H κ_R[ (D₁(u)/(1+R)+D₂(u)/√(1+R))D₁(v) + (D₁(u)/√(1+R)+A₂(u)/(2(1+R)))D₂(v) ].
Adding the sup part (U0S2 §3):
 |u·∇v|_{C^α_{W²}} ≤ A₁𝔇₁(v) + A₂𝔇₂(v) + θ_Hκ_Rβ_R‖u‖‖v‖ ≤ (2 + θ_Hκ_Rβ_R)‖u‖‖v‖,
 β_R = 1/(1+R) + 2/√(1+R) + 1/(2(1+R)).
Lamb gauge G′ = −(u·∇v+v·∇u)^⊥ (rotation is isometric for both parts). Symmetrised j=0,k=0 Lip in full C^α_{W²} Y₀:
 **Lip ≤ 4 + 2θ_Hκ_Rβ_R**: R=50: β=0.30947, κβ=0.31256 ⇒ ≤ 4.626 (θ_H=1), 4.063 (θ_H=0.1).
                           R=200: β=0.14853, κβ=0.14891 ⇒ ≤ 4.298 (θ_H=1), 4.030 (θ_H=0.1).
Compare Y0R wake-scale row: 25.3 / 22.3. The unit-scale Hölder costs <16% over the sup part, uniformly in α.

## 4. Compatibility with ASM_NORM_RB's X (R1 k=0 lines) [PROVED for the listed points]
(i) Convention: identical (weight inside the difference, unit pairs, θ_H bookkeeping, uncapped W as in R1). Y₀ gains a Hölder part; NORM_RB §2(Y0) says "no Hölder part" — this item's Y₀ is STRONGER, so Lip must land in it (done here), A: Y₀→X becomes easier, N2 (residual ∈ Y₀) harder.
(ii) a₀ = |∇ψ₀|_{C^α} (weight 1) gives A₁ ≤ a₀ on E, but NOT A₂, 𝔇₁, 𝔇₂: these are genuinely new rows added to X on E (as U0S2 already required).
(iii) The new rows dominate e on E: ω₀ = ∂₁u₂ − ∂₂u₁ gives W|ω₀| ≤ D₁/√(1+R) + D₂ — consistent with e = |ω₀|_{C^α_W}, no conflict.
(iv) k≠0 rows and their Lip (NORM_RB §4, R1 j≠0 monomial, KW) are untouched; A₁ ≤ a₀ keeps the R1 flux form ≤ d·a₀ valid.
(v) Scope: E only. Interior r<R keeps NORM_RB's e·a₀ monomial (open under R1).

## 5. Status
PROVED: §2–§3 constants (explicit, closed form; arithmetic <1 s).
NOT solved (honest): the unit-scale Hölder row does NOT remove U0S2's D₁ ln r gap (Y0R §1: the log comes from scales 1..√r). So under this Y₀, 𝔇₁ is still expected infinite (ESTIMATED), and the j=0 row closes only if (a) Y0R's wake-scale row is adopted (then Y0R's 25.3/22.3 applies; my §2 path lemma could sharpen its c*, not done), or (b) the log-weakened D₁^L pair.
MISSING: C_A for Y₀→(A₁,A₂,𝔇₁,𝔇₂) including H₁,H₂ (kernel-based; Schauder alone insufficient in the wake), A₂'s ∂E half, N2, Γ_R term.
