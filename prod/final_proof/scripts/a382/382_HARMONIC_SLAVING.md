# 382 — Harmonic slaving: Newton on a small core, the high harmonics by triangular block solves

Status: **written 2026-11-18; refereed same day: AMEND (382_REFEREE.md, R1–R8); amendments applied below, marked [R#].** Setting: Re = 65 (ν = 2/65), R₀ = 300, gal Fourier-in-time
representation, ledger v99 harmonic-truncation finding (the binding cost item).

## 0. Problem and claim

v99: the Y-norm is ℓ¹ in k with weight (1+|k|) and no high-k discount, so the residual on the harmonics just
outside the band, F_{K+1}, …, F_{2K}, enters Y at ≈ 4|F_{K+1}|. With measured decay ≈ 0.43 per harmonic this forces
K ≈ 18–22. In the coupled Newton every harmonic carries a preconditioner block (≈ 2.25 GB/k on the common mesh),
so K = 22 costs ≈ 52 GB of 66 GB.

**Claim.** Nothing in the NK proof requires x̄ to come from a coupled Newton solve. 105/364 take *any* x̄
(a trigonometric polynomial of degree K_s) and measure Y = ‖F(x̄)‖ exactly; the operator A on |k| ≥ K is
L_A and does not depend on how x̄ was produced. So we can split x̄ = core ⊕ tail:

- **core** k ≤ K_c (K_c ≈ 8): full coupled Newton, as now;
- **tail** K_c < k ≤ K_s (K_s ≈ 20–22): the harmonic equations are *block lower-triangular in k up to one
  explicitly bounded downward coupling* (Lemma 1). Solve them one harmonic at a time, each on its own
  truncated radial domain (§4), iterating to a contraction (Lemma 2).

This is a statement about how to **compute** x̄. It changes no proof constant. The rigorous Y is still the
exact residual of the final x̄ (degree K_s, so Y_b = 0 for |k| > 2K_s exactly as in 177).

## 1. Harmonic form

Write u(x,t) = Σ_k u_k(x) e^{ikΩt}, u_{−k} = conj(u_k), with u₀ = e₁ + v₀ the mean flow. Mod gradients:

  F_k(u) = ikΩ u_k − νΔu_k + Σ_{j∈ℤ} (u_j·∇)u_{k−j}.

Define the frozen-mean operator (the existing per-k preconditioner block B_k, 105 §1 / v98):

  L̂_k t := ikΩ t − νΔt + (u₀·∇)t + (t·∇)u₀,

and for j ≠ 0 the coupling N_j t := (u_j·∇)t + (t·∇)u_j. Then exactly

  F_k = L̂_k u_k + Σ_{j≠0, j≠k} (u_j·∇)u_{k−j}.            (1.1)

## 2. Lemma 1 (triangular structure, exact)

Fix k > K_c. Split the sum in (1.1) by the larger index magnitude M := max(|j|, |k−j|):

- **(↑) M < k.** Both factors are harmonics of lower order than k (core, or tail harmonics already computed).
- **(↓) M > k.** Since j + (k−j) = k > 0, the factor of index > k is paired with a factor of
  **negative** index −m (m ≥ 1): the term is N_{−m} u_{k+m}.
- **M = k** occurs only with the other index 0 (already in L̂_k). [R1]

Hence, exactly,

  F_k = L̂_k u_k + P_k^↑(u_{<k}) + Σ_{m≥1} N_{−m} u_{k+m},          (2.1)

where P_k^↑ is a quadratic polynomial in the harmonics of index < k only. **The only coupling to higher harmonics is
through the (↓) terms N_{−m}u_{k+m}.** They are linear in u_{k+m} with a given coefficient when m ≤ K_c, and bilinear in the tail when
m > K_c, in which case they are lagged in the sweep and the linearisation also differentiates the coefficient [R2]. For a tail index the dominant coefficients
are core harmonics (|u₁| = 3.52, |u₂| = .43, |u₃| = .31, …), so the downward coupling is dominated by m = 1. ∎

Consequence: setting the (↓) terms to zero and solving L̂_k u_k = −P_k^↑ for k = K_c+1, K_c+2, … is a
**forward substitution**. One block solve per harmonic, and only one block in memory at a time.

## 3. Lemma 2 (block Gauss–Seidel on the tail contracts)

Iterate: sweep k = K_c+1 → K_s with the (↓) terms taken from the previous sweep, and stop at K_s (u_k := 0 for
k > K_s). Linearise about the limit. Let β_m be any bound with

  ‖L̂_k⁻¹ N_{±m}‖ ≤ β_m   for all K_c < k ≤ K_s   (in a fixed per-harmonic norm ‖·‖).

[R3] The full linearised recurrence runs over all indices l (|e_{−p}| = |e_p|): |e^{n+1}_k| ≤ Σ_{l new} β_{k−l}|e^{n+1}_l| +
Σ_{l old} β_{k−l}|e^n_l|. With E := max θ^{−|k|}|e_k|, ρ = sup_k Σ_{old} β_{k−l}θ^{|l|−k} / (1 − sup_k Σ_{new} β_{k−l}θ^{|l|−k}). The terms
with l = −p, p > K_c, carry β_{k+p} ~ |u_{k+p}| and are small; the formula below is the **leading part** (|l| ≥ 0 ordinary
shifts only), not the bound. Leading-part version: |e^{n+1}_k| ≤ Σ_{m≥1} β_m |e^{n+1}_{k−m}| + Σ_{m≥1} β_m |e^n_{k+m}|, where e_k := 0
for k ≤ K_c (the core is held fixed within a sweep) and for k > K_s. For θ ∈ (0,1) put E^n := max_k θ^{−k}|e^n_k|.
Then

  E^{n+1} ≤ ρ(θ) E^n,   ρ(θ) := Σ_m β_m θ^m / (1 − Σ_m β_m θ^{−m}),   provided Σ_m β_m θ^{−m} < 1.   ∎

Proof: multiply by θ^{−k}. The (↑) sum is ≤ Σβ_mθ^{−m}E^{n+1}, the (↓) sum is ≤ Σβ_mθ^{m}E^n; rearrange. The bound is
uniform in K_s, so truncating the tail costs nothing in the contraction.

**Size (IND, model only).** If m = 1 dominates, a chain with symmetric coupling β has geometric solutions of
ratio θ_s with θ_s = β(1 + θ_s²). The measured θ_s ≈ 0.43 gives β ≈ 0.363, and then min_θ ρ ≈ 0.53 (at θ ≈ 0.7–0.8). Adding
β_m ≈ β|u_m|/|u₁| for m = 2, 3 (≈ .044, .032) raises this to **ρ ≈ 0.77** (θ ≈ 0.92) [R4]. That is ≈ 54 plain sweeps for 10⁶.
GMRES preconditioned by one sweep has worst-case rate ρ per iteration for a disc centred at 1 [R5], so it gives no guaranteed
speed-up: ≈ 25–55 iterations unless the spectrum clusters (unshown). Each iteration is cheap (stored-LU triangular solves).

Caveat: θ_s = 0.43 is read off a K = 8 orbit whose top harmonics are truncation-inflated (v99). The true β can
only be smaller or similar. The first production sweep measures it directly as the ratio |δu_k| / |δu_{k−1}|.

## 4. Per-k domains [R6: radii below UNSUPPORTED]

In the coupled Newton every harmonic shares the mesh, because the blocks are coupled. Slaved solves are
separate, so harmonic k can be solved on its own radial domain r ≤ r_k. By v99's confinement table (uniform-stream
decay, 10⁻⁸ drop): r_k − 1 ≈ 41 (k = 9), 24 (k = 12), 15 (k = 16), 9 (k = 22). [R6] These are decay lengths from a fixed source.
The actual source P_k^↑ extends as far as the lower harmonics do, so only v99's conclusion r ≤ 62 for all tail k is supported. Tighter radii
need the extent of P_k^↑ measured on the orbit. The memory figures in this section are provisional. The cut adds a residual
supported where |u_k| ≤ 10⁻⁸|u_k|_max. It is **measured, not assumed**: it appears in the exact Y of the final x̄,
like everything else. So:

- block memory falls from ≈ 2.25 GB (r ≤ 62 inner zone, full mesh) toward ≈ 0.1–0.3 GB for k ≥ 16;
- storing all tail LU factors needs ≈ 8–12 GB in total (or disk), against ≈ 30 GB for k = 9–22 on the common mesh.

## 5. Core ↔ tail outer loop

The core equations (k ≤ K_c) see the tail only through (↓) terms N_{−m}u_{k+m} with k+m > K_c. They feed:

- **k = 0, 1** (where ‖core⁻¹‖ ≈ 70 because of the amplitude mode, 182/B3) only through m ≥ K_c, i.e. with
  coefficient |u_{K_c}| ≈ 2e-3. The loop gain there is ≈ 70 · β · (|u_8|/|u₁|) ≈ 0.01.
- **k = K_c** through m = 1, with gain ≈ β² / (1 − β·…) ≈ 0.15–0.3 (IND), because the k = 8 core block is a
  well-conditioned high harmonic, not the amplitude mode.

[R8] Ω is a core unknown and L̂_k depends on it. The loop must carry ∂t_k/∂Ω ≈ L̂_k⁻¹(ik δΩ t_k), of size ≈ δΩ|t_k|/Ω (small). The
k = 1 gain above mixes normalisations; it is an order-of-magnitude estimate (IND).

Outer iteration: core Newton step (tail frozen) → tail GMRES solve (core frozen) → repeat. This converges
linearly at ≈ 0.3 (IND), so ≈ 15 outer passes reach 10⁻⁸ relative. Each pass costs one K_c = 8 Newton step,
which is cheap compared with today's K = 22 step. An optional upgrade to full Newton: add the tail's Schur complement onto
the k = K_c block, i.e. the one block that is strongly coupled.

## 6. Budget

| | coupled Newton, K = 22 (v99) | slaved: K_c = 8 core + tail 9–22 |
|---|---|---|
| peak memory | ≈ 52 GB (tight in 66) | core ≈ 18 GB + tail factors ≈ 8–12 GB (disk-able) |
| Newton system size | 22 blocks, all on the common mesh | 8 blocks; tail = triangular solves |
| proof constants | — | **unchanged** (x̄ is an input; Y measured exactly) |
| new risk | — | outer-loop rate (IND 0.3), β (IND 0.36), GS rate ρ ≈ 0.77 (IND) |
| **certification (certinv / C)** | coupled band | **unchanged: still inverts the coupled DF(x̄) over the band** [R7] |

[R7] Peak pipeline memory = max(orbit, certification). 382 lowers only the orbit stage. Using the triangular solve as A is not
viable, because Z₀ would hold the dropped downward coupling ≈ ρ ≫ the 0.34 budget. Whether 382 matters therefore depends on which stage is
binding; establish that first.

## 7. What is proved, what is not

- PROVED: Lemma 1 (exact identity); Lemma 2 (contraction inequality, given the β_m); the NK proof is
  independent of how x̄ is computed.
- IND: β ≈ 0.36, ρ ≈ 0.53–0.6, outer gain ≈ 0.3, per-k radii (from v99's uniform-stream rates).
- NOT NEEDED: a rigorous bound on β. Contraction is a property of the computation, not of the proof. If it
  fails, it shows up as non-convergence, never as a wrong certificate.
- OPEN (follow-on, would cut K_s itself): make the tail cheaper in **Y** rather than only cheaper to compute. Give
  the Y-norm a high-k discount justified by L_A's resolvent gain (1+|k|)/(|k|Ω) ≈ 1/Ω (v99). This would touch 364's
  budget and needs a referee pass.
