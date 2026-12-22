# 892 — Pointwise time-tail lemma: k₀ ≈ 11 at Re 50 (was 51), and exponential decoupling in k

Replaces Lemma T (04) and Lemma K (446) for x̄ with finitely many harmonics. Status: **proof below, not yet refereed; the numbers are floating point.**

## Setting
L u = ∂_t u + P(U·∇u + u·∇U) − νΔu on 𝒟 × 𝕋, u = 0 on ∂B, div u = 0. U = x̄ has harmonics |l| ≤ K (here K = 10). Tail = harmonics |k| ≥ k₀ with **2k₀ > K**.
Then U cannot map k ≤ −k₀ to k ≥ k₀, so the tail block splits into its positive- and negative-frequency halves, which are complex conjugates. Work on the positive half, u complex.

For ρ > 0 conjugate by D = ρ^k. This replaces U(x,t) by Z = Σ U_l ρ^l e^{ilΩt} = A + iB with A, B real and divergence-free. Write S and W for the symmetric and antisymmetric parts of the gradient.

## Lemma P
Let λ > 0 be **constant**, and define with sup over t
- Ū(x) = sup |A − λB|,
- V(x) = sup ( ‖λS_A + S_B‖ + ‖W_A − λW_B‖ ).

Let α: 𝒟 → (0,1] be any measurable function, and let μ be minus the bottom of the spectrum of the scalar operator

  𝓗 = −div( (1−α) λν ∇ · ) − V − Ū²/(4αλν)   (Dirichlet on ∂B).

If γ := k₀Ω − μ > 0, then for every tail u: ‖u‖ ≤ (√(1+λ²)/γ) ‖D L D⁻¹ u‖ in L². The same holds for any truncation k₀ ≤ k < N.

## Proof
Pair D L D⁻¹u with (λ + i)u and take real parts. The multiplier is a constant, so (λ+i)u is divergence-free, vanishes on ∂B, and the pressure drops out.
1. ∂_t: Re⟨ikΩu, (λ+i)u⟩ = kΩ|u_k|² ≥ k₀Ω‖u‖².
2. Viscosity: λν‖∇u‖².
3. Advection: ⟨A·∇u,u⟩ and ⟨B·∇u,u⟩ are purely imaginary (div-free, no-slip). What is left is Re(−i⟨(A−λB)·∇u, u⟩) ≥ −∫ Ū p q, with p(x) = ‖∇u(x,·)‖_{L²_t}, q(x) = ‖u(x,·)‖_{L²_t}.
4. Stretching: ⟨S u,u⟩ is real and ⟨W u,u⟩ imaginary, for S and W real. What is left is ⟨(λS_A+S_B)u,u⟩ + Re(−i⟨(W_A−λW_B)u,u⟩) ≥ −∫V q².
5. Young: Ūpq ≤ αλνp² + Ū²q²/(4αλν). Then p ≥ |∇q| (Cauchy–Schwarz in t).

Hence Re⟨DLD⁻¹u,(λ+i)u⟩ ≥ k₀Ω‖q‖² + ⟨𝓗q,q⟩ ≥ γ‖u‖², and the left side is ≤ √(1+λ²)‖DLD⁻¹u‖‖u‖. ∎

(Steps 3–4 checked on random div-free fields: identity.py, agreement to 7 digits.)

Why it beats Lemma T:
- |U| and the strain are used at the same point x, not as separate global sups. Near the wall the strain is large but U is small.
- At ρ = 1 the strain cancels completely from the i-part; only |ω|/2 survives.
- No-slip enters through 𝓗, so no cut-off is needed. A cut-off would have broken the pressure cancellation.

## Values at Re 50 (R48M176 orbit, ct.py)
| ρ | best λ tried | tail starts above k₀ = μ/Ω |
|---|---|---|
| 1 | 3.5–4 | **11.0** |
| 1.3 | 3.5 | 11.05 |
| 2 | 4 | 11.2 |
| 1/2 | 4 | 13.1 |
| 3 | 4 | 41 (fails, far wake) |

- Old Lemma T with global sups: 51.
- Radial grid 140 → 280: 11.01 → 11.01. Finer θ grid (240 bins): timed out, owed.
- A less sharp first version, on a separate script and grid (eig.py), gave 12.9.

## Consequence: exponential decoupling
At k₀ = 14 the lemma holds for both ρ = 2 and ρ = 1/2, so ‖P_j L_tail⁻¹ P_k‖ ≤ C 2^{−|j−k|}, uniformly in the truncation N.
Eliminate the tail exactly (Schur complement onto k < k₀). The error from cutting the tail at N instead of ∞ is then O(C′ 4^{−(N−k₀)}).
- So the finite problem needs k < N with **N in the low twenties**: N = 20 gives 4^{−6} = 2.4e-4 before constants. C′ is not computed. At ρ = 1/2 the gap is thin (γ ≈ 0.36, so √(1+λ²)/γ ≈ 11), so C′ may force N up by a few.
- This does not contradict 530. Its ε_t(K) measures a tail treated as a small perturbation of C(I + K). Here the tail is inverted, not neglected.

## Owed
1. **r > 48.** The operator 𝓗 was computed on r ≤ 48 with a free outer end. Beyond it one needs V + Ū²/(4λν) < k₀Ω pointwise from the exterior part of x̄. The far-field floor at r = 48 is 4.5–6.5, against k₀ = 14, so there is room, but it is not proved.
2. Rigour of μ: interval sups of the fields (465 method, including between time samples) and a verified lower bound for 𝓗, e.g. a positive supersolution.
3. The constant C′ (needs the H¹ version of the decay bound and the L_ct, L_tc norms), then N.
4. The L² → X conversion for the norm finally chosen (891 §2).
5. An independent referee pass on the lemma.

## Effect on the plan
Route A of 891 is alive: harmonic core N ≈ 20–25, about 0.9 GB of preconditioner per harmonic, so ≈ 20 GB. It does not fit this 8 GB box.
