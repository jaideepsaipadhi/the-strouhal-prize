# 25 — Wall layer numerics (02 v5 List I #3): Γ_slip, c_P, drift-in-layer threshold

Fixed values: α = ¾, ν = 2/65, Ω = 0.42 (worst case), ℓ_k = √(ν/(|k|Ω)) = 1/|κ₀|.
Inputs: B_¾ = 8.8188 (C-R, g3_bessel_cert), C_R,¾ = 61.10, C_H,¾ = 12.28, E_¾ = 5.66 (20 §2 / §4.4, PROVED formulas).
Scratch scripts: /tmp/claude-0/wl/c1.py and h.py (float, < 30 s each). Nothing here is C-R.

## 0. Verdict

| item | result | label |
|---|---|---|
| (b) c_P (Poisson-extension Hölder constant, exterior of the disc) | **c_P ≤ (1 + (c₁/α)^{8/5})^{5/8} = 3.27**, with c₁ = 2.209 | PROVED form; c₁ INDICATIVE (1-D quadrature, arb-cheap) |
| (a) Γ_slip, the C^{1,α} trace constant | **Γ_slip is not a constant.** In the norms 21 §3.5 uses it scales like ℓ_k^{−α}: Γ_slip(k) ≳ 1.32e4·(\|k\|Ω/ν)^{3/8} (leading term of the route) | PROVED scaling; the prefactor is INDICATIVE (h_α float) |
| (c) q_k < 1 | with (a): G < 4.9e-6 (k ≥ 1) and G < 3.7e-5 (k ≥ 26). **Fails** for any physical G ~ 1–10 at every k below ~3e8 | follows from (a) |
| (c′) q_k with Γ_slip = 0 (the ideal layer) | G < kΩ/2.451: **0.171 (k ≥ 1)** and **4.46 (k ≥ 26)** | PROVED arithmetic |

**Consequence.** The drift-in-layer Neumann series in 21 §3.5, closed through the C_R,α/Hölder loop, does not close at any usable k. It must be re-routed (§4). Enlarging the certified core does not fix this: the core stops at K_GP ≈ 150–600, and even Γ_slip = 0 needs G < 0.17 to cover k = 1.

## 1. (b) c_P [PROVED form]

Let f ∈ C^α(S¹) in the chord metric, and let u be its bounded harmonic extension to r ≥ 1 (the exterior Poisson integral; this is the k = 0 Stokes layer of 20 §4.4, and the n = 0 mode is the constant).

- **Angular step.** u(re^{i(θ+φ)}) − u(re^{iθ}) = ∫P_r(t)[f(e^{i(t+θ+φ)}) − f(e^{i(t+θ)})]dt. Since P_r ≥ 0 and ∫P_r = 1, this is ≤ [f]_α|e^{iφ}−1|^α ≤ [f]_α·(r|e^{iφ}−1|)^α. Constant 1.
- **Radial step.** |∂_r u(r,·)| ≤ [f]_α∫|∂_rP_r(t)||e^{it}−1|^α dt (because ∫∂_rP_r = 0) =: [f]_α c₁(r)(r−1)^{α−1}. Hence |u(r₂) − u(r₁)| ≤ (c₁/α)(r₂−r₁)^α by concavity, with c₁ := sup_r c₁(r).
- **Path.** For z = r₁e^{iθ₁} and w = r₂e^{iθ₂} with r₁ ≤ r₂, go z → r₁e^{iθ₂} → w. The two legs are a = r₁|e^{iφ}−1| and b = r₂ − r₁. Then |z−w|² = b² + (r₂/r₁)a² ≥ a² + b², and Hölder with exponents (2/α, 2/(2−α)) gives
  **[u]_α ≤ (1 + (c₁/α)^{2/(2−α)})^{(2−α)/2}[f]_α.**
- **Value of c₁.** In the half-plane limit, c₁ = ∫|s²−1||s|^α/(π(1+s²)²)ds = **2.2087**. The float sup of c₁(r) over the exterior, for r − 1 ∈ [1e-4, 316], is 2.034. It stays below the half-plane limit, which it approaches as r → 1 (INDICATIVE). With c₁ = 2.209, **c_P = 3.27** at α = ¾.
- Kelvin inversion z ↦ 1/z̄ is a Euclidean contraction on r ≥ 1, so the interior-disc constant would also be admissible. It is not needed.
- **Put into 20 §4.4:** the ω₀ wall-strip Hölder bound is ≤ 2c_P(C_H,α[∂_θβ]_α + [β]_α) = **6.54·(12.28[∂_θβ]_α + [β]_α)**. The "~2e3·c_P" of 20 becomes ≈ **6.5e3 × (trace Hölder input)**, and it is still binding.

## 2. (a) Γ_slip [PROVED scaling, INDICATIVE prefactor]

**The route in 21 §3.5.**
- ω_L gives F = Uω_L with sup|F| ≤ 0.780·ℓ_k·G·S_L.
- F gives ω_d = −(λ−νΔ)⁻¹∇·F.
- ω_d gives the slip β^d = −(∂_r+|n|)ψ̂_d(1).
- β^d gives S_L′ = Σ|R_n||β^d_n|.

**Step-by-step bounds.**
1. **Wiener step** (16 §5.2 and 21 §3.4): S_L′ ≤ (|κ₀|+2)(|β̂₀|+B_α[β^d]_α) + 2B_α[∂_θβ^d]_α.
2. **Trace step.** |n|ψ̂_n is the Hilbert transform of ∂_θψ = u_r on r = 1, so [∂_θβ]_α ≤ (1 + C_H,α)[∇u_d|_{r=1}]_α + (lower-order curvature and product terms, dropped below).
3. **Whole-plane CZ step** (15 H4; no E_α, since ω_d is already whole-plane): [∇u_d]_α ≤ C_R,α·max([ω_d]_α, 2 sup|ω_d|).
4. **Resolvent Hölder step.** Rescale x = ℓ_k y. Then [ω_d]_α ≤ h_α·ℓ_k^{−α}·(ℓ_k/ν)·sup|F|, with h_α := sup_d d^{−α}∫|∇g₁(z) − ∇g₁(z+d)|dz, where g₁ = K₀(e^{iπ/4}|z|)/2π. The float value is **h_¾ ≈ 2.9**, peaking at d ≈ 0.2 (INDICATIVE). Compare sup|ω_d| ≤ π(ℓ_k/ν)sup|F| (21, PROVED). For every k ≥ 1 the Hölder term dominates, because 2.9·ℓ^{−¾} ≥ 7.7 > 2π.

**Result.** Normalised as in q_k, that is S_L′ ≤ Γ_slip·(2.451G/(|k|Ω))·S_L, so Γ_slip = (S_L′/S_L)/(sup|ω_d|/S_L). The leading term is

  **Γ_slip(k) ≈ [2B_α(1+C_H,α)C_R,α h_α/π]·ℓ_k^{−α} = 1.32e4·(|k|Ω/ν)^{3/8}.**

| k | 1 | 13 | 26 | 100 | 600 |
|---|---|---|---|---|---|
| Γ_slip | 3.5e4 | 9.2e4 | 1.19e5 | 1.98e5 | 3.9e5 |

This is a lower bound on what this route delivers (only the leading term is kept), not an upper bound on the true operator norm. 21 §3.5 treats Γ_slip as k-uniform; **that is wrong.** Its "Hölder of the trace" costs ℓ_k^{−α}, because ω_d lives on the layer scale ℓ_k.

**C^{1,α} trace constant for 20 §3.2** (free part, data extended by E). Combining the trace, CZ and E steps: [∂_θβ]_α ≤ (1+C_H,α)C_R,α·E_α·max([ω_f]_α, 2 sup) + l.o.t. = **4.6e3·max(·)**. This is the k-independent constant 20 §3.2 asked for, at the leading term. Feeding it through 20's layer factor (≈ 8e2) gives an interior wall block of ~**3.7e6 × (Hölder input)**. That makes the wall layer the binding block by orders of magnitude. List II #3 must see this.

## 3. (c) Thresholds on G (Ω = 0.42) [arithmetic PROVED given §2]

q_k < 1 ⇔ G < |k|Ω / (2.451(1 + Γ_slip(k))).

| | with Γ_slip(k) of §2 | Γ_slip = 0 |
|---|---|---|
| all k ≥ 1 (binding k = 1) | G < 4.9e-6 | G < 0.171 |
| all k ≥ 26 (binding k = 26) | G < 3.7e-5 | G < 4.46 |
| smallest k that works, G = 1 / 2.2 / 10 | ≈ 3.2e8 / 1.1e9 / 1.3e10 | 6 / 13 / 59 |

- The binding k is the smallest one, since q_k decays like k^{−5/8} (or k^{−1} when Γ = 0).
- **Physical G.** The wall shear |∂_rU| at Re 65 is O(1–10); 13 §7 quotes G = 2.2 as INDICATIVE, and G is List II #8. So as the route stands, the condition holds at **no** usable k. Even with an ideal Γ = 0 it holds only for k ≳ 13 (G = 2.2) or k ≳ 59 (G = 10). Never at k = 1.

## 4. Implication for the certified core and what to do [PROPOSAL, not proved]

1. **The core cannot absorb this.** q_k < 1 is required wherever the layer parametrix is used, and the parametrix is used at every |k| ≥ 1 in the interior. The certified core is k-truncated (|k| < K_GP) but still uses A_int with this layer. So the wall drift is a Z₀^wall entry at all k, of size q_k. That is ≥ 1 in the present norms.
2. **Remove the Hölder loop.** Measure the drift directly in the Wiener layer class. Near r = 1, U ≈ (r−1)·τ(θ)e_θ + O((r−1)²), with τ the wall shear. Then Uω_L maps mode n to modes n+m through τ̂_m. This gives S_L′ ≲ 2.451‖τ‖_A/(|k|Ω)·(1+O(ℓ_k))·S_L, with no CZ, Bernstein or ℓ^{−α} factors, where ‖τ‖_A is the Wiener norm of the wall shear (x̄-data, replacing G). Then q_k ≈ 2.451‖τ‖_A/(|k|Ω), which is the Γ = 0 column with G → ‖τ‖_A.
3. **Put the drift in the model.** Even the Γ = 0 threshold fails at k = 1..12 for G ≈ 2.2. So low k needs the shear built into the layer model (λ + τ(r−1)∂_θ − νΔ, an Airy-type layer), or those k must be handled by a non-parametrix core inverse (the certified finite-dimensional block with the wall resolved) rather than by A_int.
4. **Recommendation.** Adopt 2 for k ≥ k_w and 3 (a resolved core) for k < k_w, with k_w ≈ ⌈2.451‖τ‖_A/(0.5Ω)⌉ for q ≤ ½. That is k_w ≈ 26 at ‖τ‖_A ≈ 2.2, so the existing k₀ = 26 is consistent only if ‖τ‖_A ≲ 2.2. The x̄ sup is decisive.

## 5. Adversarial self-referee
- **R1 "Is Γ_slip(k) an artefact of a bad route?"** Partly, yes. The ℓ^{−α} is real for Hölder norms of a layer-scale field. The 1.3e4 prefactor is a product of worst-case constants (B, C_H, C_R), not the true norm. §4.2 is the fix. The verdict "21 §3.5 as posed does not close" SURVIVES.
- **R2 "Leading term only."** The dropped terms (curvature/product terms and the (|κ₀|+2)B_α[β]_α row) are nonnegative additions in an upper-bound chain. Dropping them makes the threshold *more* optimistic, so the negative conclusion is safe.
- **R3 "h_α float."** It comes from a polar-grid quadrature and was not certified. An error of ×2 changes no conclusion (thresholds are 4–5 orders off).
- **R4 "c₁ sup."** The exterior float max (2.034) is below the half-plane value. The half-plane value is used, but that it is the true sup is INDICATIVE. It needs a monotonicity or arb sweep of c₁(r) (cheap, 1-D).
- **R5 "Chord vs arc Hölder on S¹."** B_α (16) uses the arc metric, whose seminorm is ≤ the chord seminorm. c_P here uses chord. The composition is consistent in the direction used.
- **R6 "Ω = 0.42 worst case."** All thresholds scale like Ω^{1−α/2} or Ω. At Ω = 0.436 they are ~2–4 % larger. No conclusion changes.

## 6. Proposed ledger lines (for 02; not edited here)
- I#3(b) c_P = 3.27 (α = ¾), PROVED form, c₁ INDICATIVE → arb 1-D sweep.
- I#3(a) Γ_slip is k-dependent, ~1.3e4(|k|Ω/ν)^{3/8}. Trace constant (free part) ≈ 4.6e3. The wall block is ~3.7e6 × the Hölder input. **The 21 §3.5 drift route does not close.**
- New item: re-route the wall drift, using the Wiener-norm shear coupling (§4.2) plus a resolved low-k core. New x̄ datum: ‖τ‖_A (the Wiener norm of the wall shear), which replaces G.
