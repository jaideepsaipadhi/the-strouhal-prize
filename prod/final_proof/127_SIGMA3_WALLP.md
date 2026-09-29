# 127 — σ₃ under transparency (E³ = 0) and the wall/edge-vorticity pressure π on the gluing ring

2026-09-28, round v22/v23. Inputs: ROUND_V22_CONTEXT; 116 (Thm 116-1, Lemma 116-M, 116-B); 117 (Lemma 117-T, Cor. 117-T′, 117-R); 119 (Lemma 119-S, Thm 119-U, hk_bound); REFEREE "113–122" (items (5)/(6)).

New scripts (all float):
- `scripts/s3w_sigma.py` → `s3w_sigma.log` (< 2 s). Z₂ cost of A₃ along four bounding routes, θ-optimised, with scenarios for the exterior/core Lipschitz ratio Λ and residual ratio η.
- `scripts/s3w_orbit.py` → `s3w_orbit.log/.json` (≈ 30 s). Wall and edge vorticity traces of the real Re = 65 orbit `dnsval/pol_k16.npz` (|R| = 4.8e-11, size 16,10,48,16, R = 100). Exact Neumann-annulus π on test rings, and a check of Lemma 127-P.
- `scripts/s3w_wallp.py` → `s3w_wallp.log` (< 5 s). Operator bound Π_S(k) from Lemmas 127-P and 127-T with 119's ρ₀ and ρ₁. It imports the definitions of `hk_bound.py` by text-exec; that file is unchanged, and its output still diffs clean against `hk_bound.log`.

**No other file edited; 02 not edited.** Labels: PROVED / PROVED form (proved modulo stated hypotheses, e.g. 117's T1–T3) / IND (float, proxy inputs) / OPEN.

## 0. Verdict

1. **σ₃ exactly [PROVED].** Under T1–T3, with Π_c = XY = 0 and D = 0 mod Z₁, the matrix S₃ = I − E + E² = [[I, −X], [−Y, I + YX]] is the **unique** inverse of I + E, because E is nilpotent. So:
   - **no reordering can change it.** Symmetric forms such as (I−E)A(I−E) or A(I−E)² are not exact inverses; they reintroduce ζ > 0 (for example (I+E)(I−E)² = I − E − E² + E³ ≠ I);
   - in 116's θ-norm, σ₃ = min_θ max(1 + x/θ, θy + 1 + r), with r = ‖YX‖.
2. **Lemma 127-Y [PROVED form]: YX is not P₀.** YXe = [L,χ₁]^ψR + π_R∇χ₁ on S₁. Here R := X̂g − C^T g is the **inner-edge reflection** of the exterior solver at ρ₀: a homogeneous exterior field, driven only by the mismatch of the whole-plane field at r = ρ₀. Its potential m-mode decays like (ρ₀/r)^{m+1}. So
   - r ≲ y·ρ_R′·(ρ₀/ρ_c′)² = 3.5e-5 at (20, 10⁴), in place of P₀ = 47.9 [IND];
   - **σ₃ drops from 1 + √P₀ + P₀ to 1 + √P₀**: 49.9 → 7.9 at k = 1, and 3.9 → 2.5 at k = 16;
   - in 116's convention (τ = 1/σ₃²) that is ×40 at k = 1.
3. **Lemma 127-A [PROVED form]: do not bound A₃ as ‖A‖σ₃.** Z₂ needs ‖A₃‖_{Ŷ_θ→X}, and the X-output is **not** θ-weighted. Moreover A_eY = −𝒟₁C (117-T step 3). This gives the exact identity A₃(c, e) = C^T(c − Xe) + A_e e, and A₃ = DF(x̄)⁻¹ = C^T (the transparent whole-domain inverse). Two usable bounds follow:
   - **(R2)** ‖A₃‖_θ ≤ (‖A_c‖ + ‖X̂‖y)(1 + x/θ) + ‖A_e‖/θ. This has no P₀ term, but x/θ remains.
   - **(R3)** ‖A₃‖_θ ≤ ‖A_c‖ + ‖X̂‖y + ‖X̂‖(1 + ρ_R′)/θ. This has **no x and no P₀**. The cost is **(1 + y)²**, which is independent of the vortical b_loc ≈ 64 that blocks k = 1.

   Uniform loss factor versus the plain first-order A (IND, `s3w_sigma.log`, Λ = η = 1):

   | route | k = 1 | k = 16 |
   |---|---|---|
   | 116 (R0) | 3.0e-4 | 6.6e-2 |
   | R3 | **0.29** | **0.29** |
   | R3 with moment bordering M = 2 | 0.43 | 0.43 |

   R3 needs one new certified number, ρ_R′ (REQUIREMENT R′). It is the exterior-side dual of 117-R.
4. **Rerouting multipoles (116-B) is nearly worthless for Z₂ on route R3**, because the cost there is (1 + y)², between 1.74² and 1.04². Its only remaining value is making 𝒟₁C decay faster in the exterior weight (§1.4). **Recommendation: drop 116-B and its REQUIREMENT B unless the exterior weight forces it.**
5. **Wall-vorticity pressure π on the ring [PROVED].** Lemma 127-P (ring decay) and Lemma 127-T (trace) together give
   - Π_wall ≤ νγ‖ω(1,·)‖_{L²(dθ)}/ρ_c′;
   - Π_edge ≤ νγ(ρ_c/R_D)(R_D − 1)^{−1/2}‖·‖, for R_D ≥ √2ρ_c;
   - ‖ω(1,·)‖²_{L²(dθ)} ≤ 2‖∇u‖‖Δu‖ + ‖∇u‖².

   **Only the L² trace is needed.** The geometric factor ρ^{−2|m|} absorbs the √m loss that blocked 119. Numbers (IND, proxy ρ₀/ρ₁, c_A = 5.26): **Π_S ≤ 1.5e-2 (k = 120) → 1.4e-3 (k = 10⁴)**, against 119's crude π-piece of 50 → 12. That is ×3e3–8e3.
6. **Real orbit [IND, float].**
   - The wall-vorticity L² traces are 10.7 / 0.28 / 8.6e-3 / 8e-6 (k = 0 / 1 / 2 / 4), and fall to 3e-12 at k = 16.
   - Lemma 127-P's bound against the exact annulus π at ring (40, 100): k = 1 gives 2.2e-4 vs 1.74e-4, and k = 16 gives 2.6e-15 vs 2.4e-15. The bound is tight.
   - Extrapolated to ρ_c′ = 2885, the orbit's own wall π on S₁ is ≤ 3.3e-6·(k = 1 trace) ≈ 1e-6.

## 1. σ₃ and A₃

### 1.1 Exact σ₃ [PROVED]
Under 117-T′ (T1–T3, D_c = D_e = 0 mod Z₁), E = [[0, X], [Y, 0]], E² = diag(XY, YX) = diag(0, YX) and E³ = 0.
- (I + E)⁻¹ = I − E + E² is unique. So every exact parametrix is AS₃, whatever the ordering: multiplicative Schwarz core-first or exterior-first, or any symmetric variant.
- Inexact variants have (I+E)·S′ = I + (words of length ≥ 2). For example (I−E)A(I−E) corresponds to S′ = (I−E)² and gives the residual −E² = −diag(0, YX). This is small **only if** YX is small, and then S₃ is no worse. So ordering is not a lever.
- **θ-norm value.** ‖S₃‖_θ = max(1 + x/θ, θy + ‖I + YX‖) ≤ max(1 + x/θ, θy + 1 + r). At the optimal θ, θ = (−r + √(r² + 4xy))/(2y), so σ₃ = 1 + x/θ. This is 1 + √P₀ at r = 0 and ≈ 1 + √P₀ + P₀ at r = P₀ (116's value).

### 1.2 Lemma 127-Y (YX is an inner-edge reflection) [PROVED form]
**Conventions (105/117).**
- A(c, e) = 𝒞₁Cc + 𝒟₂X̂e, with 𝒞₁ the χ₁ stream cut and 𝒟₂ the (1 − χ₂) stream cut.
- E_{e→c}e = L𝒟₂û + ∇𝒫₂ − e, with û = X̂e, and supp e ⊂ {χ₂ = 0}.
- C^T is the transparent (whole-domain, wall-BC) inverse.

**Claim.** Put R := û − C^Te, the homogeneous L_w-field on r > ρ₀ with trace mismatch at ρ₀. Then YXe = −(L_w𝒟₁R + ∇𝒫₁^R), which is supported on S₁.

*Proof.*
1. 𝒟₂û is a whole-domain field with L𝒟₂û + ∇𝒫₂ = Xe + e. By T2/T3, C^T(Xe) = 𝒟₂û − C^Te = (1−χ₂)R − χ₂C^Te.
2. Since χ₂ = 0 on supp(1−χ₁), we get 𝒟₁C(Xe) = (1−χ₁)R.
3. 117 step 2 then gives Y(Xe) = −(L_w𝒟₁R + ∇𝒫^R). R is homogeneous on r > ρ₀, so this is the S₁ commutator of R. ∎

**Size [IND].**
- The m-th potential mode of R at S₁ is (ρ₀/ρ_c′)^{m+1} times its trace at ρ₀. So ‖YX‖ ≤ y′·ρ_R′·(ρ₀/ρ_c′)², where ρ_R′ := ‖e ↦ R|_{ρ₀}‖ is O(1).
- The vortical part of R travels upstream from ρ₀ only against the Oseen drift, e^{−(ρ_c′−ρ₀)/ν}, which is nil. It travels downstream along the wake as the wake of a ρ₀-circle, which is the same order as the potential part.
- `s3w_sigma.log`: σ₃ (R0, 127-Y) = 7.94 / 4.33 / 3.28 / 2.47 at k = 1 / 2 / 4 / 16, against 49.9 / 12.9 / 7.0 / 3.9.
- If the exterior BC at ρ₀ were the exact core DtN (the inward transparency dual of T2), then R ≡ 0, YX ≡ 0, E² = 0 and S₂ = I − E. Like T2, it is not computable.

### 1.3 Lemma 127-A (bound A₃ directly) [PROVED form]
**(i) Identity.** A₃(c, e) = AS₃(c, e) = 𝒞₁C(c − Xe) + 𝒟₂X̂(−Yc + e + YXe).
- By 117-T step 3, X̂Yg = −𝒟₁Cg for core data g.
- So 𝒟₂X̂(−Yc) = 𝒟₁Cc and 𝒟₂X̂(YXe) = −𝒟₁CXe. (Both fields live on r ≥ ρ_c′, where 𝒟₂ = id.)
- Since 𝒞₁ + 𝒟₁ = C^T on core data, **A₃(c, e) = C^T(c − Xe) + A_e e**.

**(ii) Route R2.** Using ‖C^Tg‖ ≤ ‖A_c g‖ + ‖𝒟₁Cg‖ ≤ (‖A_c‖ + ‖X̂‖y)‖g‖, the norm on Ŷ_θ (max(‖c‖, θ‖e‖)) satisfies

  ‖A₃‖_θ ≤ (‖A_c‖ + ‖X̂‖y)(1 + x/θ) + ‖A_e‖/θ.

**(iii) Route R3.** A₃ is DF⁻¹ = C^T (mod Z₁). Its e-column is C^Te = û − R. Hence

  ‖A₃‖_θ ≤ ‖A_c‖ + ‖X̂‖y + ‖X̂‖(1 + ρ_R′)/θ.

The large vortical gluing x = ‖X‖ (b_loc + cw_loc ≈ 64 at k = 1) **drops out completely**.

**NK bookkeeping.** In the θ-norm, L_θ = max(L_c, θL_e) and Y_θ = max(F_c, θF_e). So θ cannot be sent to ∞ for free. `s3w_sigma.py` scans θ with Λ = L_e/L_c and η = F_e/F_c, and reports the loss relative to the first-order A at the same (Λ, η).

| scenario (Λ, η) | route | k = 1 | k = 2 | k = 4 | k = 16 |
|---|---|---|---|---|---|
| (1, 1) | R0 = 116 majorant | 3.0e-4 | 4.7e-3 | 1.7e-2 | 6.6e-2 |
| (1, 1) | R2 | 3.0e-4 | 4.9e-3 | 1.8e-2 | 6.6e-2 |
| (1, 1) | **R3** (ρ_R′ = 1) | **0.29** | 0.29 | 0.29 | 0.29 |
| (1, 1) | R3 + bordering M = 2 | 0.43 | 0.43 | 0.43 | 0.43 |
| (1, 1e-3) | R2 | 5.1e-3 | 2.1e-2 | 4.4e-2 | 9.5e-2 |
| (0.01, 1e-3) | R2 | 0.12 | – | – | 0.32 |

- R2 helps only when the exterior Lipschitz and residual ratios are small (θ* ~ 1/max(Λ, η)).
- R3 is uniform in k and P₀. **It is the structural reduction asked for.** Its price is REQUIREMENT R′.

### 1.4 Multipoles and the continuation norm
Every route above uses y in the form ‖𝒟₁C‖ ≤ ‖X̂‖y. The direct quantity is y′ := ‖𝒟₁C‖_{Y_c→X}: the exterior-weight norm of the transparent continuation of the core solution.
- Its m-th potential mode decays like r^{−m−1}. The m = 0 (net force) Oseen part decays like r^{−1}, and like x^{−1/2} in the wake.
- y′ is finite iff 83's weight W tolerates those rates. W is built for the Oseen tail of x̄ itself, so it does.
- Bordering (116-B, m ≥ 1) lowers y′ only through the m ≥ 1 modes. It **does not touch the m = 0 Stokeslet**, which dominates y′ at large r.
- **Net: moment rerouting no longer buys anything essential.**

## 2. The boundary-vorticity pressure π on S₁

### 2.1 Lemma 127-P (ring decay) [PROVED]
**Setting.** π is harmonic on the annulus 1 < r < R_D, with ∂_rπ = ν∂_θω at r = 1 and ∂_rπ = νR_D⁻¹∂_θω at r = R_D (119-S). Write π = Σ_{m≠0}(a_m r^{|m|} + b_m r^{−|m|})e^{imθ}.

**Claim.** On S₁ = [ρ_c′, ρ_c]:
- wall part: ‖∇π_wall‖_{L²(S₁)} ≤ νγ_w ρ_c′⁻¹ ‖ω(1,·)‖_{L²(dθ)};
- edge part: ‖∇π_edge‖_{L²(S₁)} ≤ νγ_e (ρ_c/R_D) ‖ω(R_D,·)‖_{L²(dθ)}, if 2(ρ_c/R_D)² ≤ 1.

The constants are γ_w = (1 − R_D^{−2})⁻¹(1 + (ρ_cρ_c′/R_D²)²)^{1/2} and γ_e = (1 − R_D^{−2})⁻¹(1 + (ρ_c′R_D)^{−2}·R_D²)^{1/2}. The second factor is the b-part induced by edge data, whose relative size is (R_D/ρ_c′)^{…}R_D^{−2μ} ≤ R_D^{−1}. Both factors are ≤ 1.01 at these radii (S5).

*Proof.*
1. Per mode, ∫_{S₁}|∇(a r^μ + b r^{−μ})|² = 2πμ(|a|²(ρ_c^{2μ} − ρ_c′^{2μ}) + |b|²(ρ_c′^{−2μ} − ρ_c^{−2μ})). The cross terms cancel pointwise (119-N step 3).
2. **Wall data only.** The 2×2 Neumann solve gives b = −νω̂_m(1)·i·sgn(m)/(1 − R_D^{−2μ}) and a = bR_D^{−2μ}. So the mode energy is ≤ 2πμν²|ω̂_m|²γ²ρ_c′^{−2μ}.
3. Now μρ_c′^{−2μ} ≤ ρ_c′^{−2} for μ ≥ 1 and ρ_c′ ≥ √2. Summing, with Parseval ‖ω‖²_{L²(dθ)} = 2πΣ|ω̂_m|², gives the wall bound.
4. **Edge data only.** μa_mR_D^{μ−1} ≈ νiω̂^R_m R_D⁻¹ (up to the same γ). The mode energy on S₁ is ≤ 2πμν²|ω̂^R_m|²(ρ_c/R_D)^{2μ}, and μq^{μ−1} ≤ 1 for q = (ρ_c/R_D)² ≤ ½. ∎

**Why the √m loss disappears.** 119 needed the H^{1/2} trace, because ∂_τω costs |m| and the pressure at the boundary costs 1/√|m|. At distance ρ from the wall each mode carries ρ^{−|m|}, and sup_m √m ρ^{1−m} = 1. So only the L² trace, with a single factor 1/ρ, appears.

### 2.2 Lemma 127-T (L² trace of vorticity) [PROVED]
For u ∈ H² on the annulus with ω = curl u:
- ‖ω(1,·)‖²_{L²(dθ)} ≤ 2‖ω‖‖∂_rω‖ + ‖ω‖² over the strip 1 < r < 2;
- R_D‖ω(R_D,·)‖²_{L²(dθ)} ≤ R_D/(R_D−1)·(same, over R_D − 1 < r < R_D).

In 2D with div u = 0, |∇ω| = |Δu| pointwise (Δu = ∇^⊥ω) and |ω| ≤ |∇u|.

*Proof.* The 1-D identity φ(1)² = φ(s)² − ∫₁^s 2φφ′, averaged over s ∈ (1, 2) with dr ≤ r dr, then Cauchy–Schwarz. ∎

**Combined bound.** With ‖∇u‖ ≤ ρ₁‖f‖ and ν‖Δu‖ ≤ c_Aν‖Au‖ ≤ c_A N_k‖f‖, where N_k := 1 + kΩρ₀ + C̄ρ₁ + Ḡρ₀ (119-U):

  **Π_S(k) ≤ ν[γ_w/ρ_c′ + γ_e(ρ_c/R_D)(R_D−1)^{−1/2}]·√(2ρ₁c_A N_k/ν + ρ₁²).**

This closes 119's minimal missing input *in form*. The inputs are the same (ρ₀, ρ₁, c_A) that 119-U already needs.

### 2.3 Numbers
**Operator bound** (`s3w_wallp.log`; proxy sups C̄ = 1.2, Ḡ = 12; ρ_c′ = 2885, ρ_c = 10⁴; c_A = 5.26):

| k | ρ₀ | ρ₁ | N_k | Tr | Π_wall | Π_edge (R_D = 1.5ρ_c / 2ρ_c) | 119 crude π |
|---|---|---|---|---|---|---|---|
| 120 | 9.4e-2 | 2.29 | 9.8 | 87.6 | 9.3e-4 | 1.5e-2 / 9.5e-3 | 50.6 |
| 400 | 9.4e-3 | 0.52 | 3.4 | 24.4 | 2.6e-4 | 4.1e-3 / 2.7e-3 | 17.4 |
| 10³ | 3.2e-3 | 0.30 | 2.8 | 16.7 | 1.8e-4 | 2.8e-3 / 1.8e-3 | 14.3 |
| 10⁴ | 2.8e-4 | 0.09 | 2.4 | 8.5 | 9.0e-5 | 1.4e-3 / 9.2e-4 | 12.1 |

- In 119-U, the pressure bracket (1.5/ℓ)P_ℓ[… + Π] therefore loses its dominant term.
- At ℓ = π, a_k is bounded by ψ + q_f + q_N ≈ 0.58 + 0.32 (k = 10³) and → 0.48 + 0.11. That is the 116-F/119-F floor, which is now **only a σ-cost** (§1: on route R3 it enters as (1 + y)²).
- Π_S decays like √ρ₁ ~ k^{−1/4} for large k (ρ₁ ~ (νkΩ)^{−1/2}); decay in the ring distance is exact, ∝ 1/ρ_c′ and (ρ_c/R_D)R_D^{−1/2}.
- The edge term dominates. It needs R_D ≥ √2ρ_c, which is a layout constraint to record. The general case uses max_μ μq^{μ−1}.

**Real orbit** (`s3w_orbit.log`). The traces are those of x̄ itself (k = 0 includes the base flow). This illustrates the physical size; it is not an operator bound.

| k | ‖ω(1)‖_{L²(dθ)} | ‖ω(R = 100)‖ | exact ‖∇π‖ ring [40, 100] (wall only) | 127-P bound (wall) |
|---|---|---|---|---|
| 0 | 10.7 | 0.10 | 6.1e-3 (5.8e-3) | – |
| 1 | 0.283 | 8.7e-2 | 1.2e-3 (1.74e-4) | 2.2e-4 |
| 2 | 8.6e-3 | 1.3e-3 | 2.4e-5 (1.2e-6) | – |
| 4 | 8.0e-6 | 5.3e-5 | 8.2e-7 (1.1e-9) | 6.2e-9 |
| 16 | 3.3e-12 | 5e-16 | 2.4e-15 (2.4e-15) | 2.6e-15 |

- At the orbit's R = 100, the edge (R) contribution dominates the ring (40, 100) because that ring touches the edge. This matches the edge term dominating in the operator table.
- The wall term at the production ring ρ_c′ = 2885 is ν·0.283/2885 ≈ 3e-6 (k = 1).

## 3. Status table

| item | status | evidence |
|---|---|---|
| σ₃ exact under E³ = 0; uniqueness of the inverse ⇒ ordering or symmetric forms are no lever | **CLOSED (PROVED)** | §1.1 |
| ‖YX‖ = S₁-commutator of the inner-edge reflection R; σ₃ → 1 + √P₀ (49.9 → 7.9 at k = 1) | **REDUCED**: form PROVED (T1–T3); size IND, needs ρ_R′ | Lemma 127-Y, `s3w_sigma.log` |
| Z₂ via A₃ = C^T(c − Xe) + A_e e (no P₀); R3 = (1 + y) + (1 + ρ_R′)/θ, loss 0.29 uniform in k | **REDUCED**: identity PROVED form; **REQUIREMENT R′** (certify ρ_R′ = ‖e ↦ (X̂ − C^T)e|_{ρ₀}‖; exterior-side dual of 117-R) OPEN | Lemma 127-A |
| Multipole rerouting (116-B) for σ | **CLOSED (analysis)**: gain ≤ (1.74/1.04)² on R3; recommend dropping REQUIREMENT B | §1.3–1.4 |
| Decaying bound for the wall/edge-vorticity pressure π on S₁ (119's missing input) | **CLOSED in form (PROVED)**: Π_S ≤ ν[γ_w/ρ_c′ + γ_e(ρ_c/R_D)(R_D−1)^{−1/2}]·√(2ρ₁c_AN_k/ν + ρ₁²); L² trace suffices, no H^{1/2} | Lemmas 127-P, 127-T |
| Numerical value of Π_S | **IND**: 1.5e-2 (k = 120) → 1.4e-3 (k = 10⁴), proxy ρ₀/ρ₁; needs 85's arb sups and c_A(D₂) | `s3w_wallp.log` |
| Real-orbit check of 127-P | **IND (float)**: bound/exact = 1.27 (k = 1), 1.06 (k = 16) | `s3w_orbit.log` |
| Layout constraint R_D ≥ √2ρ_c (edge term) | REQUIREMENT (new) | §2.1 |

## 4. Self-referee

- **S1 (T1–T3).** 127-Y and 127-A inherit 117's transparency. The referee flags the certified C (Dirichlet at R₂) as *not* transparent. For the real C, add 117-R's reflection d. Then A₃ = C^T + (d-words), and in R3 ‖A₃‖ gains ‖d‖·(1 + …). This is additive: it does not revive P₀. T3 at k = 0 (wake-operator uniqueness) is still a debt.
- **S2 (conventions).** The sign and support conventions for E_{e→c} (supp e ⊂ {χ₂ = 0}, 𝒟₂ = (1 − χ₂)-cut) are my reading of 105/117. If the exterior data partition overlaps the χ₂ transition, then YX gains a term Y·C^T(χ₂χ̃₂e), bounded by y‖C^T‖. That is still O(y), not P₀.
- **S3 (R3 needs ρ_R′).** ρ_R′ = 1 is a placeholder. R is the exterior solve with the whole-plane trace mismatch at ρ₀. Near ρ₀ it is O(1) and not small, and only its X-norm enters. Certifying it is a certinv2-type exterior solve with the explicit Oseen trace as rhs, the same machinery as REQUIREMENT R. If ρ_R′ were 10, R3 would give 0.29 → ~0.1 at θ = 1, which is still ≫ 3e-4.
- **S4 (θ and Λ, η).** L_θ and Y_θ are modelled as max(1, θΛ) and max(1, θη). The true Λ = L_e/L_c depends on 83's weight and was not computed. R3 is insensitive to this (loss 0.29–0.9 across scenarios); R2 is sensitive.
- **S5 (Π_S constants).** ρ₀ and ρ₁ are 119's proxy global split, valid only for k ≥ 120. The same formula holds for any k with any certified (‖∇u‖, ‖Au‖)/‖f‖, e.g. from 113/121 at low k. The factor ν/ρ_c′ ≈ 1e-5 makes Π_wall ≤ 1e-2 whenever Tr ≤ 1e3. γ_e is written loosely; the script's exact solve and the bound agree to within 27%.
- **S6 (orbit).** The orbit has R = 100, so the production ring (2885, 10⁴) lies outside its domain. The orbit table checks the lemma at (40, 100) only, and the S₁ value is extrapolated by the proved 1/ρ law. The float traces use gal_checks' wall_omega. The edge vorticity at R includes only the perturbation part.
- **S7 (what was not done).** No arb. No ρ_R′ run. The Stokeslet (m = 0) continuation norm y′ in 83's weight was not evaluated.
