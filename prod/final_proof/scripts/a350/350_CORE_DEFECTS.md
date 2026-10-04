# 350 — The three unmeasured pieces of ‖ρ_h,0‖_N: band edge, out-of-space defect, pressure on S₂

2026-10-02. Continues 347 §2–§6 and 326 §3. Script: `def350.py` (new, `scripts/a350/`). No other file edited.
Labels: PROVED / IND / OPEN.

## 0. Verdict

| piece | bound (computable from ORBIT_NPZ) | status | plumbing (M = 24, R = 300) |
|---|---|---|---|
| (b) out-of-space Galerkin defect, and with it the whole interior residual | B_sm + B_nd (§1) | **PROVED form** (per-mode Hardy plus a one-sided trace inequality); quadrature IND, with a two-order difference ≤ 10⁻¹³ | **B_sm = 1.6 (12,6) / 2.4 (16,10)** |
| (a) interior band edge M < \|m\| ≤ 2M (the product modes that `gal_fourier.product` drops) | part of B_sm, reported separately | PROVED form | **0.54 / 0.53**, from m = M+1 = (base m = ±1) × m = M |
| (a′) exterior band edge (326 E) | √π νR S₀/(M+1) | PROVED (326) | 0.10 (347) |
| (c) pressure on S₂ | Nečas: ‖p‖_{S₂} ≤ β⁻¹(‖ρ‖_N + ν‖∇u‖ + (U∞ + (b−a)G∞/π)‖u‖) | PROVED given β. β is IND (per-mode Legendre, N = 24 and N = 40 agree to 4 digits); arb is owed | **β = 0.1141 (m = 1). G_S₂ grows ×9.5–9.8, so the target is 2.8·10⁻⁷, not 2.7·10⁻⁶** |

**Planning orbit (23,14,128,8, R = 300):**
- **I do not expect 2.7·10⁻⁶, nor 2.8·10⁻⁷, at M = 128.** The estimate in §4 puts B at about 10⁻² (IND), short of the target by roughly 10⁴.
- The binding piece is angular resolution of the far wake at r ≳ 100, not |R| and not p:
  - The k = 0 wake at radius r has angular width θ_w ≈ √(4νr/U)/r. That is 0.020 at r = 250.
  - Its spectrum is ~ e^{−(mθ_w)²/4}. That is 0.18 at m = 128, and it needs **M ≳ 420** to reach 10⁻⁸.
  - The Hardy weight r⁵/m⁴ makes r ∈ [50, 300] carry 80–95 % of B.
- The measured M = 24 spectra agree. At r = 250, |ζ₀,m| still *rises* through m = 24 (1·10⁻⁵ → 9·10⁻⁵). At r = 30 it already turns over at m ≈ 12.
- **Options:**
  - M ≈ 450–600 at R = 300;
  - a smaller R for the core (θ_w ∝ r^{−1/2}, so the M needed scales like √R);
  - a wake-adapted angular basis.

  Radial degree is not the issue. Going from (12,6) to (16,10) at M = 24 leaves B unchanged, with in-band low m at r > 50 dominating. Bubble decay rates per degree have a median of 0.76 and a worst of 0.44.
- **Run on the pod to decide this rather than trust the estimate** (§5): about 2 minutes, a few GB.

## 1. (a)+(b): the full interior residual [PROVED form]

**Pressure choice.**
- F is the velocity-form momentum residual of x̄ (gal_core, gradients dropped), k = 0.
- Per mode m ≠ 0, set **p_m := i r F_θ,m / m**. This makes the tangential balance exact, so
  ρ = F + ∇p = (i r/m)(curl F)_m e_r inside each element, plus layers at the nodes.
- ψ ∈ C², so ζ is continuous and only ζ′ jumps. The node layers are therefore [p]_m = −iν r_i[ζ′_m]/m.
- At r = R the tangential balance is exactly the hypothesis of Lemma 326-N, so no extra layer appears. On Fix(S) at k = 0 there is no m = 0 (measured: 2·10⁻¹⁶).

**Inequalities.**
- Hardy per mode: ‖φ_m/r‖ ≤ ‖∇φ_m‖/|m|, since |∇φ|² ≥ m²|φ_m|²/r² pointwise.
- One-sided trace: 2π|m||φ_m(r_i)|² ≤ ‖∇φ‖²_{r>r_i}, by the exterior harmonic minimiser.

**Result:**

‖ρ_int‖_N ≤ **B_sm** + **B_nd**, where
- B_sm² = Σ_{0<|m|≤2M} ‖r²(curl F)_m‖²_{L²(D)}/m⁴
- B_nd = Σ_i √(2π) r_i (Σ_m |[p]_m|²/|m|)^{1/2}

**What it covers.**
- This bounds the in-space part (347 r_int,h), the out-of-space defect Z₁^c, and the interior band edge together, for x̄ itself.
- No certinv2 run is needed for this piece.
- The r² weight is intrinsic: even the optimal (divergence-free dual, Rellich) pressure gives r²/(m²−1).

**Computation.**
- curl F (k = 0) = −νΔζ + [U·∇Z]₀ is computed alias-free to |m| ≤ 2M (`gf.product(..., 0, 2M)`), using ψ⁗ from `basis.eval(d=4)` and the analytic base.
- `--check`: agrees with an FD curl of `core.momentum` to 1.5·10⁻¹⁰ (FD-limited).

**Plumbing.**

| orbit | B_sm | in-band | band edge | B_nd | share r > 50 |
|---|---|---|---|---|---|
| r300_exact326 (12,6,24,2) | 1.64 | 1.55 | 0.54 | 0.16 (wall node) | 0.79 |
| ref (16,10,24,2), polished here, \|R\| 4·10⁻¹² | 2.37 | 2.32 | 0.53 | 0.07 | 0.91 |

The in-space r_int,h is 10⁻¹² (347). **The Galerkin residual sees 10⁻¹² of a defect of size O(1).** This confirms 347 §3: |R| says nothing about ρ_h,0.

## 2. (c): pressure on S₂ [PROVED given β; β IND]

- L_w u + ∇p = ρ on S₂ = [a, b]. Since Ū is divergence-free, (Ū·∇)u = div(Ū⊗u) and (u·∇)Ū ≤ G∞‖u‖. Dirichlet Poincaré on the radial interval gives (b−a)/π.
- No m = 0 at k = 0, so p has zero mean.
- Nečas: β‖p‖ ≤ ‖∇p‖_{H⁻¹(S₂)}, with ‖ρ‖_{H⁻¹(S₂)} ≤ ‖ρ‖_N.
- β_m is the per-mode inf-sup constant of the annulus, from H¹₀ velocities (1−ξ²)P_n and pressures P_n, n < N−1:

| m | 1 | 2 | 3 | 5 | 8 | 12 | 20 | ≥ 30 |
|---|---|---|---|---|---|---|---|---|
| β_m | 0.1141 | 0.2223 | 0.3199 | 0.4741 | 0.6088 | 0.6794 | 0.7053 | 0.7071 (= 1/√2) |

- The constants are β = 0.1141, U∞ = 1.09, and G∞ = 5.7·10⁻² (k = 0 mean flow, sampled on S₂, IND).
- **Re-booked gain (triangle form):**
  - a₁′ = νgP\*(1 + 1/β) = 0.84
  - a₀′ = (U + ν/P\*)gP\* + gP\*(U∞ + 10G∞/π)/β = 34.6
  - plus gP\*/β = 24.6
- With the coarse N_grad = 221 and N₀ = 3920, this gives 1.36·10⁵ against 1.39·10⁴ under the 326 convention. That is **×9.8 (×9.5 at 16,10)**.
- The loss sits entirely in the m = 1 mode and the U·‖u‖ term. It can be recovered only by a direct pressure Gram in na347 (p_m recovered from the θ-momentum of u = J₀⁻¹ρ; OWED). The Nečas route is the rigorous fallback.

## 3. Tail diagnostics printed

- σ_m: the fitted e^{−σm} decay of ‖ζ₀,m‖_{L²(D)} over m ∈ [M/2, M]. At M = 24 it is 0.07–0.09, with ‖ζ_M‖/‖ζ₁‖ ≈ 0.07, i.e. **no decay**.
- Per-element bubble-energy decay per degree, worst and median.
- The B_sm split by |m| shell and by element (where the defect lives).

## 4. Planning estimate (IND)

**Band-edge term.**
- curl F_{M+1} ≈ U(M+1)ζ_M/r, from the base m = ±1 times ζ_M.
- Its Hardy share is therefore ≈ U‖rζ₀,M‖/(M+1).
- With ζ₀,128(r ∈ [150, 300]) ≈ 0.2·10⁻⁴ (from the M = 24 profile plus the wake-width law), ‖rζ_M‖ ≈ 2.
- So B_edge ≈ **2·10⁻²**.

**In-band term.**
- In-band low-m at r > 50 is of the same order on the coarse runs. It shrinks only once the wake is resolved angularly.

**(E) term.**
- 326's (E) needs |ω₀,m′(R)| ≲ 2·10⁻⁹ in the last modes. The wake law predicts ~0.2 relative at m = 128, so (E) also fails at M = 128.

**Conclusion:** at R = 300 the final orbit needs **M ≈ 450–600**. Alternatively, the defect must be taken at a smaller R or with a wake-adapted angular basis. Increasing p does not help.

## 5. Pod

```
cd /workspace && tar xzf def84.tgz          # -> cyl/prod/final_proof/scripts/a350/def350.py (+ this md)
cd /workspace/cyl/prod/final_proof/scripts/a350
O=/workspace/R300_orbit_23_14_128_8.npz
OMP_NUM_THREADS=8 python3 def350.py $O --oob=../a313/dtnK0arb_v1_M128_R300.0_Re65.0_oob313.npz \
   --json=/workspace/def350_planning.json 2>&1 | tee /workspace/def350_planning.log
```

- Memory: about 3 arrays of (17, 513, ~830) complex per 64-point chunk, < 2 GB. The run takes a few minutes.
- Read the lines `(b)` (B_sm and its shells), `(E)`, the per-element shares (if you also run `prof`), and `VERDICT`.
- PASS needs (in-space + B_sm + B_nd + E)·G_S₂ ≤ 0.05.
- When na347's production N_grad,S₂ and N₀,S₂ exist, add `--Ngrad= --N0=` to use them instead of the coarse defaults.

## 6. Owed

- β in arb: the per-mode Cosserat problem, or an explicit Bogovskiĭ construction.
- A pressure Gram in na347, to remove the ×9.8.
- Quadrature in arb. Currently it is two Gauss orders, with a difference of 10⁻¹³.
- U∞ and G∞ as rigorous sups (currently sampled).
