# 216 — Lemma 210 under G3: the |D|^{1/4}-weighted pairing; arb y_S; large-m tail

Inputs: 210 (Lemma 210, §§1–5, Referee 208/209/210), 209 (G3 setting, Lemma W, Step 1_w, certified constants §2), 203.
Certified pol_k16 constants (209 §2, gs_sup 164): U∞ = 1.3895, g_f = 8.2634, g_sym = 4.1304, Λ₁ = 1.7767, Λ₁′ = 3.194, J = 16;
per-shell G_e = sup_{τ,θ,r∈e}|∇U|_op (gs_sup_pol_k16.json, 29 shells on [1, 100]). T from g3_209 (Step 1_w, Ω_lo = 0.4355).
Gauge: **0F everywhere** (Referee 210: physical m = 0 gauge). ν = 2/65, Ω = 0.4365432, core D = (1, 100), ρ_b = 34.7, S₁ = [37, 50];
exterior (1, 1000), S₂ = [20, 24].
New scripts (all in scripts/):
- frozen216.py: frozen210 plus window data. `DATA=win RW=b` gives the Neumann window, the exact dual of ‖z‖_{L²(1,b)} for m ≥ 1; `TAIL=1` adds the constant-ψ tail for m = 0 flux.
- win216.py, winm216.py: window tables.
- bound216.py: Lemma 216 band table.
- arb216_m0.py: rigorous y_S for m = 0, 0F.
- pod216.sh: full grid.

## 0. Verdict
| item | status |
|---|---|
| Lemma 216 (weighted pairing under G3, the fix for the Referee 210 gap) | **PROVED** (analytic). Its constants are sups of 1-D frozen quantities over (k, m) |
| Lemma M (analytic per-mode bound, all m ≥ 1, every k) | **PROVED** (elementary). It makes every sup over m a finite computation, with m₀(K) = 35–132 on the band |
| 0F corrections to 210's inputs | **N₀ flux direction was missing**: 0F N₀ with flux = 3.85 core / 4.49 ext (210 used 1.62/3.33). **0F N₁ = 10.2–26 core, 13.4–34 ext** (0Z: 1.95–4.9). Both FLOAT (IND) |
| Localized g (Abel summation over shells, mode-orthogonal) | **PROVED** (lemma). Numbers IND. g_f·N₀ = 31.8 → Ĝ = 7.4 (core), 37.0 → 9.6 (ext). Ext needs G_far := sup_{τ, 100<r<1000}\|∇U\| ≤ 0.8: **ASSUMED** (not certified) |
| Band check, 0F, certified U∞/g_f, t = T/K | **x·y ≤ 2.5 for K ≥ 145 (2.49); ≤ 2.0 for K ≥ 156 (1.97)**; monotone after that: 0.96 (200), 0.13 (480), 0.013 (1920), 2.1e-3 (7680). K = 120: 4.88, K = 135: 3.17. FLOAT (IND) except y_S(m = 0) |
| Band [156, 3·10⁴] | **REDUCED.** Grid 120–7680 done (10 K's). 7680 < K ≤ 3·10⁴ and between grid points: POD (pod216.sh). Trend margin ×10³ at 7680 |
| arb y_S(k), m = 0 0F (dominant mode) | **CLOSED (rigorous)** at the 838 log-grid points (ratio 1.01) on [120, 4.97·10⁵]. y_S k^{1/4} ∈ [0.8370, 0.8441]. Exact rank-2 reduction plus closed-form Lommel integrals; point evaluations only |
| arb y_S for m ≥ 1; arb N₀, N₁ (any m) | **OPEN / REDUCED.** FD only (IND). m ≥ 1 y_S ≤ 5e-3. The N₀ and N₁ data are not separated from S, so there is no finite-rank reduction. Plan in §4 |
| Items 9/11 | **REDUCED.** Bottom of band at K_E ≥ 145 (2.5) or 156 (2.0), on IND N₀/N₁, assumed G_far, and POD grid |

## 1. Lemma 216 (weighted pairing under G3)
Setting of 209 §1: 𝓛 = Q[Ω∂_τ + A_S + B(τ)]Q on the tail |k| ≥ K. B couples k ↔ k ± j, |j| ≤ J. R_S := Q(Ω∂_τ + A_S)⁻¹Q is k- and
m-diagonal, and C (radial cut commutator) is too. For w in the tail, z_S := R_S*C*w, u := 𝓛⁻¹f, and ‖f‖ = 1.
**(i) Identity (unchanged).** ⟨E f, w⟩ = ⟨C R_S f, w⟩ − ⟨u, B* z_S⟩, since 𝓛⁻¹ = R_S − R_S B 𝓛⁻¹ on the Q-range and u ∈ Q-range.
**(ii) Weighted pairing.** Set ζ := |D|^{−1/4} z_S. Then
  |⟨u, B*z_S⟩| ≤ ‖|D|^{1/4}u‖ · ‖|D|^{−1/4}B*|D|^{1/4}ζ‖,  ‖|D|^{1/4}u‖ ≤ K^{−3/4}‖|D|u‖ = K^{−3/4}T   (209 Step 1_w, T per unit B).
Lemma W with a = ¼ is applied to the multipliers U (on ∇ζ) and (∇U)ᵀ (on ζ):
  ‖|D|^{−1/4}B*|D|^{1/4}ζ‖ ≤ ‖(U·∇)ζ‖ + ‖(∇U)ᵀζ‖ + θ(Λ₁‖∇ζ‖ + Λ₁′‖ζ‖)/K,  θ = θ_{1/4}(K) = ¼(1 + J/K)^{5/4}.
**(iii) Mode-orthogonal, localized multipliers.** Let Ū(r) := sup_{τ,θ}|U| ≤ U∞ and G(r) := sup_{τ,θ}|∇U|_op (radial). Then ‖(U·∇)ζ‖ ≤ ‖Ū|∇ζ|‖ and
‖(∇U)ᵀζ‖ ≤ ‖G|ζ|‖. Both multipliers are radial, and ∫|∇ζ|²dθ = Σ_m|∇ζ_m|² (Parseval, including the vector and tensor components). Since z_{k,m} depends only on w_{k,m},
  ‖G|ζ|‖² = Σ_{k,m} k^{−1/2}‖G z_{k,m}‖² ≤ sup_{k≥K,m} k^{−1/2} Ĝ_{k,m}² · ‖w‖²,
where Ĝ_{k,m} := sup_w ‖G z_{k,m}‖/‖w_{k,m}‖. **Abel bound:** take shells e_i = (b_{i−1}, b_i), a nonincreasing envelope Ĝ_i = max_{j≥i} G_j, and windows W_i = (1, b_i). Then
  ‖G z‖² ≤ Σ_i (Ĝ_i² − Ĝ_{i+1}²)‖z‖²_{W_i} ≤ Σ_i (Ĝ_i² − Ĝ_{i+1}²) N₀(W_i; k, m)² ‖w‖²,  N₀(W) := ‖1_W R_S*C*‖ = ‖C R_S 1_W‖.
Here N₀(W; k, m) is **exactly** the frozen coupling with data velocity supported in W, which is not necessarily solenoidal. Per mode, that is a
general functional ∫_W(aψ + bψ′) on the stream function. It equals the Neumann-window data ψ_f ∈ H¹(W), ψ_f(1) = 0, free at b
(frozen216 `DATA=win`). For m = 0 this is data f_θ ∈ L²(W) with ψ_f constant beyond b (`TAIL=1`).
**(iv) Result.** With hats := sup_{k≥K}(K/k)^{1/4}(·)(k) and the max over m:
  **‖E(K-block)‖ ≤ ŷ_S + (T/K)·[(U∞ + θΛ₁/K) N̂₁ + Ĝ + θΛ₁′N̂₀/K]**   (same for x with the exterior pieces, x_S ≤ 3e-11).
Hats equal the K-values whenever k^{−1/4}(·)(k) is nonincreasing. Observed: N₁ ∝ k^{0.225} (core 0F: 10.25 → 26.17 on ×64), Ĝ ∝ k^{0.008},
N₀ flat, y_S ∝ k^{−1/4}. **This absorbs the N₁ growth:** the unweighted block pairing needs sup_{k≥K}N₁(k) = ∞ (Referee 210). The weighted
pairing pays only K^{1/4}·K^{−1/4}N₁(K) = N₁(K), at the cost of θ ≤ 0.29 terms (≤ 0.5 % at K = 145). ∎
Tail condition (REDUCED): the hats need k^{−1/4}N₁(k) nonincreasing for **all** k ≥ K, including beyond the computed grid. It is observed on 120–7680
(exponent 0.225 < ¼) and must be carried by the POD grid to k* ≈ 4·10⁵. Beyond k*, 203 applies (uniform). No analytic k^{1/4} bound on N₁(m = 0) is proved.
A rigorous crude one exists (Lemma M with m = 0 Poincaré, which gives k^{1/2}), but with a = ½ weights it costs ×5.

**Why U is not localized.** For an inner window, the Abel trick needs a nonincreasing weight, and Ū(r) increases from 0 at the wall. Outer windows need
the ‖∇z‖_W duality, which is not exact (m = 0: ‖∇z‖²_{(a,R)} = ‖ω‖²_{(a,R)} + |z(a)|²). So U∞N̂₁ is kept. It is now the largest term (core 14.3 vs Ĝ 7.4 at K = 145).

## 2. Lemma M (per-mode analytic bound, m ≥ 1, every k)
For mode m ≠ 0 the ring residual is s = (λ − νΔ)q − ν(2∇χ·∇ω + Δχ ω), with q = −2∇χ·∇ψ − Δχψ, ω = −Δψ, and λ = iΩk.
Test v ∈ H¹₀. Poincaré on S: ‖v‖_S ≤ c‖∇v‖ and ‖ψ‖_S ≤ c‖u‖_S, where c = r_S/|m| (|∇v|² ≥ m²|v|²/r²).
- ⟨q, v⟩ = −∫(∇χ·∇ψ)v + ∫ψ∇χ·∇v, so |λ⟨q,v⟩| ≤ 2|λ|ca‖u‖‖∇v‖.
- |⟨νΔq, v⟩| ≤ ν‖∇q‖ ≤ ν(2a‖∇u‖ + (2H + L + Dc)‖u‖), using |∇²ψ| = |∇u|.
- ∫(2∇χ·∇ω + Δχω)v = −∫ω(2∇χ·∇v + Δχ v), so this term is ≤ ν(2a + Lc)‖∇u‖‖∇v‖, with ‖ω‖ = ‖∇u‖ (clamped).
Adding these:
  **Y_m ≤ [2Ωk c a + ν(2H + L + Dc)]‖u‖ + ν(4a + Lc)‖∇u‖**,  a = sup|χ′|, H = sup|∇²χ|_op, L = sup|Δχ|, D = sup|∇Δχ|.
The data bounds come from the self-adjoint A_S:
- y_S, N₀: ‖u‖ ≤ 1/(Ωk), ‖∇u‖ ≤ 1/√(2νΩk).
- N₁: ‖u‖ ≤ 1/√(2νΩk), ‖∇u‖ ≤ 1/ν (data ∇^⊥φ ∈ V*, norm ≤ ‖φ‖).
Values: (a, H, L, D) = (0.1166, 0.0484, 0.0484, 0.0113) on S₁ and (0.377, 0.452, 0.452, 0.293) on S₂. These come from sampling an elementary function with a 0.1 % margin; they are arb-trivial.
The bound decreases in m. In bound216, the FD sweep covers 1 ≤ m ≤ m₀(K), where m₀ is the first m at which the Lemma-M bound is ≤ the m = 0 value:
- y_S: m₀ = 48 at K = 120, 132 at K = 7680.
- N₁ core: 35 → 106.
- N₁ ext: 46 → 130.
- Ĝ for m ≥ 17: g_f·N₀-bound(17) = 5.75 (core) and 9.1 (ext), both < Ĝ_{m=0}.

So **sup over m is certified modulo the FD values for m ≤ m₀** (IND). This replaces 210's "checked m ≤ 6". For m = 0, Lemma M does not apply
(there is no m-gain), and m = 0 is computed separately (arb for y_S).

## 3. arb: y_S for m = 0 (0F), rigorous
**Reduction (exact).** The data is f = ψ_f′ ∈ L²((1, ρ_b), s ds) with ∫f = 0. u solves λu − ν(u″ + u′/r − u/r²) = f with u(1) = u(R) = 0, and κ = √(λ/ν).
With y₁ = I₁(κr)K₁(κ) − K₁(κr)I₁(κ), y₂ = I₁(κr)K₁(κR) − K₁(κr)I₁(κR), C = −νy₁′(1)y₂(1), and **ψ̂ = λ⁻¹(1/s − K₁(κs)/K₁(κ))**
(Lψ̂ = 1/s exactly, because 1/r is annihilated by the viscous part), on S:
  ψ(r) = β + c(r)α,  u = −α y₂/C,  β = ⟨f, ψ̂⟩, α = ⟨f, y₁⟩, c(r) = νr(ψ̂′y₂ − ψ̂y₂′)/C (so c′ = −y₂/C).
The residual functional is ⟨s, v⟩ = ⟨v′, F⟩_{L²(t dt)} with F = A/t + b, A(t) = ∫_t^R a r dr, and ‖s‖²_{H⁻¹} = ‖F‖² − |∫F dt|²/ln R.
The β-component (ψ ≡ 1 on S) gives **F₂ = λχ′ − ν(Δχ)′ exactly**, with A₂(37) = 0. Then ‖T_β‖² = G̃·M̃, where:
- G̃ = ∫|ψ̂|²s ds − |∫ψ̂ ds|²/ln ρ_b. This is a closed form: ∫K₁(κs)ds = −K₀/κ, and ∫sK₁(κs)K₁(κ̄s)ds is Lommel's [s(f′g − fg′)]/(κ² − κ̄²).
- M̃ = ∫_S|F₂|²t dt − |λ + ν[Δχ]|²/ln R. This is elementary; acb.integral is used.

The α-part is bounded crudely via |K_n(z)| ≤ K_n(Re z) and |I_n(z)| ≤ e^{Re z}. It is ≤ 5e-24 at k = 120 and 1e-1675 at 4·10⁵. Then y_S ∈ [‖T_β‖ − ‖T_α‖, ‖T_β‖ + ‖T_α‖].
Numerical notes:
- arb Bessel functions on non-point complex balls return useless enclosures here. The script therefore uses **point evaluations only**.
- PREC = 320 fails at ≈ 56 grid points in k ∈ [1040, 1800] (nan). PREC = 640 fixes them; the POD should use 640.

| k | 120 | 156 | 200 | 480 | 1920 | 7680 | 30720 | 1.23e5 | 4e5 |
|---|---|---|---|---|---|---|---|---|---|
| y_S(m=0,0F) arb | 0.2528806556 | 0.2369695114 | 0.2228099709 | 0.1792525548 | 0.1269050679 | 0.0897898586 | 0.0635102317 | 0.0449153036 | 0.0334409716 |
| FD (hx 1e-3) | 0.25285 | 0.23693 | 0.22277 | 0.17917 | 0.12669 | 0.08919 | 0.062 (210, 2.5e-4) | | |
The FD runs low by 0.01 % at k = 120, 0.7 % at 7680 and 2.4 % at 30720 (the layer is under-resolved). **The arb values supersede the FD column** (bound216 uses arb).
Grid: 838 points, ratio 1.01, 120 → 4.97·10⁵, all certified (scratchpad d216/ys_arb_grid.json); y_S k^{1/4} ∈ [0.8370, 0.8441].
**Between grid points:** step change ≤ 0.77 %. This is covered by 210 §4's Lipschitz bound |Δy_S| ≤ N₀|Δk|/k, but that uses N₀, which is IND, so this part is IND.
(A rigorous route: M̃(k) is an explicit quadratic in k; one would need monotonicity of G̃ in k, which is not proved.)

## 4. The 0F constants and the band table (bound216.py; FLOAT except y_S)
0F corrections to the 210 inputs (frozen216, hx = 1e-3):
| k | 120 | 156 | 300 | 960 | 7680 |
|---|---|---|---|---|---|
| N₀ core 0F, with flux (TAIL) / 210 value | 3.8465 / 1.618 | 3.8476 | 3.8496 | 3.8519 | 3.8538 |
| N₀ ext 0F, with flux / 210 | 4.4808 / 3.333 | 4.4822 | 4.4851 | 4.4885 | 4.4911 |
| N₁ core 0F / 0Z (210) | 10.25 / 1.95 | 10.93 | 12.81 | 16.86 | 26.17 |
| N₁ ext 0F / 0Z | 13.40 / 7.54 | 14.30 | 16.76 | 22.04 | 34.21 |
| max_{m≥1} N₀ core / ext (m = 1, k-independent) | 1.2246 / 1.7767 | | | | |
| max_{1≤m≤m₀} N₁ core / ext | 0.339 / 1.465 | 0.342 / 1.467 | 0.355 / 1.474 | 0.402 / 1.50 | 0.556 / 1.78 |
Without the flux direction, allL2 (ψ(R) = 0) gives 1.63. The flux mode (ψ constant on the ring) adds a k-independent plateau. Windows (core, K = 156) for 0F:
N₀(1, b) = 0.673 (b = 1.145), 0.982 (1.31), 1.214 (1.5), 1.72 (2.22), 2.27 (4.0), 2.97 (10.6), 3.53 (28), 3.85 (≥ 49.6).
m ≥ 1 windows are tiny near the wall (m = 1: 1.3e-2 at b = 1.145, 5.7e-2 at b = 3), so Ĝ_{m≥1} ≤ 0.54 core and 1.25 ext.

**Band table** (Ĝ uses G_far = 0.165 for r > 100 in the exterior; any G_far ≤ 0.8 gives the same numbers, because N₀(1, 94.8) already equals the total; with G_far = g_f, Ĝ_e = 37):
| K | T/K | ŷ_S | N̂₁ c / e | Ĝ c / e | y ≤ | x ≤ | **x·y** | x·y with g_f·N₀ (unlocalized) |
|---|---|---|---|---|---|---|---|---|
| 120 | 8.35e-2 | 0.2529 | 10.25 / 13.40 | 7.39 / 9.61 | 2.064 | 2.365 | **4.88** | 19.1 |
| 135 | 6.51e-2 | 0.2461 | 10.55 / 13.80 | 7.41 / 9.64 | 1.687 | 1.880 | **3.17** | 12.0 |
| 145 | 5.65e-2 | 0.2413 | 10.74 / 14.04 | 7.42 / 9.65 | 1.507 | 1.652 | **2.49** | 9.2 |
| 156 | 4.92e-2 | 0.2372 | 10.93 / 14.30 | 7.43 / 9.66 | 1.352 | 1.456 | **1.97** | 7.1 |
| 200 | 3.18e-2 | 0.2230 | 11.61 / 15.19 | 7.46 / 9.70 | 0.975 | 0.981 | **0.956** | 3.2 |
| 300 | 1.69e-2 | 0.2015 | 12.81 / 16.76 | 7.50 / 9.75 | 0.629 | 0.558 | **0.351** | 1.06 |
| 480 | 8.74e-3 | 0.1794 | 14.34 / 18.75 | | 0.419 | 0.313 | **0.132** | 0.35 |
| 960 | 3.61e-3 | 0.1512 | 16.86 / 22.04 | | 0.263 | 0.146 | **0.039** | 0.086 |
| 1920 | 1.59e-3 | 0.1271 | 19.70 / 25.76 | 7.61 / 9.90 | 0.183 | 0.073 | **0.013** | 0.026 |
| 7680 | 3.44e-4 | 0.0900 | 26.17 / 34.21 | 7.65 / 9.95 | 0.105 | 0.020 | **2.1e-3** | 3e-3 |
- **Threshold: x·y ≤ 2.5 from K ≈ 145; ≤ 2.0 from K ≈ 156.** This is close to Referee 210's 0F estimate (≈ 146/156), which used 0Z N₀ and N₁. The larger 0F N₀ and N₁ are almost exactly paid for by g-localization.
- Decomposition at K = 156 (core, ×T/K): U∞N₁ = 15.2, Ĝ = 7.4, θ-terms 0.1, giving a remainder of 1.12 against y_S = 0.24. **Transport U∞N₁ is now the binding term.**
- 7680 < K ≤ 3·10⁴: not run (needs hx ≤ δ/6 and m₀ ≈ 130–260). The trend (x·y ∝ ~K^{−1.6}) gives a margin of ×10³. **POD.**

**POD command** (phase 1: window tables per K; phase 2: bound216 per K with the mode sweep; y_S arb grid already done):
```
cd /root/cyl/prod/final_proof/scripts && SD216=$PWD/pod216_out OMP_NUM_THREADS=1 bash pod216.sh 120
```
- 838 K's × (2 win216 + 1 bound216) jobs, ≈ 2–6 min each at hx = 1e-3. For K > 3·10⁴, hx = δ/6 gives ≈ 4–8× longer runs and grids up to n ≈ 1.1e5 in the exterior (memory ≈ 1–3 GB/job; use P ≤ 40 there).
- Output: pod216_out/SUMMARY.txt, one K-line each. Check x·y ≤ 2.0 for every line and check that k^{−1/4}N₁ and k^{−1/4}Ĝ are nonincreasing (the Lemma 216 hats).
- Tested locally: syntax only, plus bound216 on 10 K's. win216/winm216/bound216 were not run at hx < 1e-3 locally.

## 5. What remains (honest)
1. **N₀, N₁ (0F, m = 0) and the windows N₀(W_i) are FLOAT.** A rigorous version is not a finite-rank problem (the data overlaps S). Route: m = 0 is a 2nd-order ODE in u_θ, so use a Galerkin (Legendre on log r) upper
   bound with an a-posteriori residual via the exact Green function above (arb point values of I₁, K₁). Not done. Also the m ≤ m₀ FD values (m ≥ 1) are IND.
2. **G_far ≤ 0.8** (sup|∇U| over τ and 100 < r < 1000, exterior operator) must be certified. The group-A far-wake constants are the likely source, but they are not checked here.
3. **Hats beyond the grid:** k^{−1/4}N₁(k) nonincreasing to k*. This is IND and POD-covered on the grid; there is no analytic tail.
4. **K_E choice:** Lemma 216 closes the block |k| ≥ K only for K ≥ 145 (2.5) or 156 (2.0). The harmonics 120 ≤ |k| < 156 must go to the Galerkin/finite
   part, or the transport term must be improved. Two possible improvements, neither done: a second-order split (210 §5.1) applied to U∞N₁, or an exact m = 0 treatment of (U·∇)z via the ω-duality on inner windows with an Ū-envelope. The second is not available as shown in §1.
5. **arb for m ≥ 1 y_S** is not done. It has the same finite-rank structure as §3, but 4th order (r^{±m}, I_m, K_m); cheap to add. Values ≤ 5e-3, far below the 0F m = 0 value.
6. Between-grid y_S: IND (Lipschitz with IND N₀).

## Scripts and data
- scripts/frozen216.py: frozen210 plus `DATA=win`, `RW`, `TAIL`.
- scripts/win216.py, winm216.py: window tables.
- scripts/bound216.py: `python3 bound216.py 0.165 K…`.
- scripts/arb216_m0.py: `python3 arb216_m0.py k…`; PREC = 640 for k ∈ [1e3, 2e3].
- scripts/pod216.sh.
- Data: scratchpad/d216/{c,e}K.json, {mc,me}120.json, ys_arb_grid.json, b1–b3.txt.

## Referee 216 (hostile; joint with 211/217, 2026-09-30)
Rerun: `bound216.py 0.165 120 156` → x·y 4.8813 / 1.9683 (matches); `arb216_m0.py 120` → [0.2528806556 ± 1.6e-11] (matches).
| item | verdict |
|---|---|
| Lemma 216 (\|D\|^{1/4} pairing, Lemma W a = ¼, θ-terms) | **ACCEPTED (PROVED)**; useful where N₁ growth matters (k → k*). Not needed on [120, 156] if 211's direct U(r)-weight is used (N_U decreasing in k) |
| Abel localisation of G | accepted; lossy vs direct weighted Gram (Ĝ 7.39 vs 211's N_g 5.70–6.10) |
| §1 "Why U is not localized" | **REJECTED as stated**: only the Abel route fails. Direct weight U(r) ≤ min(Ū, ∫₁^r g) (211) gives N_U = 2.88 vs U∞N₁ = 14.2 @120. The band table's 4.88 @120 is a valid but non-sharp bound; it does not contradict 211's 0.99 |
| Lemma M (m ≥ 1) | ACCEPTED (elementary). Note it bounds N₁ only; for the 211 weighted N_U the cut-off m₀ is ≈ 215 core / 430 ext (k = 120), not 35/46 |
| arb y_S(0F, m = 0) = 0.2528806556 @120 | **CLOSED (rigorous)** at grid points, at Ω = 0.4365432. For a bound over I_Ω use Ω_lo: ×(0.43654/0.4355)^{1/4} = 1.0006 (rerun at Ω_lo or state monotonicity in Ω). Between grid points IND |
| Band [120, 156] | superseded by 211: **CLOSED (IND)** there (x·y ≤ 0.99). 216's K_E ≥ 145/156 restriction is lifted; §5 item 4 resolved by 211 |
| Band [156, 3·10⁴] | REDUCED (POD) as stated; recommend redoing pod216 with 211's N_U/N_g weights (larger margins) |
