# 79 — Outer edge v2: k ≠ 0 kernel constant, real-annulus lift inverse, θ_e-consistent Z₀/Z₂, basis spec

2026-09-28. Continues 66 (A1, outer edge r = 100) and 72 (pairing). It answers the four OPEN items of REFEREE_LOG "66–67" and "71–73" that concern the outer edge.

**02_LEAF_LEDGER.md was not edited, and neither was any other proof file or any `scripts/gal/*.py`.** The new files are the scripts below, this document, and `scripts/gal/BASIS_SPEC.md`.

Labels: PROVED, COMPUTED-RIGOROUS (C-R), INDICATIVE (IND), OPEN. Every number here is float. None is interval arithmetic.

**Scripts** (each < 10 min on the 2-core box, run one at a time because of the memory cap):

| script | log / output | content | time |
|---|---|---|---|
| `scripts/a1b_kernel.py` | `a1b_kernel_lo.log`, `a1b_kernel_hi.log`, `a1b_kernel_*.json` | true time-harmonic Oseen kernel 𝔈_k on FFT grids with closed-form singular parts; Λ_R(k), Λ_c(k); Plancherel and direct-quadrature checks | 2 + 8 min |
| `scripts/a1b_farwake.py` | `a1b_farwake.log` | k = 0 far wake of Λ_R up to R = 1e9 | 10 s |
| `scripts/a1b_lift.py` | `a1b_lift.log` | high-m lift sector inverse on the real annulus, all modes m > M_far coupled through U(θ) | 9 min |
| `scripts/a1b_z0z2.py` | `a1b_z0z2.log` | C_TA(k) by two routes, harmonic bookkeeping, Lip rows, Perron root, θ_e scan with all exterior Lip rows rescaled (imports 64's `z0z2_assemble.py` unmodified) | 2 min |

## 0. Verdict

| # | item | result | label |
|---|---|---|---|
| 1 | Λ_R(k) = sup W‖𝔈_k(x−·)‖_{L²(collar)}, k ≠ 0 | **239.6 / 219.0 / 167.1 / 110.8 / 72.6 / 48.7 / 34.5 / 25.1 / 18.2 / 14.8** at k = 1 / 2 / 4 / 8 / 16 / 32 / 64 / 128 / 256 / 400 (Ω = 0.42; Plancherel-deficit corrected). Decreasing; for k ≥ 16 it is ≈ Λ_R(0)·k^{−1/2}, within 6%. All below the k = 0 value 292.5 | IND (validated: direct quadrature ≤ 9e-4 rel, Plancherel ≤ 3.2%, h-halving +0.6%) |
| 2 | **NEW λ-free route (ii) for the T-row image of a tail direction** | T[u_t] = ∇N∗(∇χ·u_t) + 𝔈_k∗(u_t∂₁χ − 2ν(∇χ·∇)u_t − νu_tΔχ + χ∇·F_t), valid for **every k, including 0**. The |k|Ω u_t term disappears | PROVED (§1.2) |
| 3 | Per-harmonic C_TA(k) = min(route (i), route (ii)) at Λ = 4 | **67.7 (k = 0**, was 121 in 66), then 55.9 → 5.2 for k = 1 → 400. So sup_k C_TA(k) = C_TA(0). The k ≠ 0 kernel is **not** the problem | IND (plug-ins) |
| 4 | **(1+|k|) weight, and a structural mismatch 66 did not book** | The tail norm is unweighted ℓ²_k (47, required). The exterior v-slot is ℓ¹_k with weight (1+|k|) (12). The map T → X_e therefore costs a Cauchy–Schwarz sum: **C_TA = (Σ_{\|k\|<K}((1+\|k\|)C_TA(k))²)^{½} = 2.3e3 (K = 26), 8.8e3 (K = 100), 2.9e4 (K = 287)**. The Perron root reaches 1 at C_TA = 2.30e3 (placeholder cycle) | PROVED (bookkeeping); numbers IND |
| 5 | Lip rows under the same bookkeeping (K_T = 100) | (J,t) 70 → **5.7e4**/θ_T; (c,t) 3.66e3 → **6.5e4**/θ_T; (t,t) 484 → **2.3e7**/θ_T². 66's per-harmonic rows also omitted the unweighted ℓ²→ℓ¹ factor (√(2K−1), and 2K−1 for (t,t)) | PROVED (bookkeeping); IND |
| 6 | Lift inverse, real annulus (M_far = 603, U = U₀e₁ with true θ-dependence, all m > 603 coupled) | **C_hm = 108.7** (U₀ = 1; Nm = 60/120/200: 108.715/108.708/108.707; N = 80/110 identical); **127.8** at U_max = 1.25; 46.0 at k = 100; 143.2 if M_far = 400. Frozen worst case (flat model + curvature): 111.5 / 131.3. So the annulus is ≈ 0.97× the frozen outflow worst case | IND (converged; model defects §2.4) |
| 7 | θ_e rescaling of **all** exterior Lip rows (18 rows 7, 8 **and T1**; × C_s for a weighted-ℓ² exterior) | 66 S2 (2.47e-15) → **1.99e-15** (R1). With route (ii) at k = 0: **1.99e-14** (R2b). With the full harmonic bookkeeping of items 4–5 under 12's ℓ¹(1+|k|) exterior: **Z₀ = 2.78, FAIL** (R4). With C_TA → 0: 1.9e-16 (R5) | IND |
| 8 | Exterior harmonic norm as the lever | Weighted ℓ² in k, (1+\|k\|)^s with s > ½ (an algebra, constant C_s = 2.14 at s = 1 and 2.89 at s = ¾): C_TA = sup_k(1+\|k\|)^sC_TA(k) = **944 (s = 1) / 298 (s = ¾)** at K = 100. Perron ρ = 0.877 / 0.765, but 64's assembler (which has no θ_g) still fails; with C_TA → 0, 1.6e-15 / 1.3e-14 | IND; design option, **not adopted** |
| 9 | k = 0 far wake (referee: "still growing at 1e5") | 41.1 (1e5) → 54.5 (1e6) → 56.45 (1e7) → 56.67 (1e9), approaching **√(a(100²−98²)/2) = 56.72** from below; R^{1/4} growth until R ≈ 2a·100² = 3.3e5, then saturation. Harmless: 56.7 < 292.5 | IND (asymptote derived §1.4) |
| 10 | Basis spec | `scripts/gal/BASIS_SPEC.md`: core / lift / tail per (k, m, node or element, q or n); (R-100), (MB), flux dof, wall clamping, rows, tests. It flags **two departures in the current code**: `gal_bc` overwrites the m = 0 flux row, and the gal mesh has no thin lift element | spec DEFINED |

**Net.** The k ≠ 0 kernel constant is favourable: route (ii) removes λ, and C_TA(k) falls from 67.7 to 5.2. The outer edge is **not** closed, however, because of a bookkeeping mismatch that 66 did not see. The ℓ²_k energy tail (47) feeds an ℓ¹_k(1+|k|) exterior slot (12), and that costs K^{3/2} in C_TA and up to K³ in the (t,t) Lip row. At K_T = 100 this gives Z₀ = 2.78. The fix is a design choice for the owner: (a) change the exterior harmonic norm to a weighted ℓ², (b) derive the t→e→c→g→t placeholders (64 R8), which is the only cycle C_TA sits on, or (c) both. §3.4 gives the numbers.

---

## 1. Lemma 3′ at k ≠ 0

### 1.1 The kernel and how it was computed [method; IND]
𝔈_k = P G_λ, with λ = iΩk, G_λ = e^{az₁}K₀(qr)/(2πν), q = √(a² + λ/ν), Re q ≥ a (12 §5.1). So 𝔈_k = G_λI − ∂∂Δ⁻¹G_λ. The Leray part is computed on a periodic grid in three pieces:
- FFT⁻¹[ξξᵀ/|ξ|² · FFT(G_res − M·g_σ)], with G_res = (e^{az₁} − 1)K₀(qr)/(2πν), which is continuous at 0, and M the discrete mass of G_res, so that the FFT'd function has zero mass and its images decay like r⁻³;
- M·∂∂Δ⁻¹g_σ, in closed form (heat-smoothed log);
- (∂∂Φ + ∂∂K₀(qr)/2π)/(νq²), the exact Riesz transform of K₀(qr)/(2πν).

For |z| > L/2 the far field is G_λI minus the moment expansion of ∂∂Δ⁻¹G_λ with the exact moments M₀ = 1/λ, M₁ = 1/λ², M₁₁ = 2/λ³ + 2ν/λ², M₂₂ = 2ν/λ².

**Grids.** The box half-width is L = 512 (k ≤ 2) down to 4 (k ≥ 256), with h = 0.25 down to 1/512 and 4096² points. The box covers the wake decay length 1/κ_k (κ₁ = 0.0054, κ₄ = 0.086, κ₆₄ = 7.5).

**Checks** (`a1b_kernel_hi.log`, `a1b_kernel_lo.log`):
- Direct quadrature of 12's heat–Leray representation ∫₀^∞e^{−λt}[Γ_tI − ∂∂Ψ_t](z − te₁)dt at 8 points (k = 64, 400, including |z| = 0.05) agrees to ≤ 9e-4 relative. At k = 4 with the coarse h = 0.125, points at |z| ≈ h are off by up to 7%, but the L² mass is what enters.
- Plancherel: ‖𝔈_k‖²_{L²(ℝ²)} = (2π)⁻²∫|λ + iξ₁ + ν|ξ|²|⁻² dξ, since |P̂|_F = 1. This is evaluated exactly (1-D quadrature) and compared with the grid: deficits of 0.3–3.2% in norm, from the unresolved near-origin mass.
- **Conservative correction.** The whole deficit is charged to the collar at the argmax: Λ ← (Λ² + W²·deficit)^{½}. This adds 0.8–5%.
- h-halving at k = 4: 159.68 → 160.58 (+0.6%), below the correction (+4.6%).

### 1.2 Route (ii): the λ-free identity [PROVED]
Take a tail direction u_t with u_t = ∇u_t = 0 on r = 100. As a column of DF it carries no pressure, so p̃ = 0 (REFEREE 66 note). Lemma 3′ gives T = −𝔈_k∗(χR_t), with χR_t = χλu_t + χ(∂₁ − νΔ)u_t − χ∇·F_t.

For any compactly supported distribution g, λ𝔈_k∗g + 𝔈_k∗((∂₁ − νΔ)g) = Pg. This is the symbol identity (λ + iξ₁ + ν|ξ|²)Ê = P̂. Take g = χu_t (χ is 08's ramp, and Δχ = 1_A/r + δ₉₈ − δ₉₉ as a measure). Since χu_t = 0 on |x| ≥ 100 and div u_t = 0, there Pg = −∇N∗(∇χ·u_t). The χ(∂₁ − νΔ)u_t terms cancel, leaving

  **T[u_t] = ∇N∗(∇χ·u_t) + 𝔈_k∗(u_t∂₁χ − 2ν(∇χ·∇)u_t − ν u_t 1_A/r) − ν𝔈_k∗(u_t(δ₉₈ − δ₉₉)) + 𝔈_k∗(χ∇·F_t)** on |x| ≥ 100.

This is exactly 08 Theorem 1's representation, with the divergence-form G-slot moved into L². That is legitimate because u_t ∈ H² and F_t ∈ H¹. It holds at every k, **including k = 0**. In words: the tail's T-row image never sees iΩk u_t, only its commutator with the cutoff. 66 §3.3 rejected the weak-slot route only because of the pressure slot Λ_p, and the tail column has no pressure.

Bounds (61 P4 global Λ; trace ‖u‖_{L²(C_ρ)} ≤ √(100−ρ)‖∇u‖ from u(100) = 0):

  C_TA^{(ii)}(k) = Λ_h/Λ² + Λ_R(k)[1/Λ² + 2ν/Λ + ν/(98Λ²) + 2v̄/Λ + G_A/Λ²] + νΛ_c(k)(√2 + 1)/Λ,

with Λ_h = 33.34 (66, Laplace kernel, k-free). Route (i) (66) is C_TA^{(i)}(k) = Λ_R(k)(|k|Ω/Λ² + 1/Λ + ν + 2v̄/Λ + G_A/Λ²). Take the smaller of the two.

### 1.3 Numbers (`a1b_z0z2.log`, Λ = 4; plug-ins v̄ = 0.25, G_A = 0.15, Ω = 0.42)

| k | Λ_R(k) (raw → corrected) | Λ_c(k) | argmax (R, θ) | route (i) | **route (ii)** | (1+\|k\|)·C_TA(k) |
|---|---|---|---|---|---|---|
| 0 | 292.5 (66) | 188.6 | (100, 1.41) | 121.4 | **67.7** | 67.7 |
| 1 | 237.8 → 239.6 | 159.1 | (100, 1.418) | 105.8 | 55.9 | 112 |
| 2 | 210.0 → 219.0 | 134.1 | (100, 1.418) | 102.4 | 51.1 | 153 |
| 4 | 159.7 → 167.1 | 97.3 | (100, 1.418) | 86.9 | 39.4 | 197 |
| 8 | 105.6 → 110.8 | 50.3 | (100, 1.396) | 69.3 | 26.5 | 239 |
| 16 | 68.7 → 72.6 | 12.4 | (100, 1.527) | 60.7 | 17.7 | 301 |
| 32 | 45.3 → 48.7 | 2.96 | (100, 2.03) | 61.1 | 12.5 | 411 |
| 64 | 32.5 → 34.5 | 1.49 | (100, 2.55) | 72.3 | 9.44 | 613 |
| 128 | 24.2 → 25.1 | 0.75 | (100, 3.10) | 94.8 | 7.43 | 958 |
| 256 | 17.8 → 18.2 | 0.37 | (100, 3.10) | 129.6 | 5.95 | 1528 |
| 400 | 14.4 → 14.8 | 0.24 | (100, 3.10) | 162.0 | 5.24 | 2101 |

- The argmax moves from the grazing wake angle (θ ≈ 1.4, as at k = 0) to upstream (θ → π, W → 142.5) once the kernel is screened on √(ν/kΩ) ≤ ν, i.e. for k ≳ 74.
- For k ≥ 4 the far rows are negligible: ≤ 0.2 at R = 150, ≤ 0.03 at R ≥ 300. At k = 1 they are 27.8 at R = 150 and decreasing (κ₁ = 0.0054).
- Intermediate k use the value at the largest computed k′ ≤ k. That is conservative if Λ_R is monotone, which is observed but not proved.
- At Λ = 6.03, route (ii) gives 39.7 at k = 0 and 2.77 at k = 400.

**Aggregate over the tail harmonics.** The tail norm is (Σ_{|k|<K}‖Δu_{t,k}‖²)^{½} (47, unweighted and required). The e-slot is Σ_k(1+|k|)sup W|v_k| (12). So

  **C_TA = (Σ_{|k|<K}((1+|k|)C_TA(k))²)^{½}**, which is sharp for this pair of norms: take u_{t,k} ∝ (1+|k|)C_TA(k).

| K | 26 | 100 | 130 | 193 | 287 |
|---|---|---|---|---|---|
| ℓ¹(1+\|k\|) exterior (12, as is), Λ = 4 | 2.34e3 | **8.79e3** | 1.21e4 | 1.82e4 | 2.91e4 |
| same, Λ = 6.03 | 1.35e3 | 4.93e3 | 6.75e3 | 1.00e4 | 1.59e4 |
| weighted-ℓ² exterior, s = 1 (sup_k(1+\|k\|)C_TA(k)), Λ = 4 | 461 | 944 | 1208 | 1434 | 1902 |
| weighted-ℓ², s = ¾, Λ = 4 | 212 | 298 | 359 | 385 | 476 |

The large-k growth comes from the k-independent Laplace term Λ_h/Λ² = 2.08 and from Λ_R(k)·0.21 ≈ k^{−1/2}. Both are multiplied by (1+|k|).

### 1.4 The k = 0 far wake (REFEREE 66–67) [IND; asymptote derived]
The wake term of 𝔈₀ is |𝔈|² ≈ (a/2πR)e^{−2as}, with s(x−y) ≈ (x₂−y₂)²/2R.
- For R ≪ 2a·100² = 3.3e5, the collar meets the wake in two patches of width √(πR/2a), so W²∫_C|𝔈|² ∝ R^{½}.
- For R ≫ 3.3e5, the whole collar is inside the wake, and W²∫_C|𝔈|² → a|C|/2π. So Λ → √(a(100² − 98²)/2) = **56.72**.

`a1b_farwake.log` shows 33.1, 41.1, 50.1, 54.5, 55.9, 56.45, 56.65, 56.67 at R = 1e4 … 1e9, approached from below. The C-R branch and bound (66 §3.4) can close the tail with this monotone asymptote in place of a grid. For k ≥ 1 the wake is additionally screened by e^{−κ_kR}.

## 2. The trace-lift inverse on the real annulus

### 2.1 What is bounded
This is 66 §4.3's block-triangular "D" sector. For every mode |m| > M_far the unknown is ψ on the real annulus, with ψ = ψ_r = 0 at r = 100. There ψ_rr = ω(100) is free: it is the lift's ℓ₂ coefficient.

The test set T ⊕ span(ℓ₂) at these m is **exactly** this D-space. T contains all of H³ with ψ = ψ′ = ψ″ = 0 at 100 (54 rule 2), and ℓ₂ adds ψ″. So the Petrov–Galerkin inverse on the sector **is** the continuous D-problem's inverse. It does not depend on δ. This answers REFEREE 66's "the c-row basis is a single narrow Hermite ℓ₂": the narrow profile only splits the D-space; it does not change it.

Bounded quantity: C := sup‖∇ζ‖/‖g‖_{H⁻¹₀}, with g = (iΩk + U·∇ − νΔ)ζ. Since ‖curl f‖_{H⁻¹} ≤ ‖f‖ and ‖∇ζ‖ = ‖Δu‖, C bounds ‖Δu‖/‖f‖. H⁻¹₀ is the dual of H¹₀ of the computational annulus, which is conservative against the whole-plane H⁻¹.

### 2.2 Model (`a1b_lift.py`) [IND]
- r ∈ [97.5, 100], Chebyshev N = 80 (and 110).
- Modes m = M_far + 1 … M_far + Nm, all coupled.
- U = ∇^⊥(U₀ r s(r) sinθ): U_r = U₀ s cosθ, U_θ = −U₀(s + rs′) sinθ. This is exactly divergence-free, with the true θ-dependence of the outflow U_n = U₀cosθ, and it couples m → m ± 1.
- s = 1 on 100 − r ≤ 1, with a quintic taper to 0 on [98, 99]. This removes the artificial outflow layer at the inner cut (U·n = 0 there). The high-m fields live in 100 − r ≲ 0.2, and data placed in the taper obey the boundary-term-free energy identity (≤ 1/ν).
- Solved as the smallest generalised eigenvalue of the sparse (G, S) pencil (shift-invert).
- **Validation:** with the coupling off and U_r frozen at 1, it gives 111.55 against a1_flat's 111.61 (flat + curvature, conservative H⁻¹₀).

### 2.3 Results (`a1b_lift.log`)

| M_far | Nm | N | U₀ | k | **C** |
|---|---|---|---|---|---|
| 603 | 60 / 120 / 200 | 80 | 1 | 0 | **108.715 / 108.708 / 108.707** |
| 603 | 120 | 110 | 1 | 0 | 108.707 |
| 603 | 120 | 80 | 1.25 | 0 | **127.79** |
| 603 | 120 | 80 | 1 | 100 | 46.01 |
| 400 | 120 | 80 | 1 | 0 | 143.23 |
| frozen worst case (flat + curvature) | 1 | 80 | 1 / 1.25 | 0 | 111.5 / 131.3 |

The real annulus is ≈ 0.975× the frozen outflow worst case. The θ-localisation of the outflow gains little, because an m-packet can sit at θ ≈ 0 at a cost of O(1/Nm) only. The value is converged in Nm and N.

**Carried:** C_hm = 127.8 at U_max = 1.25, the plug-in upper bound on U_n at r = 100 (P10-2), in place of 66's flat 111.6.

### 2.4 What is still model, not proof
- The base flow is taken as U₀e₁. The wake deficit near θ = 0 lowers U_n, so this is conservative. The ∇Ω̄ reaction term ((u·∇)Ω̄, 66's defect ≈ 0.06) and the angular variation of v̄ beyond U₀ (G_A/(νκ²) ≈ 0.13) are not in the operator. They are carried as 66's t←t defect entry 0.1.
- This is float with a converged eigenvalue, not an interval inf-sup. The C-R version is a banded (in m) Hermitian pencil and is certifiable per block, like 56 certinv's Lemma S.
- **Still OPEN (66 §4.4 ii):** the κ^{3/2}-weighted T-row slot constant of ℒ.

## 3. Z₀ / Z₂ with θ_e and all exterior Lip rows

### 3.1 The rescaling (REFEREE 66–67: "only 18 rows 7–8 rescaled, 12's exterior Lip not")
With X_e measured as θ_e‖v‖, every quadratic monomial with a v-factor scales as follows. 12 Lemma Q′ is exactly these rows: v⊗v, Reynolds stress, and v₀⊗v_k, all in row 7.
- Row 7 (v, v): 2 → 2/θ_e².
- Row 8 (c, v): 2 → 2/θ_e.
- **Row T1** (χF on r ≥ 98, "one sup of a max(n_v², v²)"): 2 → 2max(1, 1/θ_e²). **66 missed this one.**

For a weighted-ℓ² exterior (§3.4), rows 7 and T1 also carry the algebra constant C_s = sup_k(Σ_j w_k²/(w_j²w_{k−j}²))^{½}, which is 2.14 at s = 1 and 2.89 at s = ¾. Row 8 does not, because h_Ω is a scalar.

### 3.2 The harmonic bookkeeping of the Lip rows [PROVED as bookkeeping]
Output harmonic k is weighted (1+|k|) ≤ (1+|j|)(1+|l|). The tail is ℓ²_k, and the core n_v is ℓ¹_k(1+|k|).
- (J,t): factor W_K = (Σ_{|l|<K}(1+|l|)²)^{½} (822 at K = 100), with Λ_R(j+l) ≤ Λ_R(0).
- (c,t): (Σ((1+|k|)c_ct(k))²)^{½}, with c_ct from route (ii) divided by Ω. Route (ii) removes the |k|.
- (t,t): factor W_K².

66 used per-harmonic factors: 1 for (J,t), and √(2K) for (t,t) where 2K−1 is needed even without the weight.

### 3.3 Scan (`a1b_z0z2.log`; Λ = 4; consistent GP-E baseline; θ_e ∈ [1e-3, 1], θ_T, σ_b scanned)

| run | C_TA | Lip (J,t)+(c,t) / (t,t) | θ_e*, θ_T* | Z₀ | Z₂ | target |
|---|---|---|---|---|---|---|
| R0 = 66 S2 re-run (rows 7–8 only) | 121 | 3.73e3 / 484 | 0.1, 13.3 | 0.92 | 3.28e7 | 2.47e-15 |
| **R1 + full exterior Lip (7, 8, T1)** | 121 | same | 0.1, 13.3 | 0.92 | 4.07e7 | **1.99e-15** |
| R2 R1 + real-annulus C_hm = 127.8 | 121 | same | same | 0.92 | 4.07e7 | 1.99e-15 (A_TT not binding) |
| **R2b R2 with route (ii) at k = 0** | 67.7 | same | 0.1, 10 | 0.80 | 3.35e7 | **1.99e-14** |
| R3 per-harmonic sup_k(1+\|k\|)C_TA(k), no ℓ²→ℓ¹ | 944 | 66 rows | 0.056, 42 | 1.44 | — | FAIL |
| **R4 12's ℓ¹(1+\|k\|) exterior, full bookkeeping, K_T = 100** | 8.79e3 | 1.22e5 / 2.31e7 | 0.032, 100 | **2.78** | 3.2e9 | **FAIL** |
| R5 R4 with C_TA → 0 (cycle cut) | 0 | same | 1, 5.6 | 0.71 | 1.27e10 | 1.9e-16 |
| R6 weighted-ℓ², s = 1 (C_s = 2.14) | 944 | 1.39e4 / 2.81e6 | 0.056, 42 | 1.44 | — | FAIL |
| R7 R6 with C_TA → 0 | 0 | same | 1, 5.6 | 0.71 | 1.55e9 | 1.6e-15 |
| R8 weighted-ℓ², s = ¾ (C_s = 2.89) | 298 | 4.39e3 / 3.08e5 | 0.056, 24 | 1.07 | — | FAIL |
| R9 R8 with C_TA → 0 | 0 | same | 1, 5.6 | 0.71 | 1.83e8 | **1.3e-14** |

Perron root of 66's 4×4 block matrix (optimal diagonal scaling of all of c, t, g, e):
- C_TA = 0: 0.636.
- 67.7 (route (ii), k = 0): 0.683.
- 944: 0.877.
- 1902: 0.971.
- **2.30e3: 1.0.**
- 8.79e3: 1.26.
- 2.91e4: 1.59.

64's assembler scales only θ_T and θ_e. It has no θ_g, so it fails earlier (R3, R6, R8) than the Perron root does. A θ_g weight is the missing third scaling.

### 3.4 Reading
1. **Item 3 as asked** (θ_e-consistent rows on 66's inputs): 2.47e-15 → 1.99e-15. The T1 row costs 20%. With route (ii) at k = 0 the target improves ×10, to 1.99e-14.
2. **66's per-harmonic C_TA and Lip rows are not the right objects** for 12's exterior norm. The honest R4 fails at Z₀ = 2.78 and Z₂ = 3.2e9. The worst Lip row is (t,t), at 2.3e7/θ_T² (K³).
3. **The lever is the exterior harmonic norm**, not the kernel. With a weighted ℓ² (s = ¾ … 1) exterior, C_TA drops to 3e2–9e2, the Perron root is 0.76–0.88, and the C_TA → 0 targets are 1.6e-15 to 1.3e-14.
   - The cost: the Wiener "coefficient 1" of 12 Lemma Q′ becomes C_s ≈ 2–3 on rows 7 and T1.
   - A_ext is k-diagonal and unaffected.
   - 12 §6.1's summation argument is replaced by sup_k.
   - The x̄-coupling 2‖v̄‖ picks up C_s. It sits inside A as the exact inverse (eps_ext), but must be rechecked.
   - This is a **design decision for the owner** (NORM-a₁ leaf), not taken here.
4. **The placeholder cycle t→e→c→g→t (64 R8) decides** whether any C_TA ≲ 2.3e3 is harmless. It remains the other lever.
5. No valid scenario meets the 1e-12 working target. The best is R2b / R9 at about 2e-14.

## 4. Basis specification (→ `scripts/gal/BASIS_SPEC.md`)
The spec fixes the following, as a function of (|k|, |m|, node or element, q or n) only, so it is Fix(S)- and reality-invariant:
- **LIFT** = the three r = 100 vertex functions of every mode (two at m = 0), on a thin last element [100 − 1/128, 100] (supp ∩ A = ∅). |m| > M_far is the analytic sector of §2.
- **CORE** = bubbles n < n₀,e with |m| ≤ M_e; nodal functions with |m| ≤ max(adjacent M_e); ψ_rr(1) iff |m| ≤ M_w = 263 **(MB)**; plus **the m = 0 flux dof ψ₀(100), free and with its own Stokes row** (59's ψ₀(100) = 0 dropped).
- **TAIL** = everything else at |k| < K_E, and E at |k| ≥ K_E.
- Global M = 603 except on the wall element, so the r = 1.5 nodal functions of modes 264 … 603 are CORE (71 T6 clamping, N71-2).
- **Rows:** the Stokes pairing everywhere. The c-row is the Stokes pairing with ℓ₂ (b ≠ 0 in P0). The m ≠ 0 q = 0, 1 rows are the T-row / gal_bc rows A and B. At m = 0 there is one swirl row, and row A is not used. Aℓ₀ and Aℓ₁ are never used as tests.
- **Seven tests**, and **departures in the current code:** `gal_bc.boundary_rows` overwrites the m = 0 flux row with row A; `uniform_geometric` has no thin lift element, so the trace functions overlap A; there is no bubble index map.
- x̄ may carry TAIL-class content (67), and it must be reported separately.

## 5. Status table

| item | statement | status |
|---|---|---|
| Λ_R(k), k = 1 … 400 | table §1.3; decreasing; ≤ Λ_R(0) | IND (validated, corrected) |
| Λ_c(k) | 159 → 0.24 | IND |
| Route (ii) identity | T = ∇N∗h + 𝔈_k∗(commutators + χ∇·F_t), all k | **PROVED** |
| C_TA(k), per harmonic | 67.7 (k = 0) → 5.2 (k = 400) at Λ = 4 | IND (plug-ins v̄, G_A, Λ) |
| ℓ²_k tail → ℓ¹_k(1+\|k\|) exterior | C_TA ~ K^{3/2}: 8.8e3 at K = 100 | bookkeeping **PROVED**; number IND |
| Lip rows | (J,t) 5.7e4, (c,t) 6.5e4, (t,t) 2.3e7 at K = 100 (ℓ¹ exterior) | bookkeeping PROVED; IND |
| Far wake, k = 0 | → 56.72 from below | IND (asymptote derived) |
| Lift inverse, real annulus | 108.7 (U = 1), **127.8 (U = 1.25)**, converged | IND; C-R path §2.4 |
| κ^{3/2} lift T-row slot | — | **OPEN** (unchanged) |
| θ_e rescale incl. T1 | R1 1.99e-15; R2b 1.99e-14 | IND |
| Full bookkeeping, 12's norm | Z₀ = 2.78 | **FAIL** (IND inputs) |
| Weighted-ℓ² exterior option | Perron 0.76–0.88; targets 1.6e-15 to 1.3e-14 with C_TA → 0 | IND; design OPEN |
| Basis spec | BASIS_SPEC.md | DEFINED; 2 code departures flagged |

## 6. Self-referee (adversarial)

- **S1. Is route (ii) really valid at k = 0, where 66 needed Lemma 3′?** The identity λ𝔈∗g + 𝔈∗((∂₁ − νΔ)g) = Pg holds at λ = 0 (the k = 0 Oseen symbol also inverts iξ₁ + ν|ξ|² on P). What makes it work is p̃ = 0 for the tail column and u_t ∈ H². 66 §3.3's rejection was the pressure slot Λ_p ≈ 2.4e3, which does not arise here. The circle measures are handled by Λ_c and a 1-D trace inequality. **Survives.** However, for A·DF (the P-row block) 66 R1's Q_D construction is still needed. Route (ii) only changes the DF column bound.
- **S2. Is Λ_R(k) an upper bound?** No, it is a grid sup. The sup over x uses 19 or 13 angles per radius plus a local refinement. The Plancherel correction charges the missed mass conservatively, but the angular sup is not a branch and bound. At k = 0, 66's grid matched its refinement to 0.1%. Here the argmax sits at R = 100 in every case, with the far rows ≤ 2% of it for k ≥ 4. **IND, as labelled.**
- **S3. Monotonicity in k** is used to fill the uncomputed k by the value at the nearest computed k below. The observed decrease is strict at 10 points, but this is not proved. A non-monotone bump between 128 and 256 would change C_TA at the 10% level at most, because the aggregate is dominated by the Laplace term Λ_h/Λ².
- **S4. Is the ℓ²→ℓ¹ cost real, or an artefact of Cauchy–Schwarz?** It is sharp. The tail direction u_{t,k} ∝ (1+|k|)C_TA(k)·e_k, with e_k the per-k extremiser, attains it, provided the per-k extremisers exist, which they do up to the grid sup. The cost is a property of the norm pair (47 ℓ²_k, 12 ℓ¹_k(1+|k|)), not of the estimate. 47 R4 flagged the same mismatch at the GP rows (C_t = 123). **Survives, and it is the main finding.**
- **S5. Do the K_T = 100 and Λ = 4 plug-ins drive the verdict?** With K = 26 the ℓ¹ C_TA is 2.34e3, still at the Perron edge. Λ = 6.03 halves it. The conclusion (12's norm plus the ℓ² tail fails unless the cycle is cut) holds for every K ≥ 26.
- **S6. The lift model** has no ∇Ω̄ term and uses U₀e₁. The frozen worst case and the coupled value agree to 3%, so a modest U-profile error moves C_hm proportionally. 127.8 uses U_max = 1.25, a plug-in.
  - The inner taper is an artefact, but it is placed where the sector's fields are ≤ e^{−6}.
  - H⁻¹₀ is conservative.
- **S7. 64's assembler without θ_g.** Its Z₀ is a row-sum maximum under two scalings. It is not the Perron root, so R3, R6 and R8 "FAIL" in the assembler while the Perron root is < 1. Adding θ_g would change the targets, but not the R4 verdict (Perron 1.26 at K = 100).
- **S8. The weighted-ℓ² option is not free.** Products of core (ℓ¹-type n_v) with exterior fields, 12's inverse summation, and 07/17's Wiener-weight arguments (17 R(iv)) must all be re-read. C_s at s close to ½ blows up (≈ 10 at s = 0.51), so s ∈ [¾, 1] is the useful range. This is flagged as a decision.
- **S9. BASIS_SPEC vs code.** Two concrete conflicts are found (the m = 0 flux row in `gal_bc`, and the missing thin lift element). The spec is not tested against 34's certinv code; (MB) was confirmed structurally against `gal_basis`, where only node 0 q = 2 has ω(1) ≠ 0.

## 7. For the ledger (not edited; the owner applies)
- **A1 (66) → PARTIALLY ADVANCED; a new structural item OPEN.**
  - The k ≠ 0 Lemma 3′ constants are computed (IND).
  - Route (ii) (λ-free T-row image of the tail) is PROVED, which lowers C_TA(0) from 121 to 67.7.
  - The real-annulus lift inverse is 108.7 / 127.8 (IND).
  - The k = 0 far wake saturates at 56.7.
  - θ_e now rescales the full exterior Lip, including T1 (1.99e-15, or 1.99e-14 with route (ii)).
- **NEW OPEN, and blocking:** the norm mismatch between the ℓ²_k tail and the ℓ¹_k(1+|k|) exterior. It costs K^{3/2} in C_TA and K³ in the (t,t) row, and gives Z₀ = 2.78 at K = 100.
  - Options: a weighted-ℓ² exterior (s ∈ [¾, 1], C_s ≈ 2–3), and/or deriving 64 R8's cycle entries.
  - Also: add θ_g to 64's assembler.
- **66 corrections:**
  - (J,t) and (t,t) omitted the ℓ²→ℓ¹ factor.
  - C_hm = 127.8, replacing 111.6.
  - The lift inverse is δ-independent, because the D-space is T ⊕ span ℓ₂; δ < 1 is the only hard constraint.
- **gal (77):** apply BASIS_SPEC §6 (m = 0 flux row in `gal_bc`; thin lift element; bubble index map).
- **P10-2:** U_n at r = 100 (it sets C_hm), in addition to 66's list.
