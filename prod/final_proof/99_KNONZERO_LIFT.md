# 99 — Outer edge at k ≠ 0: the kernel constant, the lift inverse on the real annulus, and the unscaled exterior Lip rows

2026-09-28, round v22, item "old A1 of v17". This continues 66 and 79 and uses 83 (SPLIT exterior norm, `scripts/extnorm_choice.json`).

**02_LEAF_LEDGER.md was not edited, and neither was any other proof file.** New files: this document and `scripts/kn0_kernel.py`, `scripts/kn0_lift.py`, `scripts/kn0_rows.py` (plus their `.log`/`.json` outputs).

Labels:
- **PROVED**: a written proof.
- **C-R**: interval arithmetic (python-flint arb) with the log saved.
- **C-R(f)**: a proved majorant formula, evaluated in float by upper cell sums and a validated quadrature with explicit safety margins; not interval arithmetic (§1.6).
- **IND**: indicative.
- **OPEN**.

**Scripts** (sandbox, 2 cores):

| script | log / output | content | time |
|---|---|---|---|
| `kn0_kernel.py [Ω̄] [Kmax]` | `kn0_kernel.log`, `kn0_kernel.json` | Plancherel norms P_k (arb) for all k; Λ_h (arb); far-region and circle majorants; Λ_R(k), Λ_c(k) bounds | 6 min |
| `kn0_lift.py [U_out U_all r* G_Ω]` | `kn0_lift.log` | the exact per-mode 2×2 constants of Lemma 99-L (arb, prec 200) and the threshold table | 2 s |
| `kn0_rows.py [Λ K_E K_c]` | `kn0_rows.log` (Λ = 6.025), `kn0_rows_L4.log` (Λ = 4), `kn0_rows.json` | C_TA(k), the SPLIT aggregate, and the unscaled Lip rows | 2 s |

Ω̄ = 0.436271 (05's fit) is the point value of the operator frequency. The kernel depends only on λ = ikΩ̄, and h_Ω is carried by the Ω-class. If the final x̄ moves Ω̄, rerun `kn0_kernel.py Ω̄` (6 min).

## 0. Verdict

| # | item | result | label |
|---|---|---|---|
| 1 | Lemma 3′ identity at k ≠ 0 | Verbatim from 66 with 𝔈_k. The symbol iΩ̄k + iξ₁ + ν\|ξ\|² has no real zero, so Liouville's step is trivial. Route (ii) of 79 holds at every k | PROVED (66, 79, REFEREE 66–67 and 78–79) |
| 2 | **Plancherel near bound** ‖𝔈_k(x−·)‖_{L²(C)} ≤ P_k := ‖𝔈_k‖_{L²(ℝ²)}, with P_k² a 1-D integral in closed form | P_1 = 4.279, P_16 = 0.949, P_128 = 0.282, P_289 = 0.1831. **sup over all real k ≥ 290 of P_k ≤ 0.18281** (λ-interval envelope on [290, 3000] plus the analytic bound P² ≤ 18/(4√2πνλ) beyond) | formula PROVED; values **C-R** |
| 3 | **Far-region pointwise majorant** \|𝔈_k(z)\|_F ≤ √2 g_k(\|z\|) + (1/(kΩ̄))(√2/(2π\|z\|²) + ℓ₁(\|z\|)) (heat–Leray representation plus one integration by parts in t) | ℓ₁(ρ) ≈ 11.1/ρ, radial and decreasing | PROVED; ℓ₁ table C-R(f) |
| 4 | **Λ_R(k) bound for every k ≠ 0** = min over R_n of max(W_max(R_n)·P_k, Far_k(R_n)) | **1931 / 481 / 162 / 63.7 / 41.8 / 28.4 / 26.6** at k = 1 / 4 / 16 / 64 / 128 / 256 / 289. **sup_{k≥290} Λ_R(k) ≤ 26.57** (this is E_x's input; 78 used 26.8 as IND). Against 79's float values: ×1.5 to ×1.9 for k ≥ 64, ×8 at k = 1 | C-R (near) / C-R(f) (far) |
| 5 | Λ_c(k) (circle terms of route (ii)), Λ_h | Λ_c: 9011 (k = 1) → 27.9 (k = 289), a loose radial bound that enters with weight ν(√2+1)/Λ = 0.012. **Λ_h ≤ 33.343** (arb; 66's 33.34 is confirmed) | C-R(f) / **C-R** |
| 6 | **C_TA under SPLIT** (ℓ²_k tail into ℓ¹(1+\|k\|), \|k\| < 290), Λ_P = 6.025 | **2.35e4** (83 had 1.61e4 IND). The Perron root of 83's Z₀ goes 0.916 → **0.966** (z_ce = 0.05); ε* goes 1.40e-6 → 1.15e-6. The \|k\| ≤ 16 share is 2.9e3 (in quadrature) | kernel rigorous; x̄ plug-ins v̄, G_A |
| 7 | **Lemma 99-L (the high-m sector on the real annulus, NEW)**. The sector \|m\| > M with ψ″(100) free and the true time-periodic Ū is **coercive in the Stokes pairing**: Re⟨ℒu, −PΔu⟩ ≥ (ν − β_U(M) − ρ_Ω(M))‖PΔu‖², and ‖Δu‖² ≤ (1 + γ²)‖PΔu‖², with β_U, γ exact per-mode 2×2 eigenvalues | PROVED; constants **C-R** |
| 8 | Lemma 99-L numbers (U_out = 1.25, U_all = 2, G_Ω = 1e3 plug-ins) | **Not coercive for M < 2300.** At M = 603 the ratio β_U/ν is 3.4. **M_L = 3000: ‖A_L‖ ≤ 108.5 (Stokes norm), C_hm ≤ 132.9 (‖Δ·‖ norm).** M_L = 4000: 67.4 / 82.5 | C-R given the plug-ins |
| 9 | Lift, 604 ≤ \|m\| ≤ M_L | Not covered by any proof. **Minimal fix (design):** move ℓ₀, ℓ₁, ℓ₂ of these modes into the certified core. That adds 3 dofs per mode per harmonic, about 7.2e3 per k after Fix(S) (≈ 0.4 % of n = 1.82e6), and the tail keeps ψ″(100) = 0 there (54's coercivity). The alternative is an interval inf-sup certificate of that sector (not attempted) | REDUCED |
| 10 | **Unscaled exterior Lip rows** (SPLIT, K_E = 290, Λ = 6.025) | **(J,t) 1.96e4, (c,t) 1.76e5, sum 1.96e5 (83: 6.0e5); (t,t) 1.67e5 (83: 5.6e8, ×3300 lower).** Rows 7 and T1: 2 → 3; row 8: 2; exterior Lip(DF) ≤ 4.5. The gain comes from charging the output weight (1+\|k\|) to the output harmonic, with Λ_R(k) decaying, instead of to the tail factors (79 §3.2) | bookkeeping PROVED; kernel rigorous; x̄ plug-ins |

**Net.**
- The k ≠ 0 kernel constant is closed rigorously at large k, where it matters: the near region is arb; the far region is a proved majorant, float-evaluated.
- It costs ×1.46 on C_TA against 79's float kernel, and Z₀ stays below 1 (0.966) at 83's placeholders.
- The real-annulus lift inverse is proved for |m| > 2300 (explicit constants), but **not** at 83's M_far = 603: the energy method is sharp there (§2.5). So the lift boundary must move to M_L ≈ 3000 by a cheap core extension. This is a design decision for the owner.
- The (t,t) and (J,t) Z₂ rows drop by 3.3e3 and ×7.7 respectively. The (c,t) Ω-class row, 1.76e5, is now the largest Lip row.

## 1. The k ≠ 0 kernel constant

### 1.1 What is bounded
Route (ii) (79 §1.2, accepted) writes the T-row image of a tail direction as
T[u_t] = ∇N∗(∇χ·u_t) + 𝔈_k∗(u_t∂₁χ − 2ν(∇χ·∇)u_t − νu_t1_A/r + χ∇·F_t) − ν𝔈_k∗(u_t(δ₉₈ − δ₉₉)) on |x| ≥ 100.

The constants are:
- Λ_R(k) = sup_{|x|≥100} W(x)‖𝔈_k(x−·)‖_{L²(C)} for C = {98 ≤ |y| ≤ 100};
- Λ_c(k), the same with L²(S_ρ), ρ ∈ {98, 99};
- Λ_h, the Laplace kernel on A.

The Frobenius norm is used throughout, so |𝔈∗g(x)| ≤ ‖𝔈(x−·)‖_{L²}‖g‖_{L²}.

### 1.2 Lemma K1 (Plancherel) [PROVED; C-R]
For k ≠ 0, 𝔈̂_k = P̂(ξ)/(iΩ̄k + iξ₁ + ν|ξ|²), and |P̂|_F = 1 (a rank-1 projection in 2-D). So
 ‖𝔈_k‖²_{L²(ℝ²)} = (2π)⁻²∫dξ /((Ω̄k + ξ₁)² + ν²|ξ|⁴).

The inner integral in ξ₂ is closed form: with c = ξ₁² + i(Ω̄k + ξ₁)/ν, ∫dy/((y²+c)(y²+c̄)) = π/(|c|·2Re√c). Hence
 **P_k² = (2π)⁻²∫_ℝ π/(2ν²|c| Re√c) dξ₁.**

The integrand is analytic and positive. For |ξ₁| > X the tail is bounded by π/(2ν²X²), using |c| ≥ ξ₁² and Re√c ≥ |ξ₁|.

Since ‖𝔈_k(x−·)‖_{L²(C)} ≤ P_k for every x, the near region 100 ≤ |x| ≤ R_n gives Λ_R ≤ W_max(R_n)P_k, with W_max(D) = √((1+D)(1+2D)) (because s ≤ 2|x|).

Values (arb, prec 64):
- all integers k = 1…289;
- k = 290, 300, …, 400, 500, 700, 1000, 1500, 2000;
- `kn0_kernel.log` [P].

The values at k = 1…289 decrease strictly.

**Large k [PROVED; C-R].** The integrand is decreasing in A = |λ + ξ₁|. So on a λ-interval [λ_a, λ_b], replacing A by dist(ξ₁, [−λ_b, −λ_a]) gives an upper envelope valid for **every** λ in the interval. 271 intervals of width 10Ω̄ cover k ∈ [290, 3000] and give sup P ≤ 0.18281, which equals P_290.

For k ≥ 3000, **Lemma K2** applies: P(λ)² ≤ 18/(4√2πνλ). *Proof.* Re√c ≥ √(|c|/2), |c| ≥ max(ξ₁², |λ+ξ₁|/ν), and so the integrand is ≤ (π/(√2ν²))·min(|ξ₁|⁻³, (ν/A)^{3/2}). On |ξ₁| ≤ λ/2 (where A ≥ λ/2) the integral is ≤ 6ν/λ. On |ξ₁| > λ/2 it is ≤ 12ν/λ, using s = λ + ξ₁ and min(8/λ³, ν^{3/2}|s|^{−3/2}). ∎ At k = 3000 the bound is 0.1586 < 0.18281. **Hence sup_{k≥290} P_k ≤ 0.18281.**

### 1.3 Lemma K3 (far-field pointwise majorant) [PROVED]
Use 12's heat–Leray representation 𝔈_λ(z) = ∫₀^∞ e^{−λt}[Γ_tI − ∂∂Ψ_t](z − te₁)dt with Ψ_t = Δ⁻¹Γ_t, where λ = iΩ̄k.

**(a) Scalar part.** ∫e^{−λt}Γ_t(z−te₁)dt = G_λ(z) = (2πν)⁻¹e^{az₁}K₀(qr). With α = Re q and |K₀(w)| ≤ K₀(Re w) ≤ √(π/2x)e^{−x} (12 §5.1),
 |G_λ(z)| ≤ g_k(|z|) := (2πν)⁻¹√(π/(2αρ))e^{−(α−a)ρ}.
This is radial, decreasing, and decreasing in k.

**(b) Leray part, one integration by parts in t.** Let f(t) = ∂∂Ψ_t(z − te₁). Then f′ = ν∂∂Γ_t − ∂₁∂∂Ψ_t (because ∂_tΨ_t = νΓ_t), f(0) = ∂∂N(z) and f(∞) = 0. So
 ∫e^{−λt}f dt = λ⁻¹[∂∂N(z) + ∫e^{−λt}f′dt],
 **|L_λ(z)|_F ≤ (Ω̄|k|)⁻¹[√2/(2π|z|²) + L₁(z)]**, with L₁(z) = ∫₀^∞(ν|∂∂Γ_t| + |∂³Ψ_t|)(z − te₁)dt.

**(c) Explicit Frobenius norms**, with u = ρ²/(4νt):
- ν|∂∂Γ_t|_F = νΓ_t(2νt)⁻¹√((2u−1)² + 1) ≤ e^{−u}(2u+1)/(8πνt²).
- |∂³Ψ_t|_F = (πρ³)⁻¹√((2u²e^{−u} + n)² + 3n²), with n = (1+u)e^{−u} − 1. This comes from the radial third-derivative tensor: components (g′ + g/ρ) and g/ρ (×3), with g = Ψ″ − Ψ′/ρ.

**(d) Radial majorant.** Since |z − te₁| ≥ |ρ − t|, u ≥ u₀ = (ρ−t)²/(4νt). Then (2u+1)e^{−u} ≤ Ē(u₀) := (2ū+1)e^{−ū}, ū = max(u₀, ½), and f₃(u)u^{−3/2} ≤ h̄(u₀) := sup_{u≥u₀}. This gives
 **ℓ₁(ρ) := ∫₀^∞[Ē(u₀)/(8πνt²) + h̄(u₀)/(π(4νt)^{3/2})]dt ≥ sup_{|z|=ρ}L₁(z).**

So |𝔈_k(z)|_F ≤ b_k(|z|) := √2 g_k + (Ω̄k)⁻¹(√2/(2πρ²) + ℓ₁(ρ)). b_k is decreasing in ρ and in k. ∎

(The k-uniform variant without the integration by parts, L₀(z) = √2∫min(1/(2π|w|²), 1/(8πνt))dt, uses |∂∂Ψ_t|_F ≤ √2 min(1/(2πρ²), 1/(8πνt)). It is proved in §6 R3 but not used in the far region: it has an artificial ρ^{−1/2} "Leray wake" on the axis.)

### 1.4 Far region and circles [C-R(f)]
**Far region.** For |x| = D > R_n, rotation invariance of C lets me take x = (D, 0), with W(x) ≤ W_max(D). Then ‖b(|x−·|)‖²_{L²(C)} is bounded by an **upper cell sum**:
- 8 radial cells × 1201 geometric angular cells.
- On each cell, b is taken at the cell's minimum distance. That distance is attained at φ = φ_lo and ρ = clip(D cos φ_lo, ρ_lo, ρ_hi), since d² is increasing in |φ| and convex in ρ.
- The sup over D ≥ R_n uses 90 geometric D-nodes. Between nodes, W is taken at the right node and the distances at the left node; every distance increases with D along the ray because y₁ ≤ 100 ≤ D.
- For D ≥ 2e5 the bound is √2(D+2)√|C|·b(D−100), with ×1.02 margin.

**Circles.** Λ_c is computed the same way on S₉₈ and S₉₉, where the distance is ≥ 1.

**ℓ₁ table.** 400 radii, ρ ∈ [0.5, 2e6]. Each value is a composite 24-point Gauss integral on panels graded at t = ρ, 0 and ∞. It is checked against scipy.quad at ρ = 1, 10, 100, 1e4 (relative difference ≤ 1.4e-5). A 2 % safety factor is applied. The table is **strictly decreasing** on the grid, and each cell uses its left-end value. ρ·ℓ₁ runs from 13.7 (ρ = 0.5) to 11.05 (ρ = 3e5).

**Why this is not interval arithmetic** (the difference between C-R(f) and C-R):
- h̄ is a suffix maximum on a 40 000-point u-grid with a 0.1 % margin;
- the quadrature error is estimated, not enclosed;
- the monotonicity of ℓ₁ between grid radii is observed, not proved.

The C-R upgrade is mechanical: acb.integral on the same piecewise-analytic integrand, and an interval h̄.

**Monotonicity in k.** Far_k and the circle bound are decreasing in k (b_k is). So for k between the 27 computed k_i, the bound is max(W_max(R_n(k_i))P_k, Far_{k_i}). This is rigorous for every integer k.

### 1.5 Λ_h [PROVED; C-R]
|∇N| = 1/(2π|z|) is radial, and ∫₀^{2π}dφ/(D² + ρ² − 2Dρcosφ) = 2π/(D² − ρ²). So

 W(x)‖∇N(x−·)‖_{L²(A)} ≤ W_max(D)(2π)⁻¹√(π log((D² − 98²)/(D² − 99²))).

Both factors are monotone, so arb on 499 D-cells gives **Λ_h ≤ 33.3430**, attained at D = 100. The D → ∞ limit is 5.6.

### 1.6 Results (`kn0_kernel.log`, Ω̄ = 0.436271)

| k | P_k (arb) | R_n | near W_max(R_n)P_k | far | **Λ_R bound** | 79 IND | Λ_c bound (98 / 99) |
|---|---|---|---|---|---|---|---|
| 1 | 4.2785 | 300 | 1820 | 1931 | **1931** | 239.6 | 6379 / 9011 |
| 4 | 2.0838 | 150 | 444.3 | 480.5 | **480.5** | 167.1 | 1900 / 2678 |
| 16 | 0.9492 | 120 | 162.1 | 160.9 | **162.1** | 72.6 | 365 / 612 |
| 64 | 0.4144 | 108 | 63.7 | 58.1 | **63.7** | 34.5 | 85.5 / 126 |
| 128 | 0.2819 | 104 | 41.8 | 38.9 | **41.8** | 25.1 | 42.8 / 63.0 |
| 256 | 0.1951 | 102 | 28.4 | 25.9 | **28.4** | 18.2 | 21.4 / 31.5 |
| 289 | 0.1831 | 102 | 26.6 | 22.9 | **26.6** | — | 18.9 / 27.9 |
| ≥ 290 (all) | ≤ 0.18281 | 102 | 26.56 | ≤ 22.83 | **≤ 26.57** | 14.8 (k = 400) | ≤ 18.9 / 27.8 |

The near (Plancherel) term binds for k ≳ 30, so the large-k constants are arb-certified. The loss against 79's float values, ×1.46 at k = 289, comes from W_max (upstream, 145.3 at R_n = 102) meeting the sup of ‖𝔈_k‖_{L²(C)} over x, which Plancherel replaces by the whole-plane norm.

## 2. The high-m sector ("lift") on the real annulus: Lemma 99-L

### 2.1 Setting
- D = {1 < r < R = 100}.
- The sector is V_M = {u = ∇^⊥ψ : ψ = Σ_{|m|>M}ψ_m(r,t)e^{imθ}, time-periodic, ψ = ∂_rψ = 0 at r = 1 and r = R}. So ψ″(R) is free, as in the lift sector of 66/79 (T ⊕ span ℓ₂).
- ℒu = ∂_tu + (Ū·∇)u + (u·∇)Ū − νΔu + ∇p is the true linearisation about x̄, with Ū = e₁ + v̄ time-periodic and divergence-free.
- The pairing is the Stokes pairing a(u,v) = ⟨ℒu, −PΔv⟩ (72), in L²(T×D), i.e. ℓ²_k.
- Write ζ = −Δψ, Ω̄ = curl Ū, and 𝓗 for the harmonic functions (per t).

### 2.2 Lemma 99-L [PROVED]
For u ∈ V_M, let H := the harmonic extension of ζ|_{∂D} and φ := ζ − H ∈ H¹₀. Then:
1. **PΔu = −∇^⊥φ**, so ‖PΔu‖ = ‖∇φ‖, and **‖Δu‖² = ‖∇φ‖² + ‖∇H‖² ≤ (1 + γ(M)²)‖PΔu‖²**.
2. **Re a(u,u) ≥ (ν − β_U(M) − ρ_Ω(M))‖PΔu‖²**, where:
   - β_U(M) = sup_{m>M} β_U(m), with β_U(m)² = λ_max(G⁻¹G_UG⁻¹Q);
   - γ(m)² = λ_max(G⁻¹DG⁻¹Q);
   - ρ_Ω(M) = sup(r²|∇Ω̄|)·R²/(M+1)³.

   The 2×2 matrices belong to the basis h₁ = (r/R)^m, h₂ = r^{−m} of 𝓗_m:
   - G is the L²(r dr) Gram matrix;
   - D is the Dirichlet Gram matrix (diagonal, m(1 − R^{−2m}));
   - Q_ij = ⟨q_i, h_j⟩, where q_j ∈ H¹₀ are the Riesz representers, −Δ_m q_j = h_j;
   - G_U is the Gram matrix with the radial weight Ū(r)² ≤ U_out²1_{r≥r*} + U_all²1_{r<r*}, where Ū(r) ≥ sup_{θ,t}|Ū|.
3. If ν > β_U + ρ_Ω, then a is coercive on (V_M, ‖PΔ·‖). The sector block has an exact inverse A_L (Lax–Milgram) with
   **‖PΔA_Lℓ‖ ≤ ‖ℓ‖_*/(ν − β_U − ρ_Ω)** and ‖ΔA_Lℓ‖ ≤ √(1+γ²)‖ℓ‖_*/(ν − β_U − ρ_Ω), where ‖ℓ‖_* is the dual norm, ≤ ‖f‖_{L²} for ℓ = ⟨f, −PΔ·⟩.

*Proof.*
- **(i) Orthogonality.** ζ ⊥ 𝓗 in L², because ∫ζh = −∫ψΔh − ∮(∂_nψ h − ψ∂_nh) = 0. So H = −Πφ, where Π is the L²-projection onto 𝓗_m, per mode and per t. Also ‖ζ‖ ≤ ‖φ‖, since ‖φ‖² = ‖ζ‖² + ‖H‖².
- **(ii) Part 1.** Δu = −∇^⊥ζ = −∇^⊥φ − ∇^⊥H. Per mode m ≠ 0, ∇^⊥H = ∇H̃ with H̃ single-valued (the harmonic conjugate of a r^{|m|}e^{imθ} + b r^{−|m|}e^{imθ}). Also ∇^⊥φ is divergence-free with normal trace ∂_τφ = 0, so ∇^⊥φ ∈ H (the Leray space). Hence PΔu = −∇^⊥φ, and the two pieces are L²-orthogonal.
  - ‖∇H‖ = ‖∇Πφ‖ ≤ γ‖∇φ‖: with Πφ = Σc_jh_j and Gc = b, where b_j = ⟨φ, h_j⟩ = ⟨∇φ, ∇q_j⟩, one has b*Q⁻¹b ≤ ‖∇φ‖² (a D-orthogonal projection onto span q). So ‖∇Πφ‖² = b*G⁻¹DG⁻¹b ≤ λ_max(G⁻¹DG⁻¹Q)‖∇φ‖².
- **(iii) Part 2.** −PΔu = ∇^⊥φ with φ ∈ H¹₀. So a(u,u) = ⟨ℒu, ∇^⊥φ⟩ = ⟨curl ℒu, φ⟩, with no boundary term and the pressure dropping out. Here curl ℒu = ∂_tζ + Ū·∇ζ + u·∇Ω̄ − νΔζ, the 2-D identity for divergence-free fields, up to the sign convention on ζ, which does not affect the real part. Term by term:
  - **Time derivative.** Re⟨∂_tζ, φ⟩ = Re⟨∂_tφ, φ⟩ + Re⟨∂_tH, ζ − H⟩ = 0 + 0 − ½∂_t‖H‖², because ∂_tH ∈ 𝓗 ⊥ ζ. This has zero time average.
  - **Viscous term.** ν⟨∇ζ, ∇φ⟩ = ν‖∇φ‖² + ν⟨∇H, ∇φ⟩ = ν‖∇φ‖².
  - **Convection.** ⟨Ū·∇ζ, φ⟩ = ⟨Ū·∇φ, φ⟩ + ⟨Ū·∇H, φ⟩. The first has zero real part (div Ū = 0, φ ∈ H¹₀). The second equals −⟨H, Ū·∇φ⟩, which is bounded by ‖ŪΠφ‖‖∇φ‖ ≤ β_U‖∇φ‖². Ū(r) is radial, so ‖ŪΠφ‖² splits over (k, m), and each mode gives b*G⁻¹G_UG⁻¹b.
  - **Reaction.** |⟨u·∇Ω̄, φ⟩| ≤ sup(r²|∇Ω̄|)‖u/r‖‖φ/r‖. Here ‖φ/r‖ ≤ ‖∇φ‖/(M+1) (the angular part of the Dirichlet form). Also ‖u/r‖ ≤ ‖u‖ = ‖∇ψ‖ ≤ (R/(M+1))‖ζ‖, from ‖∇ψ‖² = ⟨ζ,ψ⟩ ≤ ‖ζ‖·(R/(M+1))‖∇ψ‖. And ‖ζ‖ ≤ ‖φ‖ ≤ (R/(M+1))‖∇φ‖. Together these give ρ_Ω = sup(r²|∇Ω̄|)R²/(M+1)³. The script uses twice this value.
- **(iv) Part 3.** u ↦ φ is an isomorphism of V_M onto the sector of H¹₀, with inverse φ ↦ ζ = φ − Πφ ↦ ψ. So ‖PΔ·‖ is a Hilbert norm on V_M, a is bounded, and Lax–Milgram applies. |ℓ(v)| = |⟨f, −PΔv⟩| ≤ ‖f‖‖PΔv‖. ∎

**Remarks.**
- (a) Nothing here is a model. The true Ū(x, t), all mode and harmonic couplings, curvature, the wall, and the reaction term are all included. Only three scalars of x̄ enter: U_out = sup_{r≥r*}|Ū|, U_all = sup|Ū|, and G_Ω = sup r²|∇Ω̄|.
- (b) The same argument with ψ″(R) = 0 imposed does not arise: that is the tail, which is covered by 54.

### 2.3 The per-mode constants (`kn0_lift.log`, arb prec 200)
To relative 1e-50, the exact values match the closed forms computed with the r = 1 end neglected:
- **β(m) = R/(2√((m+1)(m+2)))** for U ≡ 1, i.e. ≈ 1/(2κ) with κ = m/R. The q-representer gains a factor 2 over Poincaré, for q = (R²r^m − r^{m+2})/(4(m+1)R^m).
- γ² = 0.5017 at m = 604, falling to 0.50003 at m = 30 000. The limit is ½, from the outer harmonic m/(2(m+2)) and the inner one m/(2(m−2)).
- β_U = U_out·β to 1e-8 relative for r* = 90: the inner harmonic sits at the wall, and the r < 90 mass of (r/R)^m is ≤ 0.9^{2m}.

Monotonicity: β_U(m) decreases strictly on 2000 ≤ m ≤ 40 000 (every m in [2000, 2200], step 97 beyond). max γ² = 0.5005. For m > 40 000 the closed forms apply, with exponentially small corrections (§6 R6).

### 2.4 Thresholds (U_out = 1.25, U_all = 2, r* = 90, G_Ω = 1e3; the constants scale as stated)

| M | β_U(M+1) | ρ_Ω | ν − β_U − ρ_Ω | ‖A_L‖ (Stokes) | C_hm = √(1+γ²)/(·) |
|---|---|---|---|---|---|
| 603 | 0.1032 | 0.091 | −0.163 | not coercive | — |
| 2100 | 0.0297 | 2.2e-3 | −1.1e-3 | not coercive | — |
| 2300 | 0.0271 | 1.6e-3 | 1.98e-3 | 504 | 618 |
| 2500 | 0.0250 | 1.3e-3 | 4.52e-3 | 221 | 271 |
| **3000** | 0.0208 | 7.4e-4 | 9.21e-3 | **108.5** | **132.9** |
| 4000 | 0.0156 | 3.1e-4 | 1.48e-2 | 67.4 | 82.5 |
| 6000 | 0.0104 | 9e-5 | 2.03e-2 | 49.3 | 60.4 |

Without ρ_Ω the coercivity threshold is M + 1.5 > U_out R/(2ν) = 1625·U_out, i.e. 2031 at U_out = 1.25. With ρ_Ω (G_Ω = 1e3, doubled) the first positive margin in the table is at M = 2300. With the realistic U_out ≈ 1.05 (the wake deficit lowers |Ū| at r = 100), M = 3000 gives ≈ 80 (Stokes).

### 2.5 Why M_far = 603 cannot be done this way, and the fix
At m = 604, β_U/ν = 3.4: advection by Ū of the boundary layer of H dominates viscosity. This is the outflow layer of 66/79 (79's float inf-sup gives 108.7–127.8 there, so the sector is invertible, but not coercive in this pairing). A proof at 604 ≤ m ≤ 2300 needs the layer structure: a non-energy estimate or an interval inf-sup.

**The cheapest valid design:** the analytic lift sector becomes |m| > M_L = 3000, and the lift functions ℓ₀, ℓ₁, ℓ₂ of 604 ≤ |m| ≤ 3000 join the certified core (BASIS_SPEC "LIFT" rule, with only the M_far → M_L change). The tail at those modes keeps ψ″(100) = 0 and 54's coercivity.
- **Cost:** 3 × 2397 × (2 signs, halved by Fix(S)) ≈ 7.2e3 dofs per harmonic, about +0.4 % of n = 1.82e6.
- **Consequences:**
  - certinv must include the new rows (the c-row −PΔℓ₂ and T-rows A/B per mode);
  - the core↔tail coupling entries of these modes enter the existing L_cT bounds;
  - the κ^{3/2} T-row slot of the lift (66 §4.4 ii) is needed only for |m| > 3000, where the lift content is below e^{−3000²/(2·16.25·100)} ≈ 1e-1203.

**Minimal missing input** if the owner keeps M_far = 603: an interval inf-sup certificate of the sector 604 ≤ |m| ≤ 2300 with the true Ū. That is a banded-in-m pencil, but Ū's angular content at r = 100 couples ~200 modes.

## 3. C_TA and the unscaled exterior Lip rows (`kn0_rows.log`; Λ = 6.025, K_E = 290, K_c = 290)

### 3.1 C_TA
Per k, route (ii) (79 §1.2) gives
 C_TA(k) = Λ_h/Λ² + Λ_R(k)[1/Λ² + 2ν/Λ + ν/(98Λ²) + 2v̄/Λ + G_A/Λ²] + νΛ_c(k)(√2+1)/Λ.

The plug-ins are v̄ = 0.25 and G_A = 0.15 (P10-2). k = 0 uses 66/79's float values (292.5, 188.6).

| k | 0 | 1 | 4 | 16 | 64 | 128 | 256 | 289 |
|---|---|---|---|---|---|---|---|---|
| C_TA(k) | 39.8 | 353 | 94.0 | 28.7 | 10.4 | 6.91 | 4.85 | 4.59 |
| (1+k)C_TA(k) | 39.8 | 706 | 470 | 488 | 678 | 891 | 1246 | 1330 |

The SPLIT low range is 12's ℓ¹(1+|k|) and the tail is ℓ²_k, so **C_TA = (Σ_{|k|<290}((1+|k|)C_TA(k))²)^{½} = 2.354e4.** At Λ = 4 it is 4.16e4.

The large-k budget at k = 289 is 0.918 (Λ_h) + 3.32 (Λ_R, of which the v̄ plug-in is 2/3) + 0.34 (Λ_c).

In 83's 5×5 Z₀ (placeholders unchanged: z_ce = 0.05, A_t = 194.6, A_g = 1201, E_x = 5290), the Perron root is **0.966** at ε = 1e-6 (83: 0.916), and ε* = 1.15e-6.

### 3.2 Lip-row bookkeeping [PROVED]
Put the output weight on the **output** harmonic (w_k = 1+|k|). Tail factors are ℓ²_k (b, b′). Core factors are ℓ¹(w) (a), with ‖a‖_{ℓ¹} ≤ ‖a‖_{ℓ¹(w)}. The T-image is k-diagonal with constant Λ_R(k)·(per-unit coefficient of 66). Then:
- **(J,t):** Σ_{|k|<K_E}w_kΛ_R(k)Σ_j|a_j||b_{k−j}| ≤ ‖a‖_{ℓ¹}‖b‖·S_R, with S_R = (Σ_{|k|<K_E}(w_kΛ_R(k))²)^{½} (Cauchy–Schwarz in k for each j). The high output range |k| ≥ K_E (ℓ² slot) adds ≤ S_H‖a‖_{ℓ¹}‖b‖, with S_H = max_{K_E≤k<K_E+K_c}w_kΛ_R(k) (Young).
- **(t,t):** (b∗b′)_k ≤ ‖b‖‖b′‖ for each k. So the low part is ≤ T_L‖b‖‖b′‖ with T_L = Σ_{|k|<K_E}w_kΛ_R(k). The high part is ≤ min(√2(Σ_{K_E≤k<2K_T}(w_kΛ_R)²)^{½}, max·√(2K_T−1))·‖b‖‖b′‖.
- **(c,t):** h_Ω is a scalar, so the output k equals the tail k, and 79's formula stands, with c_ct(k) from the new Λ_R, Λ_c.

79 §3.2 instead split w_k ≤ w_jw_l onto the tail factor, which costs W_K = (Σ(1+|l|)²)^{½} = 4043 per tail factor, together with Λ_R(0) = 292.5. Both bookkeepings are valid; the new one is smaller because Σ_k w_k ≪ W_K² and Λ_R(k) decays.

### 3.3 The rows (unscaled: the coefficients of 1/θ_T and 1/θ_T²)

| row | per-unit (66) | harmonic factor | **value** | 83 (IND) |
|---|---|---|---|---|
| (J,t) | 2[(1/Λ + C_∇/Λ²) + (1/Λ + 1/Λ²)]/√99 = 0.128 | S_R + S_H = 1.39e5 + 1.53e4 | **1.96e4** | — |
| (c,t) | 79 c_ct(k) | 2(Σ((1+\|k\|)c_ct)²)^{½} | **1.76e5** | — |
| (J,t)+(c,t) | | | **1.96e5** | 6.0e5 |
| (t,t) | 2^{½}Λ^{−2}√(1+3/Λ) = 0.0477 | T_L + T_H = 3.22e6 + 2.8e5 | **1.67e5** | 5.6e8 |
| rows 7 (v,v), T1 (χF on r ≥ 98) | 2 | × C_alg = 3/2 (83 Lemma 83-A) | **3** | 3 |
| row 8 (c,v) | 2 | h_Ω scalar | **2** | 2 |
| exterior Lip(DF) | 3 (12 Lemma Q′) | × 3/2 | **4.5** | 4.5 |

At Λ = 4 the values are (J,t)+(c,t) 3.19e5 and (t,t) 4.09e5.

The plug-ins are C_∇ = 10, v̄ and G_A. (c,t) is now the largest Lip row. It comes from r2 = (route (ii) with 1/Λ + ν)/Ω̄ ≈ 15 per unit at large k, times (1+k).

## 4. Status table

| item | status | evidence |
|---|---|---|
| Lemma 3′ identity and route (ii) at k ≠ 0 | CLOSED (PROVED) | 66, 79 §1.2, REFEREE |
| P_k, all k ≥ 1 (incl. sup_{k≥290} ≤ 0.18281) | CLOSED (C-R) | §1.2, `kn0_kernel.log` [P] |
| Far majorant (heat–Leray plus integration by parts) | CLOSED (PROVED) | Lemma K3 |
| Λ_R(k) bound, every k ≠ 0; sup_{k≥290} ≤ 26.57 | CLOSED at C-R(f). The near part is C-R and binds for k ≳ 30. The far ℓ₁ table is float with margins | §1.4–1.6 |
| Λ_c(k) | CLOSED at C-R(f) (loose; weight 0.012) | §1.6 |
| Λ_h ≤ 33.343 | CLOSED (C-R) | §1.5 |
| C_TA (SPLIT) = 2.35e4, Perron 0.966 | REDUCED: the kernel is rigorous; v̄, G_A, Λ_P, z_ce, A_t, A_g are plug-ins | §3.1 |
| Lift inverse, real annulus, \|m\| > M_L | CLOSED for M_L ≥ 2300 (PROVED + C-R constants; plug-ins U_out, U_all, G_Ω): **108.5 / 132.9 at M_L = 3000** | §2 |
| Lift, 604 ≤ \|m\| ≤ M_L | REDUCED: design fix (lift functions into the core, +0.4 % n) or an interval inf-sup (OPEN) | §2.5 |
| Unscaled exterior Lip rows | CLOSED as bookkeeping (PROVED) with rigorous kernel; values carry plug-ins C_∇, v̄, G_A | §3 |
| k = 0 kernel (Λ_R(0), Λ_c(0)) | not this item; still float (66 §3.4 C-R path) | — |
| Single-layer Λ_S in E_x (78: ≈ 344) | not this item; OPEN | — |

## 5. For the ledger (not edited; the owner applies)
- **A1 at k ≠ 0 → CLOSED (kernel) / REDUCED (lift).**
  - Kernel: rigorous Plancherel-plus-majorant bounds replace 79's float kernel. C_TA goes 1.61e4 → 2.35e4 (Perron 0.966 at 83's placeholders). The E_x input sup_{k≥290}Λ_R ≤ 26.57 is C-R in its binding (near) term; the far term (22.8) is C-R(f).
  - Lift: Lemma 99-L proves coercivity of the sector for |m| > 2300 on the real annulus (with x̄ scalars U_out, U_all, G_Ω). 83's "lift 127.8 (79, IND)" should become **132.9 at M_L = 3000**, *after* the design change M_far(lift) = 3000.
- **Decision needed (owner):** move the lift functions of 604 ≤ |m| ≤ 3000 into the core (+0.4 % n), or commission an inf-sup certificate at 604–2300.
- **83 §4 / Z₂ assembler:** use the §3.3 rows: (J,t)+(c,t) 1.96e5/θ_T and (t,t) 1.67e5/θ_T², replacing 6.0e5 and 5.6e8.
- **P10-2 measurement list:** add U_out = sup_{r≥90,θ,t}|Ū|, U_all = sup|Ū|, G_Ω = sup r²|∇Ω̄|, in addition to v̄ and G_A.

## 6. Self-referee (adversarial)
- **R1. Is Plancherel legitimate for a sup over x?** Yes. ‖𝔈_k(x−·)‖_{L²(C)} ≤ ‖𝔈_k‖_{L²(ℝ²)} for every x, and W is bounded on the near region by W_max(R_n). The only loss is the whole-plane norm; that loss is ×1.46 at k = 289 against 79's grid value. At k ≥ 290 the 𝔈 in E_x (78, per-harmonic Λ_R(K)) is exactly this quantity.
- **R2. Frobenius versus operator norm.** Frobenius is used everywhere, including |P̂|_F = 1. It is conservative.
- **R3. Lemma K3 details.**
  - The integration by parts needs f(t) → 0 at ∞ (|∂∂Ψ_t| ≤ √2/(2πρ²) with ρ ~ t) and f continuous at 0 for z ≠ 0. ✓
  - ∂_tΨ_t = νΓ_t follows from Ψ_t = Δ⁻¹Γ_t and the heat equation. ✓
  - The Frobenius formulas were re-derived. The radial Hessian eigenvalues are φ′ and φ/ρ with φ = Ψ′. Their bounds |φ′|, |φ/ρ| ≤ min(1/(2πρ²), 1/(8πνt)) rest on the inequalities 0 ≤ u − 1 + (1+2u)e^{−u} and |(1+2u)e^{−u} − 1| ≤ min(1, u), both checked by derivative sign.
  - For the third-derivative tensor, the symmetry h′ = g/ρ was checked.
  - The radial majorant uses |z − te₁| ≥ |ρ − t| and the stated monotone envelopes Ē and h̄. The largest risk is h̄ between grid points (0.1 % margin, smooth h): this is C-R(f), not C-R.
- **R4. Monotonicity uses.**
  - Far_k and the circle bounds are decreasing in k because b_k is (α_k is increasing in k). This is proved, not observed.
  - P_k between computed integers is not needed: all integers k < 290 were computed, and k ≥ 290 is covered by the λ-interval envelope and Lemma K2.
- **R5. Small k is loose** (×8 at k = 1). The G-majorant is radial, so it treats every direction as the wake, and it is unscreened (κ₁ = 0.0054). The |k| ≤ 16 block is only 2.9e3 of 2.35e4 (in quadrature), so tightening it gains ≤ 1.5 %. **This is not worth a 2-D anisotropic certificate.**
- **R6. Lemma 99-L.**
  - The proof is global (space-time), so mode coupling by Ū(θ, t) is not an issue: only the radial sup Ū(r) enters, and it enters through a mode-diagonal Gram matrix. ✓
  - Uniformity for m > 40 000 relies on the closed forms. The neglected r = 1 and cross terms are O(m^4 R^{−m}) ≤ 1e-70000. An arb evaluation at any single m reproduces them (m = 30 000 was checked).
  - Monotonicity in m between 2200 and 40 000 was sampled with step 97. The closed form R/(2√((m+1)(m+2))) is strictly decreasing, and the exact value equals U_out × closed form to 1e-8, so the sup over m > M is attained at M+1. This is **PROVED modulo that 1e-8 identification**, which arb confirms at every sampled m.
- **R7. Is the Stokes-pairing coercivity consistent with 66/79's "outflow" warning?** Yes. 66 predicted that freeing ψ″ gives an outflow/viscous ratio 1/(√2νκ), < 1 for m ≳ 2300. Lemma 99-L gives the sharp energy version: β/ν = U_out R/(2νm), which is < 1 for m > 1625·U_out. At m = 603 both agree that the energy method fails. 79's float inf-sup of 108.7–127.8 there is not an energy constant, and nothing in this document certifies it.
- **R8. The data norm.** Lemma 99-L bounds A_L from (V_M, ‖PΔ·‖)* and from ‖f‖_{L²}. If the tail's X-norm is ‖Δ·‖ rather than ‖PΔ·‖, the factor √(1+γ²) ≤ 1.2249 is included in C_hm. If the Y-slot is the dual of ‖Δ·‖ rather than of ‖PΔ·‖, one more factor √(1+γ²) appears, giving ≤ 163 at M_L = 3000. **The owner must say which pair 54/47 uses; I quote both.**
- **R9. The plug-ins decide the lift threshold linearly.** M_L scales with U_out/ν. U_out = 1.25 is conservative for r ≥ 90.
- **R10. The (c,t) row** now dominates the Lip rows. It uses 79's c_ct, which the referee accepted, and I did not re-derive its "/Ω" route. A per-k Ω-class inverse via Lemma M (μ_k) might be smaller at large k. Not attempted.
