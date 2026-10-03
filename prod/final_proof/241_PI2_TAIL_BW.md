# 241. Π-leakage: the m-tail proved and the finite part in arb; the B_w part of E_ce under X_A, replaced by the K-split leakage

> **2026-10-01 — v67: production BC is DTN (309); 0F statements superseded.**

Inputs: 230 (+ Referee 230/231), 231 (X_A, U♭, Lemma W′), 182 §2/§7 + ledger v31 (c_χ), 222 §1.2–1.4, 209 §1–2 (G3, Λ tables),
gal/BASIS_SPEC.md (R-100, flux dof), usup209_pol_k16_1_100.json (per-cell Λ₀, Λ₀′; 164 label).
New scripts (scripts/): `leak241_arb.py` (python-flint arb, closed forms; m = 0 exact ‖Π₁‖, m = 1..20 all constants, the analytic
m-tail; `python3 leak241_arb.py 20 600`, < 1 s), `sweep241.py` (sweep231 case A + c₁ on the ring part + the K-split leakage
term; `OMP_NUM_THREADS=1 python3 sweep241.py 0.4355`, 6 s).

## 0. Verdict
| item | status |
|---|---|
| Edge convention (Referee 230 flag: 0F vs 0Z) | **SETTLED: 0F.** BASIS_SPEC R-100: m = 0 keeps the flux dof ψ₀(100) free with ψ₀′ = ψ₀″ = 0, so V(R₂) = 0 with the flux free. m ≠ 0 is clamped (ψ = ψ_r = 0). This is exactly 230's "0F / m ≥ 1 Dirichlet". The 0Z value 5.52 does not apply. Caveat: `gal_bc` currently departs from the spec at m = 0 (BASIS_SPEC §6); that is a code fix, not a norm question |
| (1a) m-tail, \|m\| ≥ 21 | **PROVED** (§1.2): ‖Π₂‖_m ≤ (1 + ε_m)(24/28.9)^{\|m\|−1}, with ε_m ≤ 0.0170 decreasing. So ‖Π₂‖_m ≤ 0.02475, ‖Π₁‖_m ≤ 1.0248, and the e-row coefficient is ≤ 0.00970. Valid for both R₂-edges |
| (1b) finite part 0 ≤ m ≤ 20 | **CLOSED (arb)**: every κ_m, g_m (exact) and ‖Π₂‖_m. **‖Π₁‖₀ is exact in closed form** (2×2 quotient problem). ‖Π₁‖_m for m ≥ 1 is an upper bound |
| **c₁ = sup_m ‖Π₁‖_m (S₂-data, Y_c)** | **1.34236 (0F), CLOSED (rigorous)**; 1.40899 for the free edge (m = 0 only). Attained at m = 0; m ≥ 1 ≤ 1.2071. FD's 1.3415 was 0.06 % low |
| sup_m ‖Π₂‖_m, e-row coefficient | 1.49615, and **0.18515 λ_𝒪** (both at m = 0, 0F): **CLOSED (rigorous)** |
| (2) B_w part of E_ce under X_A | **B_w ≡ 0 on the tail \|k\| ≥ K: PROVED** (231). But the term is **not removed for free**. It is replaced by the **K-split leakage** z_K = χ₂(1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ], same support [ρ₀, ρ_b], with coefficients Λ₀ = 0.8837 / Λ₀′ = 0.9070 in place of sup\|U−e₁\| = 2.43 / 2.55 (§2). **REDUCED** |
| Π-split of z_K | 230 §5 applied c_χ to a Y_c norm, but c_χ (182) is an **L²→L²** constant. Norm-consistent route: ‖Π₁z_K‖_{Y_c} ≤ Λ(1, ρ_b)·c_χ‖z_K‖_{L²} = 249.5‖z_K‖_{L²}. RIGOROUS but lossy. A sharper per-mode constant is a 1-D lever, not done |
| **Exterior threshold x·y ≤ 2.5** | **2.13·10⁶ (W2) / 3.11·10⁶ (W0)**, using rigorous-route constants (float evaluation, pol_k16 Λ stand-ins) — **REDUCED**. Without the leakage split loss: 9.15·10⁵ / 1.40·10⁶ (reference only). Referee 230's fallback was 1.24·10⁷ / 1.98·10⁷, so this is ×6 better |

## 1. Item 1 — per-mode constants, all m

### 1.1 Finite part in arb (leak241_arb.py, 600 bits)
The script uses closed forms throughout:
- Ramp integrals use t = log(r/ρ_a)/L, which turns every integrand into poly(t)·e^{at}; each has an exact antiderivative (poly-exp algebra in arb).
- Biharmonic extension energies use an arb 4×4 solve plus closed-form ∫r^p.
- g_m (m ≥ 1) is the **exact** dual norm, computed as dist_{L²(D₂)}(χ̃₂r^{−m}, span{r^{±m}}) (2×2 Gram in arb).

| m | κ_m | g_m (exact) | ‖Π₂‖_m | ‖Π₁‖_m | κ_m·loc_m |
|---|---|---|---|---|---|
| 0, 0F | 0.0288365 | 51.88378 | **1.496148** | **1.342359 (exact)** | **0.185148** |
| 0, free | 0.0277069 | 57.67827 | 1.598085 | 1.408994 (exact) | 0.177895 |
| 1 | 0.612827 | 1.373076 | 0.841457 | ≤ 1.207016 | 0.175927 |
| 2 | 15.25543 | 0.0437925 | 0.668073 | ≤ 1.133896 | 0.138791 |
| 3 | 465.889 | 1.14775e-3 | 0.534723 | ≤ 1.135941 | 0.134645 |
| 4 / 5 / 8 | | | 0.40733 / 0.30552 / 0.12895 | ≤ 1.1247 / 1.1061 / 1.0544 | 0.1245 / 0.1100 / 0.0663 |
| 12 / 16 / 20 | | | 0.042161 / 0.014309 / 0.0050280 | ≤ 1.0197 / 1.0069 / 1.0025 | 0.0300 / 0.0131 / 0.0056 |

Notes:
- Every ball radius is below 1e-7 relative. The values agree with 230's floats to 4–5 digits; 230's g₁ = 1.3721 (FD) is now 1.37308.
- m = 1 crude bound: 2.6603.
- **‖Π₂‖_m is strictly decreasing on 0..20**, as is κ_m·loc_m.

**‖Π₁‖₀ exact (closed form).**
- On S₂-data, Π₁z = z − A(z)g. Hence ‖Π₁‖² = 1 + λ_max of M = −(ab* + ba*) + G·aa* on span{a, b} in the quotient W = H/{v : v|_{S₂} = 0}.
- The pieces are: a = the class of t₀ = 1/(2πr), b = the class of V_g = K⁻¹g, and G = ‖g‖² = g₀².
- With Gram entries α = |a|² = κ₀², β = |b|², γ = ⟨a, b⟩, M acts on coefficients as [[Gα−γ, Gγ−β], [−α, −γ]]. So λ_max = (tr + √(tr² − 4det))/2 with tr = Gα − 2γ and det = γ² − αβ.
- All three entries are closed forms:
  - V_g = C_in(r − 1/r) on [1, ρ_a], because g is supported in [ρ_a, ρ_b] and the Green kernel is u₁(<)u₂(>)/(2πW).
  - β = the energy of C_in u₁ on [1, 24] plus the outer minimal extension B(r ∓ R₂²/r).
  - γ = g(t̂) = B_t∫w u₂, where t̂ is the outer minimal extension of t₀.
- Results: 0F gives α 8.3155e-4, β 1550.6, γ 0.95435 and ‖Π₁‖₀ = 1.342359. The FD value (n = 8000) of 1.3415 converges to it from below.

**m ≥ 1 bound.** β is replaced by G. This is valid because the quotient norm is ≤ the H-norm, and λ_max is increasing in β (det decreases). γ = g(t̂) is again closed form. This gives an **upper bound**; FD gives m = 1 exact 1.0464.

### 1.2 Tail lemma (m ≥ 3; used for \|m\| ≥ 21)
**Lemma 241-T.** For m ≥ 3 and the clamped edge,
  κ_m ≤ √((m−1)/π)·24^{m−1}(1 + ε_m),  g_m ≤ √(π/(m−1))·ρ_a^{1−m},  loc_m ≤ √(2π/m)(1.5/L)ρ_a^{−m},
so **‖Π₂‖_m ≤ (1+ε_m)(24/ρ_a)^{m−1}** and **κ_m loc_m ≤ (1+ε_m)(1.5√2/(Lρ_a))(24/ρ_a)^{m−1}**, with ε_m explicit and decreasing.

*Proof.* The argument builds an admissible η (so κ_m ≤ ‖Δ_mη‖) and uses Δ_mφ_m = 0 on S₂.
- **Outer part.** On [24, ∞), take the decaying biharmonic η_o = αr^{−m} + βr^{2−m}, C¹-matched to φ_m at s = 24:
  - This gives β = s^{2m−2}/(4π) **exactly**, since sφ′ + mφ = s^m/(2π), and \|α\| ≤ s^{2m}/(4π).
  - Δ_m r^{2−m} = 4(1−m)r^{−m}, so the energy on [24, ∞) is 2π·16(m−1)²β²·s^{2−2m}/(2m−2) = **(m−1)s^{2m−2}/π exactly**.
  - Clamp at R₂ = 100: multiply by ζ = 1 − S((r−50)/50), where S is the cubic smoothstep, \|ζ′\| ≤ 0.03 and \|ζ″\| ≤ 0.0024.
  - Δ(η_oζ) = ζΔη_o + [2η_o′ζ′ + η_o(ζ″ + ζ′/r)]. The bracket is bounded pointwise, at r = 50, by (s^{2m}/4π)50^{−m}(1 + 2500/576)(0.0012m + 0.003), then multiplied by √(π·7500).
- **Inner part.** η = φ_m·S((r−10)/10) on [1, 20], which vanishes on [1, 10] (clamped at 1).
  - We have \|φ\| ≤ r^m/(4πm), \|φ′\| ≤ r^{m−1}/(2π), \|ζ′\| ≤ 0.15 and \|ζ″\| ≤ 0.06.
  - So \|Δ_m(φζ)\| ≤ 20^{m−1}(0.3/2π + 1.5/(4πm)), multiplied by √(300π).
  - The C¹ junctions at 20 and 24 give η ∈ H².
- **g_m bound.** g_m ≤ ‖χ̃₂r^{−m}‖ ≤ (2π∫_{ρ_a}^∞r^{1−2m})^{1/2}.
- **loc_m bound.** Use χ̃₂′ ≤ 1.5/(rL).
- **Combining.** ε_m = (inner + cut)/√E_o = c₁′(20/24)^{m−1}(0.0477 + 0.119/m)/√(m−1) + c₂′(24/50)^m(0.0012m + 0.0036)/√(m−1). Both terms decrease for m ≥ 3. ∎

Free edge at R₂ (m ≠ 0): the admissible set is larger, so κ decreases. g gains the boundary term, which is at most √(2π log R₂)·R₂^{1−m}; this uses the trace bound ‖v‖²_{∂B_R} ≤ R log R‖∇v‖², valid since v(1) = 0.

Arb evaluation (`tail()`):

| m | 20 | 21 | 25 | 30 | 40 | 100 |
|---|---|---|---|---|---|---|
| ε_m | 0.0210 | **0.0170** | 7.3e-3 | 2.6e-3 | 3.6e-4 | 3.9e-9 |
| ‖Π₂‖_m ≤ | 0.0299 (exact 0.00503) | **0.02475** | 0.01166 | 4.58e-3 | 7.13e-4 | 1.03e-8 |
| κ loc ≤ | 0.0117 | **0.00969** | 4.6e-3 | 1.8e-3 | 2.8e-4 | 4.1e-9 |

The free-edge variant is identical to 4 digits for m ≥ 10.

**Consequence (CLOSED, rigorous).** Combining arb on 0..20, the lemma on \|m\| ≥ 21, and \|m\| symmetry:
- **sup_m ‖Π₂‖_m = 1.496148** (m = 0).
- **sup_m ‖Π₁‖_m = c₁ = 1.342359** (m = 0, 0F; the triangle 1 + ‖Π₂‖ is not needed).
- **e-row coefficient 0.185148**.
- Both 230 "IND" labels and the Referee's "no c₁ is certified" are resolved. The sup is attained at m = 0 and **the m-tail is proved**, not just checked to 20.

## 2. Item 2 — the B_w part on [ρ₀, ρ_b] under X_A

### 2.1 What X_A actually removes
- The Galerkin core, the exterior Oseen-e₁ X (\|k\| < K) and the tail X_A = (Q L_A Q)⁻¹ (\|k\| ≥ K, 231) are glued at the harmonic cut K.
- On r ≥ 1, L = L_A (U♭ = U there), so for u₂ = X_A(QΠ₂y):
  L u₂ = Q L_A Q u₂ + (1−Q)L_A Q u₂ = QΠ₂y − ∇p₂ + **(1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ]**, with Ũ = Σ_{j≠0}U_je^{ijτ}.
  U₀ maps k → k and ∇p is a gradient, so neither leaks.
- Hence in E_ce (and E_ee), **χ₂B_wu₂ → z_K := χ₂(1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ]**.
  - Its support is the same, [ρ₀, ρ_b] for E_ce and r ≥ ρ_a for E_ee.
  - Its harmonics land in [K−J, K): tail data produces an output in the low band.
  - This is the "mode-splitting leakage at K" of Referee 231, and the same object as 209's Ê coupling.
- **B_w ≡ 0 therefore does not delete the term; it replaces the full coefficient U − e₁ by its τ-oscillating part.**
- For \|k\| < K, X is still Oseen-e₁, so the full B_w remains in the low band. That band is items 9/11 (measured blocks), not this threshold.

### 2.2 Size
- Pointwise Schur in x (Lemma W′ proof with no weights; row sum ≤ Σ_{j≠0}\|V_j(x)\|) gives
  **‖z_K‖_{L²([ρ₀,ρ_b])} ≤ Λ₀‖∇u₂‖ + Λ₀′‖u₂‖ ≤ Λ₀K^{−1/2}Y + Λ₀′T/K**,
  where Λ₀ = sup_x Σ_{j≠0}\|U_j\| and Λ₀′ = sup_x Σ_{j≠0}\|∇U_j\|_op on [20, 34.7].
- From the per-cell usup209 json (pol_k16, 164 label; the max over cells majorises the pointwise sum), max over the 162 cells meeting [20, 34.7]: **Λ₀ ≤ 0.8837, Λ₀′ ≤ 0.9070**. The max sits in S₂. On [28.9, 100] the values are 0.6507 / 0.5520.
- Case B's T4 (231) had 2.43 / 2.5508. The coefficient is ×2.8 smaller, but it is **not zero**.

### 2.3 Π-split of z_K (norm-consistent)
- The support overlaps the ramp, so 230's rank-one S₂ structure is unavailable, and the m-tail no longer decays: data touch ρ_a.
- **Correction to 230 §5.** c_χ (182: sup‖∇(χ̃ψ)‖/‖∇ψ‖) bounds Π_i **in L²**, not in Y_c.
- Valid route: Π₁z_K is supported in r ≤ ρ_b, so ‖Π₁z_K‖_{Y_c} ≤ Λ(1, ρ_b)‖Π₁z_K‖_{L²} ≤ Λ(1, ρ_b)·c_χ‖z_K‖_{L²}.
  - Λ(1, ρ_b)² = [r²(2log r − 1)/4]₁^{34.7} (log-Poincaré, v(1) = 0), so Λ = 42.83.
  - With c_χ = 5.8239 (m = 0, ledger v31), **the factor is 249.5**.
- Reference without the split (Λ_A[20, 34.7] = 36.54 alone; not a bound on the Ŷ-size) gives factor 36.5.
- The gap between the two is the lever: an S-specific L²→Y_c Π₁ constant for data on [20, 34.7]. This is a per-mode 1-D problem like §1.1. **Not done.**
- e-row: θ‖Π₂z_K‖_{Y_e}. The local slot is ≤ λ_𝒪c_χ‖z_K‖_{L²}. The flux/Ω-class slots are not evaluated (REDUCED).
- E_ee analogue (r ≥ ρ_a): Λ₀ 0.65 on [28.9, 100], 0.174 on [100, 200], and the street beyond 200 is OPEN (only S1–S3 finiteness needed).
  - It decays like K^{−1/2}: per unit B, ‖z_K‖_{L²} ≈ 6·10⁻³ at K = 10⁶. Compare case B's w_ee ≈ 20–30, which does not decay.
  - Its Y_e-norm constant is not evaluated.

### 2.4 Net E_ce and threshold (sweep241.py; case A coefficients, Ω = 0.4355, pol_k16 core; float δ₀-grid, IND)
x = c₁·(T1+T2+T3) + f_split·‖z_K‖_{L²}

| K | 120 | 7680 | 1.23·10⁵ | 10⁶ | 10⁷ | 10⁸ |
|---|---|---|---|---|---|---|
| ring, c₁ = 1.3424 | 153.7 | 8.99 | 3.687 | 2.092 | 1.158 | 0.648 |
| z_K, f = 249.5 (rigorous route) | 463 | 23.4 | 5.53 | 1.92 | 0.603 | 0.191 |
| z_K share | 75 % | 72 % | 60 % | 48 % | 34 % | 23 % |
| z_K, f = 36.5 (no split, ref.) | 67.8 | 3.43 | 0.81 | 0.281 | 0.088 | 0.028 |

| variant | x·y ≤ 2.5: W2 / W0 | x·y ≤ 2.0: W2 / W0 |
|---|---|---|
| 231 A (c₁ = 1, no leakage) | 4.118·10⁵ / 6.380·10⁵ | 6.261·10⁵ / 9.765·10⁵ |
| c₁ = 1.3424 only | 7.165·10⁵ / 1.120·10⁶ | 1.096·10⁶ / 1.722·10⁶ |
| c₁ + z_K, no split (ref.) | 9.148·10⁵ / 1.402·10⁶ | 1.373·10⁶ / 2.115·10⁶ |
| **c₁ + z_K, split 249.5 (rigorous route)** | **2.126·10⁶ / 3.113·10⁶** | **3.051·10⁶ / 4.491·10⁶** |
| Referee 230 fallback (c_χ on everything) | 1.24·10⁷ / 1.98·10⁷ | 1.93·10⁷ / 3.08·10⁷ |

x·y is monotone decreasing on [K*, 10¹⁰] (200 points) in every row. z_K ∝ K^{−1/2} against the ring's K^{−1/4}, so it matters at K* but dies out beyond.

## 3. What remains
- The z_K Π-split constant. The L² route (249.5) costs ×2.3 in K* compared with the no-split reference. **Lever:** a per-mode sup ‖Π₁z‖_{Y_c}/‖z‖_{L²} for z supported in [20, 34.7], which is 1-D and arb-able like §1.1.
- Λ₀ / Λ₀′ on [20, 34.7] are pol_k16 (164 label). **POD** for s1_k16 (orbit npz pod-only):
  `cd scripts; GAL_R=200 OMP_NUM_THREADS=1 ORBIT=<R200.npz> python3 usup209.py 20 34.7`, then read Lam0 and Lam0p as the max over cells.
- The e-row / E_ee Y_e-norm of z_K (flux and Ω-class slots). The street beyond 200 enters only through finiteness.
- The 105 text must state the K-split parametrix (X_A above K, Oseen-e₁ below) and the z_K term; not edited here.
- The low band \|k\| < K keeps the full B_w (Oseen-e₁ X). Items 9/11 remain OPEN on 120 ≤ K < K*, and the band is now wider (K* ≈ 2.1–3.1·10⁶ on the rigorous route).

## 4. Status summary
- Edge convention: 0F confirmed from BASIS_SPEC R-100. **SETTLED.**
- m-tail of ‖Π₂‖, ‖Π₁‖ and the e-row coefficient, \|m\| ≥ 21: **PROVED** (Lemma 241-T, geometric (24/28.9)^{m−1}, ε ≤ 0.017).
- Finite part m ≤ 20: **CLOSED (arb)**. **c₁ = 1.342359**, ‖Π₂‖ ≤ 1.496148, e-row 0.185148 λ_𝒪 (0F). 222 §1.4(i) (S₂ part): **CLOSED.**
- B_w under X_A: removed on the tail (PROVED) and replaced by the K-split leakage z_K with Λ₀ 0.884 / Λ₀′ 0.907. Split constant 249.5 (rigorous route, lossy). **REDUCED.**
- Exterior threshold: **x·y ≤ 2.5 for K ≥ 2.13·10⁶ (W2) / 3.11·10⁶ (W0)** — **REDUCED** (float sweep, pol_k16 Λ and core, S1–S3, z_K e-row). It is 9.1·10⁵ / 1.4·10⁶ if the z_K split constant can be brought to its no-split level.

## Referee 238/239/240/241
Reruns (this container, OMP 1): `c1_240_arb.py 30` → ‖Π₁‖₀ = [1.34235915305 ± 2.4e-12], m=1 ≤ 1.046365533, tail m≥31 ≤ 1.0454542 ✓. `leak241_arb.py 20 600` → m=0 1.3423592, ‖Π₂‖ 1.4961484, loc 0.185148, tail m=21 ε 1.696e-2, Π₂ ≤ 2.475e-2 ✓. `sweep241.py 0.4355` → 2.126e6/3.113e6 (2.5), 3.051e6/4.491e6 (2.0), c₁-only 7.165e5/1.120e6 ✓. arb238/k239 not rerun (≥ 100 s each; numbers taken as printed).

**238.** Lemma 238 identity: the ν∇ω cancellation and λψ = Φ − νω + νH[ω] check line by line; the replacement of Lemma M's λ-term by M + W is exact. Accepted (PROVED), arb values accepted at grid k.
- *Finding 1 (C¹ cut) — CONFIRMED in the chain's norm, but it is a norm-level issue, not a 105 defect.* frozen216/midk225 take data ψ_f ∈ H¹₀ (velocity L²) and measure the **vorticity row** s = curl r in H⁻¹ with scalar H¹₀ test, i.e. the velocity residual at **L²(Leray) level** (the level of 209's G3 tail, ‖u‖ ≤ T/K). With χ = 1 − (3τ²−2τ³), [Δχ] ≠ 0 ⇒ r ∋ νψ[Δχ]δ_{r_i}e_θ-type surface measure: not L², so sup = +∞ exactly as 238 says (m = 0 included, since the level is the same). In **Y_c = velocity H⁻¹** (105/154) the same term pairs to ν[Δχ]∫ψ w on a circle — bounded by the H¹ trace — so the 105 E-terms E_ec/E_ce (and 240/241's ring constants) are finite with a C¹ cut. Cut actually used: 105 does not fix a profile for χ₁, χ₂; frozen216.py and arb238 CUT=3 use smoothstep; 240/241 use χ̃₂ = 3t²−2t³ for the data partition (fine: Π_i needs only χ̃ ∈ W^{2,∞}). **Verdict:** every frozen-ring number of 216/225/226/233/238/239 (N₀, N_g, N₁, N_U, y_S) is a bound on the regular part only; the mid-k chain is **OPEN** until either (a) the solution cuts χ₁, χ₂ are fixed as C² (smootherstep; a free design choice — recommended) and m = 0 (216 y_S, 226, 239) is redone with CUT = 5, or (b) the δ-layer is shown to be absorbed at H⁻¹ level in 211's E(K) pairing (would need 211's Lemma restated in Y_c). CUT=5 costs are real (core N_U 3.01, ext 6.89 at k=120 for m≥1; Riccati Q failed).
- *Finding 2* (core r=100 boundary layer, W ∝ k^{1/4}) accepted: the FD m≥1 sweeps of 225/233 are not upper bounds; bound226's unweighted block sup is incomplete for m≥1. It is caused by the Dirichlet outer wall of the walled core — note it is in the defined problem.
- k-continuum: W sampled only (IND/POD) — agreed.

**239.** DLMF 10.40.10 with ℓ=1: 2|a₁(ν)|/|z|·exp(|ν²−¼|/|z|) gives r₀ = e^{1/4ρ}/4ρ, r₁ = 3e^{3/4ρ}/4ρ ✓; χ(1)=π/2 for π/2≤|ph z|≤π ✓; ph κ = π/4 ✓. Monotonicity-in-x argument is sound (all constants decrease). Lemmas 239.1–239.3, Thm 239.A (3.8758/4.5261, 6.1330/8.0580), 239.B (3.6698/7.9859) accepted as **CLOSED given the arb226 k=∞ values (H3), pol_k16, and the regular-part caveat of 238 finding 1** (arb226's c(∞) values are CUT=3 numbers). (H-mono) must be rechecked for s2_k16/R200.

**240.** Convention: agrees with 241 (BASIS_SPEC R-100: ψ₀ flux free, ψ₀′=ψ₀″=0 ⇒ V(R₂)=0, flux free = 0F; m≠0 clamped). Consistent. Caveat stays: gal_bc departs from spec at m=0 (241) — the certified C must be the spec'd one or c₁ becomes the free-edge 1.40899 (+5%). c₁ = 1.34236 CLOSED. 240's m≥1 (exact ⟨b,b⟩, 1.0464) is sharper than 241's (β→G, 1.2071); both valid, sup at m=0 either way.
- **105 edits: algebra correct but INCOMPLETE/over-stated.** The amendment says "on the tail E_ce = ring part only, E_ee = 0", and makes c₁ the whole tail E_{e→c} factor. 241 §2.1 shows the gluing at K leaves z_K = χ₂(1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ] in E_ce (support [ρ₀,ρ_b]) and in E_ee (r ≥ ρ_a). 105 only says "cost moved to the K-split Q-leakage (209 Ê)". **Required fix to 105 (not done by referee):** state z_K explicitly as a term of E_ce and E_ee on the tail, with Λ₀/Λ₀′ coefficients and the L²→Y_c split factor 249.5; "E_ee = 0 on the tail" must read "E_ee = z_K-part".
- **K*: 240's 1.12e6 (W0) is superseded** — it omits z_K. The applicable threshold is **241's 3.11e6 (W0) / 2.13e6 (W2)** (REDUCED), 1.40e6 only if the split factor is brought to the no-split level.

**241.** Lemma 241-T: outer β = s^{2m−2}/4π and energy (m−1)s^{2m−2}/π check; ε_m decreasing ✓ (rerun). Λ(1,ρ_b)² = [r²(2ln r−1)/4]₁^{34.7} = 1834.5, Λ = 42.83 ✓; ×c_χ 5.8239 = 249.5 ✓. The correction that c_χ is L²→L² (230 §5 misuse) is right. z_K e-row flux/Ω slots and E_ee Y_e norm: not evaluated — REDUCED as stated.

**Status:** 238 PROVED lemma / values regular-part only; 239 CLOSED modulo H3 + cut caveat; 240 c₁ CLOSED, 105 edit needs z_K; 241 REDUCED, K* = 3.11e6 (W0) governs. Mid-k chain: OPEN on cut regularity (decision: C² cuts).
