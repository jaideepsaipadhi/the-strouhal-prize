# 239: k-uniform bounds for N₀, N_g, N_U (m = 0 0F frozen Stokes): Olver majorants, Abel summation, elementary k-cover

**v68 (316): m = 0 constants here are 0F (Dirichlet edge, OUT=D). Under the production DTN/free edge (OUT=N) they rise by ≤ 2.9 % (mid211 FD, k 120…1e5, core and ext). Band D gate rerun with all m = 0 inputs ×1.03: x·y(120) = 1.4049 ≤ 2.0 (margin ×1.22). Arb recompute with an N-edge kernel is still owed; see 316.**

> **2026-10-01 — v67: production BC is DTN (309); 0F statements superseded.**

Inputs:
- 226: Lemma 226 (exact m = 0 structure) and arb226 (bound formulas, k = ∞ main values).
- 225: Lemma K and the y_S cover.
- 211: the definitions of N_g and N_U.
- 233: the band tables.
- The referee items from 225/226: c(k) ≤ c(∞) is observed but not proved; N_U decreasing is observed but not proved; Lemma K needs certified N₀ and N₁.

Setup: ν = 2/65, Ω_lo = 0.4355, pol_k16 weights (gs_sup, usup209). Core is (1, 100), S = [37, 50]. Ext is walled (1, 1000), S = [20, 24].

Notation:
- λ = iΩk, κ = √(λ/ν) = x(1+i), x = √(Ωk/2ν). k = 120 gives x₀ = 29.141.
- t = s − 1, u = xt.

New scripts:
- `scripts/k239.py`: rigorous (arb). It uses **no Bessel evaluations**, only elementary functions, the arb226 k = ∞ main values, and the weight files. `CHECK=1` adds Bessel sanity checks.
- `scripts/bound239.py`: bound226's x·y with the k-uniform constants.

Run: `LAY=core|ext OMP_NUM_THREADS=1 python3 k239.py 120` (≈ 105 s each), then `python3 bound239.py`. Output: scratchpad/d239/{core,ext}.v2.txt.

## 0. Verdict
| item | status |
|---|---|
| Lemma 239.0: Olver majorants for ŷ, Ŷ₀, ŷ′, q̃ = −Ŷ₀(1), uniform in x ≥ x₀, all constants nonincreasing in x | **PROVED**, given DLMF 10.40.10–12 (Olver's error-bounded Hankel expansion, ℓ = 1, cited). The inequalities were checked against arb Bessel at \|z\| = 5 … 1000 (the actual error is ≈ ½ of the bound) |
| Lemma 239.1: **c₀(k) < c₀(∞) = σ₀ for all k ≥ 120**, core and ext | **PROVED** (x(c₀ − σ₀) ≤ −0.4468) |
| Lemma 239.2: Ψ(b) := ∫₁^b(\|1/s − ŷ\|² − s⁻²)s ds ≤ 0 for all b ∈ [1, r₁] and all k ≥ 120 | **PROVED** (1-D arb interval check at x₀ plus monotonicity in x) |
| Lemma 239.3: **c_g(k) ≤ c_g(∞) for all k ≥ 120** (Abel summation; g nonincreasing on [1, s*], s* = 2.2207) | **PROVED** for pol_k16. For other weight files it holds under hypothesis (H-mono) or with a nonincreasing majorant |
| Thm 239.A: **N₀ ≤ 3.8758 (core) / 4.5261 (ext), N_g ≤ 6.1330 / 8.0580, for all k ≥ 120** | **CLOSED (rigorous)**. Replaces 226's "grid + observed c(k) ≤ c(∞)" |
| Thm 239.B: **sup_{k≥K} N_U ≤ 3.6698 (core) / 7.9859 (ext) at K = 120**, with the full table of sup over k ≥ K′ | **CLOSED (rigorous)**. Covering of [120, 3·10⁴] by ≈555 cells (ratio 1.01) with elementary integrals, plus a monotone majorant for k ≥ 3·10⁴. It costs +5.5 % (core) and +2.0 % (ext) over the 226 point value at k = 120. N_U monotonicity itself is **not** proved and is not needed |
| N₁: explicit majorant N₁(k) ≤ 𝔑₁(x) for all k, with no Bessel evaluations (10.936 at k = 120, pointwise +2.6 % vs 226) | **PROVED**. It feeds Lemma K (225 §3.2) if needed |
| Lemma K / y_S cover (225): the IND input N₀ ≤ 3.855 (FD) becomes **N₀ ≤ 3.8758 certified, for all k** | **REDUCED → rigorous on 225's arb grid [119.5, 4097]**, with the cell factor recomputed using 3.8758 (+0.5 % on ρN₀, which is negligible). For k > 4097 it rests on 216's grid, whose status is unchanged |
| Band bottom (bound226 framework, pol_k16): x·y at K = 120 **1.434** (was 1.399 using grid-point N_U) | **k-continuum CLOSED** for the m = 0 constants. The remaining open inputs are listed in §7 |
| m ≥ 1 | **OPEN** (not touched; no analogue of Lemma 226) |
| Functional-calculus route (the task's idea) | Gives exact monotonicity only for **unweighted, unrestricted** norms. It does **not** apply to N₀/N_g/N_U (§6) |

## 1. Olver toolkit (Lemma 239.0)
DLMF 10.40.10–12 (Olver 1974, Ch. 7 §13; valid for real ν with ℓ ≥ ν − ½) gives the following.
- For \|ph z\| ≤ π/2: K_n(z) = √(π/2z)e^{−z}(1 + R_n) with \|R_n\| ≤ r_n(\|z\|). Here r₀(ρ) = (1/4ρ)e^{1/4ρ} and r₁(ρ) = (3/4ρ)e^{3/4ρ}.
- For π/2 ≤ \|ph z\| ≤ π, the variation factor gets χ(1) = π/2.

Connection formula: I₁(z) = (K₁(ze^{−πi}) + K₁(z))/(πi). This was verified to 1e-55 in arb. It gives **\|I₁(κR)\| ≥ e^{xR}(1 − β)/√(2π\|κ\|R)**, with β = r₁^{(π/2)}(\|κ\|R) + e^{−2xR}(1 + r₁). Also \|I_n(z)\| ≤ e^{Re z}.

With T(s) = I₁(κs)K₁(κR)/(K₁(κs)I₁(κR)) and T₀ defined analogously:
- \|T\|, \|T₀\| ≤ τ̄ := e^{−2x(R−r₁)}√(2π\|κ\|r₁)(1+r₁)/((1−r₁)(1−β)) on s ≤ r₁.
- Exact factorisations: ŷ = [K₁(κs)/K₁(κ)](1−T(s))/(1−T(1)) and Ŷ₀(s) = −[K₀(κs)/K₁(κ)](1+T₀)/(1−T(1)).
- Hence, with A = (1+r₀)(1+τ̄) − 1, B = (1+r₁)(1+τ̄) − 1 (and r_n evaluated at \|κ\| = √2x):

| quantity | bound | value at x₀ |
|---|---|---|
| \|q̃ − 1\|, q̃ = −Ŷ₀(1) | d = (A+B)/(1−B) | 0.0251 |
| \|ζ s^{1/2} − 1\|, where ŷ = e^{−κt}ζ | θ₀ = 2B/(1−B) | 0.0378 |
| \|ŷ\| | M e^{−xt}, M = 1+θ₀ | |
| \|Ŷ₀\| | M₀ e^{−xt}, M₀ = (1+A)/(1−B) | |
| \|ŷ′\| | (√2x M₀ + M)e^{−xt} | |
| sup_{[r₁,R]} \|ŷ\|, \|Ŷ₀\| | ≤ e^{−x(r₁−1)}(…) + e^{−x(R−1)}(…) | e^{−1049} core; 3.6e-241 ext |

Every constant is nonincreasing in x, because r_n(ρ) decreases and τ̄ ∝ √x e^{−2x(R−r₁)}. **So any inequality that is monotone in these constants and checked at x₀ holds for all k ≥ 120.**
The bounds hold for all Ω ≥ Ω_lo, since only Ωk enters.

## 2. c₀ ≤ σ₀ (Lemma 239.1)
From Lemma 226's closed forms: c₀ − σ₀ = −2Re(q̃/κ) + Im(κq̃)/\|κ\|² + E₁, where E₁ collects the r₁-endpoint terms.
- The q̃ = 1 part is exactly −1/x + 1/(2x) = **−1/(2x)** (the Stokes-layer displacement).
- The q̃ − 1 part is ≤ 3d/(√2x).
- \|E₁\| ≤ 2\|Ŷ₀(r₁)\|/\|κ\| + r₁\|ŷ′(r₁)\|\|ŷ(r₁)\|/\|κ\|², which is ~e^{−36x}.

  **x(c₀ − σ₀) ≤ −(½ − 2.1213 d − x\|E₁\|) ≤ −0.4468 < 0 for all k ≥ 120** (core and ext; the wall part is layout-independent). ∎

## 3. Prefix sign (Lemma 239.2)
Let φ = −2Re ŷ + s\|ŷ\|², so that Ψ(b) = ∫₁^b φ. By §1, with \|ζ − 1\| ≤ t/2 + θ₀ and s\|ζ\|² ≤ (1+θ₀)²:

  φ ≤ −2e^{−u}cos u + e^{−2u} + e^{−u}(2θ₀ + u/x) + e^{−2u}((1+θ₀)² − 1).

- **(a) v ∈ [0, 1]:** the integrand is ≤ 0 if −2cos v + e^{−v}(1+θ₀)² + 2θ₀ + v/x ≤ 0. The arb check (4000 cells) gives max ≤ **−0.5745**.
- **(b) u ≥ 1:** Ψ ≤ (1/x)[f(u) + Err], where f(u) = −½ + e^{−u}(cos u − sin u) − ½e^{−2u} is the exact model (f < 0 for u > 0, proved elementarily). Here Err = 2θ₀ + 1/x + ((1+θ₀)² − 1)/2 = 0.1483.
  - On [1, 8] the arb check (8000 cells) gives max ≤ **−0.3427**.
  - On [8, ∞), f ≤ −½ + √2e^{−8}.

Everything is increasing in (θ₀, 1/x), so the x₀ check covers all k ≥ 120. ∎

## 4. c_g ≤ c_g(∞) (Lemma 239.3)
c_g(k) − c_g(∞) = Σ_c g_c² ∫_c φ.
- **(H-mono)**: g is nonincreasing on [1, s*]. For pol_k16 the first increase is at s* = 2.2207, so s* = 2.2207 is used.
- **Abel:** ∫₁^{s*}Gφ = G_last Ψ(s*) + Σ(G_c − G_{c+1})Ψ(b_c) ≤ G_last Ψ(s*). The last factor is ≤ **−0.02198** (Ψ(s*) ≤ −(½ − √2e^{−xt*} − Err)/x).
- **Beyond s*:** ≤ g_max²[2(1+θ₀)/x + (1+θ₀)²/(2x)]e^{−xt*} ≤ **2.2e-15**.
- Both terms are monotone in x in the right direction.

Hence c_g(k) < c_g(∞) for all k ≥ 120. For a weight file without (H-mono), use G = (running-max-from-the-right majorant)² on [1, s*]; this raises c_g(∞) slightly and needs an arb226 `inf` rerun.
- Model D (233) is nonincreasing everywhere, so it satisfies (H-mono).
- The R200 per-cell file must be checked when it arrives. ∎

## 5. Theorem 239.A (N₀, N_g uniform)
arb226's bound is ((√λ_main(c) + tail)² + CV²w²η₁)^{1/2} + E. Since λ_main is PSD-monotone in c (226 §2.2), Lemmas 239.1 and 239.3 allow c → c(∞). Here η₁ = 2(R−r₁)Ŝ + Ŝ²(R²−r₁²)/2, with Ŝ from §1, and E ∝ \|λ\|^{−1/2}, \|λ\|^{−1}. Both decrease in k.

| for all k ≥ 120 | core | ext |
|---|---|---|
| N₀ ≤ | **3.87575** (3.87131 main(∞) + E₀ 0.00444) | **4.52605** (4.50933 + 0.01672) |
| N_g ≤ | **6.13299** (6.09633 + g_f·E₀) | **8.05799** (7.91979 + g_f·E₀) |

- These are the same numbers 226 used, but now proved **for every k ≥ 120**, not only at 11 grid points.
- Ext E-terms use g_f = FARG stand-in 8.2634 (unchanged from 226).

## 6. Theorem 239.B (N_U, k-cover) and N₁
**The majorant is a pointwise function of s.** The variance bound c_U ≤ ∫Ū²β s ds (with β = \|1/s² + ŷ′\|² + \|1/s² − ŷ/s\|² ≥ 0) holds for **any** pointwise majorant Ū ≥ \|U\|. The majorant is:
- Ū = min(Γ, U_L) on [1, s_L = 1.5], where Γ = ∫₁^s g, U_L = max U_cell on [1, 1.5]. This Ū is Lipschitz with \|Ū′\| ≤ g, and Ū(1) = 0.
- Ū = min(U_cell, Γ) beyond s_L.

**Splitting βs.** βs = 2/s³ + 2Re((ŷ/s)′) + s\|ŷ′\|² + \|ŷ\|²/s.
- C_free = ∫Ū²2/s³ is k-free: **1.2897 core / 1.2869 ext**.
- On [1, s_L] the cross term is integrated by parts: −4∫ŪŪ′Re(ŷ)/s ≤ 4∫Γg e^{−u}[(−cos u)⁺ + θ₀]. The (−cos u)⁺ factor vanishes for t ≤ π/(2x_b).
- The s\|ŷ′\|² and \|ŷ\|²/s terms use the §1 envelopes.
- Beyond s_L, and at the boundary, everything is ≤ e^{−14.5}·O(1).

**Cover.** On each cell [k_a, k_b], take e^{−x_a t}, M′(x_b), and the other constants at x_a. The cells are geometric with ratio 1.01 on [120, 3·10⁴] (≈555 cells). For k ≥ 3·10⁴, use the monotone crude envelope G²[4(M′+M)/x³ + M′²(1/4x³ + 3/8x⁴) + M²/4x³] (decreasing in x).

N_U = ((V₁²c_U) + (T_US + T_UB)²)^{1/2} + T_Utiny + E_U, as in arb226. E_U decreases in k.

| sup_{k≥K′} N_U ≤ | 120 | 125 | 130 | 134 | 140 | 143 | 150 | 160 | 200 | 1000 | 10⁴ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| core | **3.6698** | 3.6561 | 3.6427 | 3.6375 | 3.6243 | 3.6179 | 3.6019 | 3.5878 | 3.5244 | 3.2232 | 3.1819 |
| ext | **7.9859** | 7.9718 | 7.9580 | 7.9517 | 7.9383 | 7.9316 | 7.9154 | 7.9001 | 7.8353 | 7.5380 | 7.4678 |
| 226 point value at K′ | 3.4787 / 7.8286 | | | | 3.4494 / 7.7949 | | | 3.4245 / 7.7668 | | | |

The loss vs the point value is the crude cross-term envelope. At k = 120 the Bessel part B is 1.307, while 226's exact point value implies ≈ 1.03.

**N₁ (for Lemma K).** w₁² = Im(κq̃) ≤ x(1 + √2d), so
  **N₁(k) ≤ ((V₁²x(1+√2d)) + T_S1²)^{1/2} + V₁w₁out + E₁(k)**
for every k. There is no grid: the core value at 120 is 10.936, vs 226's 10.663.

**Functional calculus (task idea): what it gives and why it does not suffice.**
- What it gives: with A = −L₀ ≥ 0 self-adjoint and h ∈ L²(s ds), ‖iΩk(iΩk + νA)⁻¹h‖² = ∫ω²/(ω² + ν²μ²)dE_h(μ) is **nondecreasing in k**. Similarly ‖νA^{1/2}(…)⁻¹‖ is monotone. For example, 1/s − ŷ equals this with h = 1/s, up to an e^{−x(R−1)}-small boundary corrector.
- Why it does not suffice:
  - N₀, N_g and N_U involve **restrictions to (1, r₁)**, **weights g, U** and the output pairing on S. None of these commute with A.
  - The unrestricted monotone bound only gives c ≤ ln R + O(R^{−1/2}x^{−1/2}). That is ≈ +0.056 at k = 120, which is larger than the true gap −1/(2x) = −0.017.
- So the proof above uses Olver envelopes instead.

## 7. Consequence for the band (bound239, pol_k16, bound226 framework: y_S, T/K, x_S as 226)
| K | 120 | 125 | 130 | 135 | 140 | 145 | 150 | 155 | 160 |
|---|---|---|---|---|---|---|---|---|---|
| x·y (k-uniform, 239) | **1.434** | 1.222 | 1.054 | 0.919 | 0.807 | 0.716 | 0.638 | 0.574 | 0.518 |
| x·y (grid-point, 226) | 1.399 | 1.195 | 1.032 | 0.901 | 0.793 | 0.704 | 0.629 | 0.566 | 0.512 |

**Every k ∈ [120, 3·10⁴] is covered.** N₀ and N_g are covered by Theorem 239.A, which is valid for all k ≥ 120. N_U is covered by Theorem 239.B: the cover is on [120, 3·10⁴] and the monotone envelope covers beyond. So in the block sups of Lemma 211 the m = 0 0F constants no longer carry any IND or grid assumption.

For the 233 models, apply the same factors:
- Pol_k16, which feeds bound225/233: N_U ×1.055 (core) and ×1.020 (ext).
- Model D (ii): x·y at K = 120 becomes ≈ 3.12 × ~1.02. The failing band [120, 133] at target 2.0 moves by ≲ 1 unit of K (estimated, not rerun).

Still open or uncertified:
1. m ≥ 1: all four constants are FD. Lemma M handles the tail m ≥ m₀ only.
2. y_S between grid points for k > 4097 (216 grid). On [119.5, 4097] the 225 Lemma K cover is now rigorous with N₀ = 3.8758.
3. x_S ≤ 3e-11 (FLOAT).
4. Ext far weights for r > 100 (FARG/FARU stand-ins, in the E and Δ terms only).
5. The production orbit s2_k16 and the R200 per-cell weights. For these, rerun `k239.py` with GSJ/USJ and check (H-mono) for them.
6. The θ-term / Lemma-225 pairing is not in bound226/239 (Referee 226: +≈2 %).
7. DLMF 10.40.12 is used as a cited theorem, and is numerically corroborated.

## 8. Hypotheses (exact list)
- (H1) pol_k16 certified per-cell weights: gs_sup Gfull, usup209 Uinf_G (164 label). U(1) = 0 and \|∂_rU\| ≤ g, as in 211.
- (H2) Ω ≥ Ω_lo = 0.4355 and k ≥ 120 (only Ωk enters).
- (H-mono) g is nonincreasing on [1, s*] with x₀(s* − 1) > 8. This holds for pol_k16 (s* = 2.2207) and for model D.
- (H3) The arb226 k = ∞ Galerkin values (NG = 200, LDLᵀ certified): 3.87131 / 6.09633 (core), 4.50933 / 7.91979 (ext). These were re-run 2026-09-30.
- (H4) Ext r > 100 stand-ins g_f = 8.2634 and U_f = 1.3895, in the E-terms only (as in 226).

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
