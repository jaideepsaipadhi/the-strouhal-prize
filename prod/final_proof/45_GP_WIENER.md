# 45 — Removing the sup-class loss from the wall-drift second-order term δq (40 §7 routes 2 and 3)

2026-09-28. Re = 65, ν = 2/65, Ω = 0.42 (worst end, as in 40). Inputs: 40 §1–§3, 30 §1–§2 (W1–W5), 19 §3–§4, 21 §3.4, REFEREE_LOG 2026-09-28 (39–40), 02 v10–v13.
Nothing else was edited; 02_LEAF_LEDGER.md untouched.

New scripts (sandbox, float, each run < 10 min):
- `scripts/gpw_expand.py [Ω] [K] [G…]` — envelope class, convolution/Dirichlet matrices, the order-N expansion bound (§1–§3). About 40 s matrix build plus about 15 s per G.
- `scripts/gpw_thresh.py [Ω] [K…]` — q + δq table (§4). Two halves in parallel take about 4 min. Raw rows: `cert/gpw_thresh_raw.log`.
- `scripts/gpw_spot.py` — harmonic-mixing spot checks (§4.3). About 2 min.

Labels: PROVED / INDICATIVE / OPEN. Every number here is float quadrature, so every number is INDICATIVE.

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | Route 3: a Wiener-in-angle Lemma GP (L₁⁻¹ bounded on Σ_n sup_r\|ω̂_n\|) | **Not obtained.** The obstruction is in §5: GP's pointwise freezing at x₀ does not fit a global angular Fourier norm. | OPEN |
| 2 | Route 2, generalised: an order-N expansion identity (E_N). Explicit terms 𝔰(𝒢P)ⁿ𝒢d, plus one terminal term that is the only place the sup class enters | Identity and bound | PROVED (§1) |
| 3 | Lemma S (mode-Wiener envelope class). A flux with \|F̂_ℓ(r)\| ≤ c_ℓ f(r) has layer-amplitude output Σ\|a_ℓ\| ≤ Slip(f)·Σc_ℓ. Here Slip(f) = max{sup_{ℓ≠0}[trace(f) + Dir_ℓ(f)], a₀(f)}. **There is no sup→Wiener step, and ω is y-localised by construction.** | Formula | PROVED (§2) |
| 4 | Lemma E (envelope propagation). 𝒢P maps the envelope class to itself: e ↦ 𝒞[min(G_W y, C_W)e], where 𝒞 is the radial \|∇G_λ\|-convolution | Formula | PROVED (§2) |
| 5 | **δq(K) numbers** (G_W = G, C_W = 1.3 used as proxies; see §6 R1) | δq(287) = **0.012 / 1.13 / 19.8 / 76.8** for G = 2 / 5 / 11.22 / 20. 40 had 1.18 / 7.15 / 29.0 / 76.8. | INDICATIVE |
| 6 | **Thresholds, q + δq ≤ ½:** K₃ ≈ **≤287 / 356 / 728 / 1050** for G = 2 / 5 / 11.22 / 20. 40 had 403 / 918 / 2080 / 3827. For q + δq ≤ 1: ≤287 / 305 / 616 / 864. | ×1.4–3.6 lower | INDICATIVE |
| 7 | **At K_GP = 287 the term closes only for G ≲ 4.** It does not close at G_A = 11.22 (still provisional, from the aliased orbit). | Partial success | INDICATIVE |
| 8 | Near/far split of the expanded drift (tried, t_δ ∈ {2…40}) | Never helps: far pieces pay the full terminal constant M ≈ 450–1700 | INDICATIVE, negative |

**Bottom line.**
- Expanding the resolvent in the drift-free 𝒢 and bounding every explicit term in the mode-Wiener *envelope* class removes both losses that 40 identified:
  - the √s sup→Wiener trace loss;
  - the y-non-localisation (Dirichlet) loss.
- What is left in the sup class is a single terminal term, M·Ξ_N, with M = Λ·D_fl/(1−q̂) unchanged from 40. Its datum Ξ_N shrinks with N only while the expansion is local.
- **New obstruction:** the explicit series converges only while the envelope stays within t ≲ KΩ/(2.4G) layer widths of the wall (§3.3). Each 𝒢 step moves mass about 2.5ℓ_k outward, and the next P multiplies by U ≈ G·y, which grows. This is a **Péclet-in-y** effect, not a sup/Wiener artefact.
- Consequences:
  - For G ≈ 2 the term closes at K = 287 with a large margin (q + δq = 0.084).
  - For G = 11.22 it needs K ≳ 730, against 2080 in 40.
  - δq(K_GP) ≤ ½ at K_GP = 287 needs G_W ≲ 4. This is the number to compare with the rdeal-orbit ‖τ‖_A.

---

## 1. The order-N identity [PROVED]

**Setup.** Notation is that of 40 §1: L₁ = L₀ + P, 𝒢 = L₀⁻¹, d = −Pω_L′, 𝒯 = 𝔰L₁⁻¹d and 𝒯₀ = 𝔰𝒢d.

**Right resolvent identity.** For flux data g ∈ Y_K, 19 Step 1 gives 𝒢g ∈ 𝒟, and L₁𝒢g = g + P𝒢g. Hence

  **L₁⁻¹g = 𝒢g − L₁⁻¹(P𝒢g).**   (R)

This is the right-sided counterpart of 40's left identity L₁⁻¹ = 𝒢 − 𝒢PL₁⁻¹. The difference is what makes the expansion work: in (R) the unknown L₁⁻¹ always acts on a field that is **explicit and wall-localised**, namely P𝒢g. In 40, P acted on the unknown ω₁.

**Iteration.** Put g₀ := d and g_n := P𝒢g_{n−1}. Iterating (R):

  **(E_N)  𝒯 − 𝒯₀ = Σ_{n=1}^{N−1}(−1)ⁿ𝔰𝒢g_n + (−1)^N 𝔰L₁⁻¹g_N,**

and the terminal term satisfies

  𝔰L₁⁻¹g_N = 𝔰𝒢g_N − 𝔰𝒢P L₁⁻¹g_N.

**Terminal bound.**
- 40 §3 gives ‖𝔰𝒢P‖_{X→𝔖} ≤ Λ.
- 19 §3 gives ‖L₁⁻¹‖_{Y→X} ≤ D_fl/(1−q̂).
- Together:

  **‖𝔰L₁⁻¹g_N‖_𝔖 ≤ ‖𝔰𝒢g_N‖_𝔖 + M‖g_N‖_Y,  M := Λ·D_fl/(1−q̂).**

**Result.**

  **δq(K) ≤ Σ_{n=1}^{N} ‖𝔰𝒢g_n‖ + M‖g_N‖_Y.**   (B_N)

N = 0 reproduces 40's η = 0 bound. The first sum is computed in the Wiener class (§2). Only ‖g_N‖_Y is a sup-class datum.

**Near/far variant** (also PROVED, and tried).
- Split g_n = g_n^near + g_n^far with the cut 1{s·y < t_δ}.
- Iterate only the near part; each far part is closed immediately with the terminal bound.
- It gives (B_N) plus Σ_m(‖𝔰𝒢g_m^far‖ + M‖g_m^far‖_Y). Numerically it never beat t_δ = ∞ (§0 #8).

## 2. The envelope class [PROVED]

**The class.** A harmonic-k field (on r ≥ 1) or flux is in the class with envelope f and amplitudes (c_ℓ) if |ω̂_ℓ(r)| ≤ c_ℓf(r) for every angular mode ℓ. For a flux, |F̂_ℓ(r)| := |(F̂_{r,ℓ}, F̂_{θ,ℓ})| ≤ c_ℓf(r). The amplitude is A := Σ_{k,ℓ}ρ^{|k|}|k|^{1/2}c_{k,ℓ}, which is 𝔖-type.

**Input.** 21 §3.4 gives |g_{k′,n}(r)| ≤ e^{−b′y} with b′ = (√2/3)s′. So ω_L′ is in the class with e₀ = e^{−b′y} and A = 𝔖′.

**Lemma E (P then 𝒢).**
- *Orbit data.* Write U_j = Σ_mÛ_{j,m}(r)e^{imθ} in polar components. U = 0 at r = 1, so |Û_{j,m}(r)| ≤ min(G_{j,m}y, C_{j,m}), with G_{j,m} := sup_r|∂_rÛ_{j,m}| and C_{j,m} := sup_r|Û_{j,m}|.
  - Wiener sums: G_W := Σρ^{|j|}(1+√(|j|/K))G_{j,m} and C_W likewise.
- *P step.* If ω is in the class (e, A), then the flux Uω has modes F̂_ℓ = Σ_mÛ_mω̂_{ℓ−m}, per harmonic shift j. So it is in the class (min(G_Wy, C_W)e, A). This uses Σ_m min(a_m, b_m) ≤ min(Σa_m, Σb_m), ρ^{|k|} ≤ ρ^{|j|}ρ^{|k−j|}, and (|k|/|k−j|)^{1/2} ≤ 1 + √(|j|/K).
- *𝒢 step.* 𝒢∇· commutes with rotations (30 W4). So the mode-ℓ part of 𝒢∇·F is 𝒢∇·F^{(ℓ)}, and |F^{(ℓ)}(z)| = |F̂_ℓ(|z|)|. Hence

  |ω̂_ℓ(r)| ≤ c_ℓ·𝒞f(r),  𝒞f(x) := ∫_{|z|≥1}|∇G_λ(x−z)|f(|z|−1)dz,

  and 𝒞f is radial.
- *Conclusion.* 𝒢P maps the class (e, A) to (𝒞[min(G_Wy, C_W)e], A). ∎
- *Disc.* The field inside the disc is irrelevant: U = 0 there, and the slip map sees only F.

**Lemma S (slip in the class).** For a flux in the class (f, A), the layer amplitudes a_ℓ = R_ℓβ_ℓ of the free re-solve satisfy the following.
- **ℓ ≠ 0** (30 W3, with IBP; the boundary term vanishes since D_ℓ(1) = 0):

  |a_ℓ| ≤ c_ℓ[𝒞f(1) + (|R_ℓ|/(νs²))∫f·(rDpm_ℓ + |ℓ|Dm_ℓ)dr].

  Both |F̂_r| and |F̂_θ| are bounded by f.
- **ℓ = 0** (40 §3(i)): |a₀| ≤ c₀(s+2)∫|G_λ(x₀−z)|f dz.
- **Sum.** Each c_ℓ is used exactly once. Hence

  **Σ_ℓ|a_ℓ| ≤ Slip(f)·Σc_ℓ,  Slip(f) := max(sup_{ℓ≠0}[𝒞f(1) + Dir_ℓ(f)], a₀-kernel).** ∎

  Here it is a **max** over the pieces. In the sup class of 40 it was a sum (Λ = trace + N₀ + Dir). And there is no √s factor, because the Wiener structure is carried through and never reconstructed from sup + Lip.

**Terminal datum.** ‖g_N‖_Y ≤ Ξ_N·𝔖′, where Ξ_N := sup_y W(y)f_N(y)/√K and W² ≤ (2+y)(3+2y). This is 40 §2.1 with f_N in place of y·e^{−b′y}.

**Envelope recursion** (G := G_W, C := C_W):

  f₀ = min(Gy, C)e^{−b′y},  f_n = min(Gy, C)·𝒞f_{n−1},

so that

  **δq ≤ Σ_{n=1}^{N} Slip(f_n) + M·Ξ_N.**

## 3. Evaluation [INDICATIVE]

### 3.1 Numerics
- 𝒞 is a positive matrix on a t = sy grid: 311 nodes on [0, 200], with piecewise-linear f.
- The polar quadrature is centred at x: u = sρ is Gauss–Legendre on 60 geometric panels up to 45; φ uses 360 midpoints.
- **Self-test:** 𝒞1 at t = 80 equals ∫u|K₁(κu)|du/(νs) = 2.3901/(νs) to 4 digits.
  - Note: 30 W4's π/(νs) is an upper bound for this mass (≥ 2.39), since |K₁(κu)| ≤ K₁(u/√2). 30's use of it stands.
- Dir_ℓ uses 40's Dm/Dpm majorants, with ℓ scanned to 8s + 400. The maximiser is ℓ ≈ 30 at n = 0, falling to ℓ ≈ 5 by n = 6, well inside the scan.

### 3.2 Worked example: K = 287
M = 445 (G = 2) and 805 (G = 5); q̂ = 0.500, D_fl = 24.3.

| G | N = 0 (40, η = 0) | N = 1 | N = 2 | N = 3 | N = 5 | N = 8 | best |
|---|---|---|---|---|---|---|---|
| 2 | 1.636 | 0.206 | 0.055 | 0.025 | 0.014 | **0.0120** | 0.012 |
| 5 | 7.40 | 2.28 | 1.34 | **1.13** | 1.53 | 4.24 | 1.13 |
| 11.22 | 28.9 | **19.8** | — | — | — | — | 19.8 |
| 20 | **76.8** | worse | | | | | 76.8 |

The explicit sums are small: Σ Slip(f_n) ≤ 0.011 (G = 2) and ≤ 0.09 (G = 5). **The terminal M·Ξ_N always dominates.**

The first-order envelope gain Slip(f₀) is 0.106 at G = 2, against 30's 0.072. The envelope class lumps u_r with u_θ; 30 separates them, with u_r = O(y²). So the explicit terms here are conservative.

### 3.3 Why it stops converging (the new obstruction)
Diagnostic at G = 5, K = 287 (`gpw_expand` internals):

| n | argmax_t W f_n | sup W f_n |
|---|---|---|
| 0 | 2.2 | 0.156 |
| 1 | 5.0 | 0.047 |
| 2 | 7.6 | 0.027 |
| 3 | 10.2 | 0.022 |
| 4 | 12.6 | 0.023 |
| 5 | 14.4 | 0.030 |

- Each 𝒢 step spreads the envelope about 2.5 layer widths outward.
- At depth t the next P multiplies by G·t/s. So the per-step gain is ≈ (2.39/(νs))·G·t/s = **2.39·G·t/(KΩ)**, which exceeds 1 once t ≳ KΩ/(2.4G) (≈ 10 at G = 5, K = 287).
- This is physical transport of the free re-solve by the linearly growing wall shear. No choice of angular norm removes it.
- The cap C_W only enters at t > sC/G, where the far Péclet 2.39C/(νs) ≈ 1.6 is also > 1 at K = 287.

## 4. δq(K) and thresholds [INDICATIVE]

### 4.1 Table
Ω = 0.42, C_W = 1.3, q = 30's 4.36G/(KΩ). Entries are q + δq₄₅, with δq₄₅ in parentheses; δq₄₅ = min(expansion, 40 η = 0).

| G \ K | 287 | 400 | 600 | 900 | 1300 | 2000 |
|---|---|---|---|---|---|---|
| 2 | **0.084** (0.012) | 0.057 (0.005) | 0.037 | 0.024 | 0.016 | — |
| 5 | 1.31 (1.13) | **0.298** (0.168) | 0.107 (0.020) | 0.064 | 0.043 | 0.027 |
| 11.22 (prov.) | 20.2 (19.8) | 6.17 (5.88) | 1.11 (0.92) | **0.210** (0.080) | 0.109 (0.019) | 0.065 |
| 20 | 77.6 (76.8) | 29.7 (29.2) | 6.41 (6.06) | 0.81 (0.58) | **0.260** (0.100) | 0.129 (0.025) |

For comparison, 40 at K = 2000 and G = 11.22 had q + δq = 0.535.

### 4.2 Thresholds (log-interpolated)

| G | K₃(q+δq ≤ ½) | 40's K₂(½) | K₃(≤ 1) | 40's K₂(1) |
|---|---|---|---|---|
| 2 | ≤ 287 (0.084 there) | 403 | ≤ 287 | 312 |
| 5 | **356** | 918 | 305 | 648 |
| 11.22 | **728** | 2080 | 616 | 1418 |
| 20 | **1050** | 3827 | 864 | 2572 |

- Roughly, K₃(½) ≈ 65·G for G ≥ 5; 40 had 190·G.
- **Critical G at K = 287:** q + δq ≤ ½ needs G_W ≲ 4. Direct runs give q + δq = 0.183 / 0.304 / 0.515 at G = 3 / 3.5 / 4, so the crossing is at **G_W ≈ 3.95**.

### 4.3 Harmonic mixing (`gpw_spot.py`)
The source harmonic k′ and the intermediate/output k were moved off K:

| case | δq, source k′ = 2K | δq, k′ = 10K | δq, all harmonics at 2K |
|---|---|---|---|
| K = 287, G = 2 (0.0120 at K) | 0.0054 | 0.0009 | 0.0024 |
| K = 900, G = 11.22 (0.080 at K) | 0.024 | 0.0031 | 0.0082 |

**All at K is the worst case on this grid.** The claim is INDICATIVE, as in 40 R7. M is kept at its K value, which is conservative.

## 5. Route 3 (Wiener-in-angle GP): why it was not obtained [OPEN]
- **What 19's proof uses.** It rests on the frozen identity at each x₀: V = Ū(x₀), the kernel e^{cζ₁}K₀(κ|ζ|) is translated to x₀, and the remainder Ū − Ū(x₀) = O(G₀|ζ|).
  - The estimate is pointwise in x₀ and is closed by taking sup_{x₀}.
  - An angular ℓ¹ norm about the cylinder axis is global in θ, and the frozen drift direction varies with θ(x₀). So the frozen operator is not diagonal, and not even banded, in the modes about the origin.
- **What does carry over.** The angular Wiener cost of the frozen kernel's anisotropy equals its sup cost, because e^{cr cos(θ−φ)} has positive Fourier coefficients I_m(cr), summing to e^{cr}.
- **What breaks.** The step from frozen to true drift. Doing it in a Wiener norm needs an angular partition of unity at scale ℓ_k. That produces about s patches whose Wiener recombination costs about √s: the same loss 40 priced, moved from the trace into GP.
- **Also.** §3.3 shows that even a perfect Wiener-GP would still face the Péclet-in-y growth of the drift-free expansion. The real gain would have to come from L₁'s own transport (the drift inside the resolvent), for which no Wiener bound exists.
- **Verdict.** No proof. The attempt is recorded as an obstruction sketch, not a theorem.

## 6. Self-referee

| # | objection | outcome |
|---|---|---|
| R1 | Data: G_W, C_W are **mode-Wiener** sums (Σ_{j,m} sup_r), not 40's G_A (Σ_j sup_x). G_W ≥ ‖τ‖_{A,ρ} (at the wall ∂_rÛ_θ = τ̂). The numbers use G_W = G, C_W = 1.3 as proxies. | **Stands.** C_W is ≳ 1 even for uniform flow (e₁ has m = ±1 modes, total 1). Both are new List II #8 data. The G-axis should be read as G_W, which is the ‖τ‖_A-scale quantity, so the provisional 11.22 is the right proxy. |
| R2 | M reuses 40's Λ and 19's q̂ at G₀ = 2.5, which is below the wall shear (RC-28 #4). | Inherited: the terminal term is optimistic in the same way as 40. It dominates δq wherever δq matters, so K₃ rises with the true G₀. **Stands as a caveat.** |
| R3 | Identity (R): does 𝒢g lie in 𝒟 for g = P𝒢g_{n−1}? | Yes. g_n is a flux with sup W\|G\| < ∞, since f_n is bounded and localised; 19 Step 1 gives 𝒢g ∈ X_K with L₀𝒢g = g ∈ Y. ✓ |
| R4 | Lemma S uses \|F̂_r\|, \|F̂_θ\| ≤ f, which lumps u_r (= O(y²)) with u_θ. | Conservative: 1.5× on the first order vs 30. It could be refined with 30's split and a ‖∂_θτ‖_A datum. It does not change the verdict, since the terminal term dominates. |
| R5 | Quadrature: kink of f at the disc boundary; grid truncation at t = 200; linear interpolation. | INDICATIVE. The self-test holds to 1e-4. Every piece is a positive integral of explicit Bessel data, so it is arb-able (outer Riemann sums as in 19 §4.4). The envelopes at t = 200 are ≲ 1e-6 of the peak for N ≤ 8. |
| R6 | Is sup_ℓ inside Lemma S legitimate? | Yes: a_ℓ depends only on mode ℓ of F (rotation equivariance), so Σ_ℓ\|a_ℓ\| ≤ sup_ℓ(kernel)·Σc_ℓ. ✓ |
| R7 | Uniformity over output and intermediate harmonics. | Each 𝒢 in the chain acts at its own \|k\| ≥ K. The proof takes the sup over s ≥ s_K of each factor; the numbers take all at K, and the §4.3 spot checks support that. Monotonicity is not proved (40 R7). **INDICATIVE.** |
| R8 | Ω = 0.52 not run. | Structural, as in 40 §4.2: every factor scales with KΩ. Not claimed. |
| R9 | Does this "solve" I#1? | **Partially.** Only if G_W ≲ 4 (K = 287), or with the tail start moved to K₃ ≈ 65·G_W. That is ≈ 730 at G = 11.22 against 40's 2080, a ×3 smaller core extension. If the rdeal orbit gives ‖τ‖_A ≈ 3–4, the term closes at K_GP. |

## 7. Proposed ledger lines (for 02; not edited here)
- **I#1 wall-drift δq: IMPROVED, CONDITIONALLY CLOSING** (45).
  - The order-N expansion (E_N) uses explicit terms in the mode-Wiener envelope class, which removes the √s and Dirichlet losses; the only sup-class piece is the terminal M·Ξ_N. PROVED formula; float numbers.
  - δq(287) = 0.012 / 1.13 / 19.8 at G_W = 2 / 5 / 11.22.
  - K₃(½) ≈ 287 / 356 / 728 / 1050 for G_W = 2 / 5 / 11.22 / 20 (40: 403 / 918 / 2080 / 3827).
  - Closes at K_GP = 287 iff G_W ≲ 3.95.
  - New obstruction: Péclet-in-y growth of the drift-free expansion (per-step gain ≈ 2.4G·t/(KΩ)).
  - Wiener-in-angle GP: OPEN (obstruction sketch, 45 §5).
- **List II #8:** add G_W and C_W (mode-Wiener sup_r|∂_rÛ_{j,m}| and sup_r|Û_{j,m}|, in θ-coefficients per 30 §5.3). Key decision number: G_W on the rdeal orbit, compared against ≈ 4.
