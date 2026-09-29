# 40 — Wall-loop second-order term 𝒯 − 𝒯₀ (the L₁-vs-𝒢 cross constant, 30 §6.1 / 02 v8 List I #1)

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 (39–40)). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. **G_A = 11.22 is PROVISIONAL**: it is the N96 ‖τ‖_A, contaminated by the spurious wall mode (02 v11: wall |ω₃| 0.117 at N96 vs 5.9e-4 FreeFEM; root cause radial aliasing, 02 v13). The 11.22 rows, K₂ ≈ 2.1e3 and the 3.4e3/5.3e2 wall entries are provisional until the rdeal orbit is measured (scripts/remeasure_pod.sh). The negative verdict is robust: δq(287) = 1.18 > 1 at G_A = 2.
> 2. Bottom line reword: at K = 287 the best η is 0 and Dir = 19.0 vs trace 7.3 (G_A = 10): the dominant loss is **non-localisation of ω₁ in y (Dirichlet part)**, not the √s sup→Wiener trace passage. R2 'sharp' is proved for the lemma only.
> 3. 'The excess is route cost' → '**consistent with** route cost' (model has no j ≠ 0 / m ≠ 0 coupling and uses 𝒢 for L₁).
> 4. G₀ remark correct in direction (G₀ ≥ sup|τ₀|) but 'plausibly 5–11' is unmeasured; the §4 table mixes G₀ = 2.5 (q̂, D_fl) with G_A = 11.22 — its K₂ values are internally inconsistent (optimistic). Λ monotonicity in s: INDICATIVE (4-point grid).

2026-09-28. Re = 65, ν = 2/65, Ω ∈ [0.42, 0.52]; worst case Ω = 0.42 unless stated.
Inputs: 30 §1–§7 (W1–W5, 𝔖, §7 trace/Dirichlet formulas), 19 §1–§5 (L₁, Lemma GP, P₁*, q̂, W-majorant), 21 §3.4, 02 v8–v11.
Nothing else was edited; 02_LEAF_LEDGER.md untouched.

New scripts (sandbox, all < 2 min):
- `scripts/drift2_bound.py [Ω]` — evaluates the proved chain of §2–§4 (float). About 55 s.
- `scripts/drift2_thresh.py [Ω]` — q + δq on a K grid and the closing threshold K₂ (float). About 90 s.
- `scripts/drift2_model.py [Ω]` — exact mode-by-mode first- and second-order loop gains in the rotation-invariant shear model U = τ₀y e_θ, with a solver self-test (float). About 5 s.

Labels: PROVED / COMPUTED-RIGOROUS (C-R) / INDICATIVE / OPEN.

## 0. Verdict

| # | claim | label |
|---|---|---|
| 1 | Exact identity 𝒯 − 𝒯₀ = −𝔰𝒢P L₁⁻¹d (resolvent identity L₁⁻¹ = 𝒢 − 𝒢PL₁⁻¹); norm factorisation through X_η | PROVED (§1) |
| 2 | Input lemma: ‖d‖_{Y_η} ≤ G_A·Ξ_η(K)·𝔖′, where G_A is the Wiener sum of sup\|∇U_j\| (no-slip + Lipschitz; no τ/u_r/C₂ split needed) | PROVED (§2) |
| 3 | L₁⁻¹ on flux data: ‖L₁⁻¹‖_{Y_η→X_η} ≤ D_fl(η)/(1 − q̂_η), with D_fl = P₁*(η)/√(νΩ). η = 0 is 19 verbatim. For η > 0 the weight W·e^{ηs_K y} is submultiplicative, so 19's proof applies unchanged | η = 0 PROVED (19); η > 0 PROVED as structure; P₁*(η), q̂_η INDICATIVE |
| 4 | Slip of the free re-solve of a flux Uω, for ω merely bounded (the non-rotation-invariant trace constant): ‖𝔰𝒢P‖_{X_η→𝔖} ≤ sup_{k≥K}Λ_η(k), with Λ = G_A(T + N₀) + Dir. Here T = min(√(2πAB), B_α(2A)^{1/4}B^{3/4}), A = M₂/(νs²), B = L_g/(νs) | formulas PROVED (§3); constants M₂ = 4.444, L_g = 4.478, m₀ = 3.821 are float quadrature (INDICATIVE, arb-able) |
| 5 | **Rigorous-form bound**: δq(K) := ‖𝒯 − 𝒯₀‖_𝔖 ≤ [G_A Ξ_η D_fl/(1−q̂_η)]·sup_{k≥K}Λ_η(k), **uniform over k ≥ K** | PROVED formula; numbers INDICATIVE |
| 6 | **At K_GP = 287 it does NOT close.** δq ≤ 1.18 / 7.15 / 29.0 / 76.8 for G_A = 2 / 5 / 11.22 / 20. | INDICATIVE (float), but the size is far beyond any float slack | **[RC-28: G_A = 11.22 provisional (aliased N96)]**
| 7 | k-dependence: δq ∝ G_A²·K^{−7/4} asymptotically (≈ K^{−2.2} to K^{−1.9} over 287–4500 because q̂ also falls). q + δq ≤ ½ needs **K₂ ≈ 400 / 920 / 2080 / 3830** for G_A = 2 / 5 / 11.22 / 20, and q + δq ≤ 1 needs 310 / 650 / 1420 / 2570 | INDICATIVE |
| 8 | Size of the actual second-order term (shear model, m = 0, j = 0): sup_n\|a₂\| = 0.21·τ₀²/(KΩ)², **k-uniform**, and a₂ ≈ 2.7·a₁². At τ₀ = 11.22 and K = 287 this is 1.8e-3. **The bound of row 6 is about 1.6e4 times larger.** The excess is route cost | INDICATIVE (model, not a bound) |
| 9 | Wall block / Z₀: the L₁ architecture adds a d½ entry √6·Λ·D_fl/(1−q̂) per unit flux data (3.4e3 at K = 287, 5.3e2 at K = 2000, G_A = 11.22), times (1 − q − δq)⁻¹. If the Neumann series uses 𝒯₀, then Z₀ gains ‖𝓛‖·δq/((1−q)(1−q−δq)) instead | PROVED formula; numbers INDICATIVE |

**Bottom line.** The cross constant now has a proved closed form, but **it does not close at K_GP = 287 for any realistic wall gradient.** The orbit measurement is G_A ≳ ‖τ‖-scale, about 11; even G_A = 2 fails. The reason is a structural loss, not quadrature: the only proved L₁ bound (19) controls ω₁ = L₁⁻¹d in a θ-**sup** class. The slip functional needs the θ-**Wiener** sum of the layer amplitudes, and passing from sup to Wiener costs about √s in the trace and about s^{1/2}(ηs_K)^{−1/2} in the Dirichlet part. The model computation shows that the actual second-order term is tiny, O(10⁻³), so the item is **OPEN as a proof, with the obstruction identified** (§7). Two honest ways to close it are:
- (a) start the tail at K₂ ≈ 2.1e3 (for G_A ≈ 11), where the bound closes;
- (b) prove an angular-Wiener (mode-structured) bound for L₁⁻¹ on wall-localised data, or expand one order further (§7).

---

## 1. Identity and factorisation [PROVED]

- **Definitions.** The tail drift operator of 19 §3 is P ω := Q_K Σ_j ∇·(U_j ω_{k−j}), with L₁ = L₀ + P and 𝒢 := L₀⁻¹ (drift-free, whole plane).
- **The loop.** For input amplitudes a′ (layer ω_L′ at harmonics |k′| ≥ K) the drift defect is d = −Pω_L′ (30 §1).
  - True loop: 𝒯a′ = 𝔰(L₁⁻¹d).
  - Bounded loop of 30: 𝒯₀a′ = 𝔰(𝒢d).
  - Here 𝔰 is the slip-to-layer-amplitude map of W1/W3, i.e. a_n = −(R_n/λ)∫ĝD_n r dr − ω̂_{f,n}(1) for n ≠ 0, and a₀ = R₀β₀.
- **Identity.** L₁⁻¹ − 𝒢 = −𝒢PL₁⁻¹, as bounded operators Y → 𝒟 by 19 §3. Hence

  **𝒯 − 𝒯₀ = −𝔰 ∘ 𝒢 ∘ P ∘ L₁⁻¹ ∘ d.**

  This is 30 §6.1's 𝔰(𝒢BL₁⁻¹d) up to sign.
- **Weighted spaces.** Fix η ∈ [0, 0.47) and put w_η(x) := W(x)e^{ηs_K y(x)}, with y(x) := (|x| − 1)_+ and s_K = √(KΩ/ν).
  - X_η := Σ_k ρ^{|k|}|k|^{1/2} sup w_η|ω_k|.
  - Y_η: 19's Y with W replaced by w_η.
- **Factorisation.**

  **δq(K) := ‖𝒯 − 𝒯₀‖_{𝔖→𝔖} ≤ ‖𝔰𝒢P‖_{X_η→𝔖} · ‖L₁⁻¹‖_{Y_η→X_η} · ‖d‖_{𝔖→Y_η}.**   (F)

## 2. The first two factors

### 2.1 Input: ‖d‖_{Y_η} [PROVED]
- **No-slip.** U_j = 0 on r = 1 for every harmonic j, and U_j is extended by zero into the disc. So |U_j(z)| ≤ G_j·y(z), with G_j := sup_{r≥1}|∇U_j| (a radial segment from the wall).
- **Layer bound.** |ω_{L,k′}| ≤ S_{L,k′}e^{−b′y} with b′ = (√2/3)s′ (21 §3.4). Also W² ≤ (1+r)(1+2r) = (2+y)(3+2y).
- **Result.** The d-flux at k = k′ + j satisfies sup w_η|F_k| ≤ Σ_j G_j S_{L,k′}·sup_y √((2+y)(3+2y))·y·e^{−(b′−ηs_K)y}. With ρ^{|k|} ≤ ρ^{|j|}ρ^{|k′|}:

  **‖d‖_{Y_η} ≤ G_A·Ξ_η(K)·𝔖′,  Ξ_η(K) := sup_{k′≥K} sup_y √((2+y)(3+2y))·y·e^{−((√2/3)s′−ηs_K)y} / √k′.**

  Ξ is attained at k′ = K. Ξ₀(287) = 1.84e-3, which is ≈ √6·0.7805/(s_K√K); Ξ_{0.1}(287) = 2.35e-3.
- **Definitions.** G_A := Σ_jρ^{|j|}(1 + √(|j|/K))·sup_{r≥1}|∇U_j|; the weight-ratio factor is only needed in §3, but one symbol is used throughout.
- This replaces the τ / u_r / C₂ split of 30 §4 by one Lipschitz datum. That is cruder, but it is exact at the wall: |∇U| = |τ| there, since ∂_ru_r = 0 at a no-slip wall.

### 2.2 L₁⁻¹ on flux data [η = 0 PROVED (19 §3); η > 0 PROVED as structure]
- **Submultiplicativity.** y is 1-Lipschitz, so e^{ηs_K y(x₀)} ≤ e^{ηs_K y(x₀−ζ)}·e^{ηs_K|ζ|}. So w_η is submultiplicative with c_w = 1.
- **Kernel factor.** In the scaled variable ζ/ℓ_k it becomes e^{ηs_Kℓ_k|ζ|} ≤ e^{η|ζ|} for k ≥ K, which is uniform in k.
- **Why 19's proof carries over.** 19 §1 S1 uses only submultiplicativity and a radial majorant. The whole of 19 §3–§4 therefore carries over with (1 + 1.5ℓr) replaced by (1 + 1.5ℓr)e^{ηr}. Kernel finiteness needs η < Re κ − c; at γ_K(287) ≈ 0.61 that bound is 0.37.
- **Solution identification.** Method of continuity in X_η gives existence there. X_η ⊂ X_K, so by uniqueness in X_K (19 Step 3) it is the same ω₁.
- **Result.**

  **‖L₁⁻¹g‖_{X_η} ≤ D_fl(η)(1 − q̂_η)⁻¹‖g‖_{Y_η} for flux data,  D_fl(η) = P₁*(η)/√(νΩ).**

- Numbers at K = 287, Ω = 0.42, using the 19 INDICATIVE sups C₀ = 1.5, G₀ = 2.5, C_osc = 0.25 (float CS majorant, sup over a 12-point γ-grid):

| η | P₁*(η) | q̂_η | D_fl | ‖ω₁‖_{X_η}/𝔖′ at G_A = 10 |
|---|---|---|---|---|
| 0 | 2.764 | 0.500 | 24.3 | 0.895 |
| 0.05 | 3.155 | 0.596 | 27.8 | 1.42 |
| 0.10 | 3.683 | 0.736 | 32.4 | 2.88 |
| 0.15 | 4.440 | 0.960 | 39.1 | 26.3 |

The localisation weight is expensive, because q̂ rises quickly. Only η ≤ 0.05 ever helps.

## 3. The non-rotation-invariant trace constant: ‖𝔰𝒢P‖_{X_η→𝔖} [formulas PROVED]

The input is ω = ω₁ with sup w_η|ω_{k′}| = m_{k′}. The flux is G = Uω_{k′}, supported in r ≥ 1, and ω_f = 𝒢∇·G = (∇G_λ)∗G. Bounds on |G|:
- |G(z)| ≤ G_A y·m e^{−ηs_K y};
- |G(z)| ≤ C_A m e^{−ηs_K y}/W, where C_A is the Wiener sum of sup|U_j| (INDICATIVE value 1.3, from 19 §2);
- the L² mean over the circle of radius r satisfies ‖1/W(r,·)‖_{L²(dθ/2π)} = ψ(r) := ((1+r)√(1+2r))^{−1/2}. This is exact, from ∫dθ/(a − b cos θ) = 2π/√(a² − b²).

Kernel scaling: ∇G_λ(z) = (s/ν)g(sz), with g = ∇_ζK₀(e^{iπ/4}|ζ|)/2π.

**(i) n = 0.** a₀ = R₀β₀ and β₀ = −(2π)⁻¹∮(𝒢G)·n, because ω_f = ∇·𝒢G. Then |𝒢G(x)| ≤ G_A m∫|G_λ(x−z)||z−x|dz = G_A m·m₀/(νs³), with m₀ = ∫₀^∞r²|K₀(e^{iπ/4}r)|dr = 3.821. Using |R₀| ≤ s + 2:

  **N₀ = (s+2)m₀/(νs³).**

**(ii) Trace, Σ_{n≠0}|ω̂_{f,n}(1)|.** The key point is that U vanishes at the wall. For every x on the unit circle, |U(z)| ≤ G_A|z − x|, and that factor removes the kernel singularity. This yields the sup bound and the Lipschitz bound below.
- **Sup:** |ω_f(x)| ≤ G_A m∫|∇G_λ(x−z)||z−x|dz = G_A m·A, with A = M₂/(νs²) and M₂ = ∫r²|K₁(e^{iπ/4}r)|dr = 4.444.
- **Lipschitz** (unit tangential derivative):
  - |∂_eω_f(x)| ≤ G_A m∫|∂_e∇G_λ(x−z)||z−x|dz = G_A m·B, with B = L_g/(νs).
  - L_g = ∫r²·√((|f″|² + |f′/r|²)/2)dr = 4.478, where f = K₀(e^{iπ/4}r) and the Hessian eigenvalues f″ and f′/r are averaged over the angle by Cauchy–Schwarz.
  - The integrand is O(1/|z−x|), which is absolutely integrable, so differentiation under the integral is justified by dominated convergence. The difference-quotient remainder is the log-Lipschitz modulus, which is o(1).
- **Lemma (sup + Lip → Wiener).** For a function c on the circle, Σ_{n≠0}|ĉ_n| ≤ √(2π‖c‖_{L²}‖c′‖_{L²}).
  - *Proof.* Apply Cauchy–Schwarz with weights 1 + n²/N². Then Σ_{n≠0}(1 + n²/N²)⁻¹ = πN coth πN − 1 ≤ πN, since coth x ≤ 1 + 1/x. So the sum is ≤ πN(A² + B²/N²). Take N = B/A. ∎
  - The alternative is Bernstein (30 §7): B_α(2A)^{1−α}B^α with α = ¾. The smaller of the two is used (CS wins for s ≲ 90).

  **T = min(√(2πAB), B_α(2A)^{1/4}B^{3/4}) ∝ s^{−3/2}** (per G_A·m).

**(iii) Dirichlet term** (W3 with flux data; per-circle Parseval, as in 30 §7's f-slot):

  **Dir = ∫₀^∞ (‖w^θ(y)‖₂ + ‖w^r(y)‖₂)·min(G_A y, C_A)·ψ(1+y)·e^{−ηs_K y} dy**, where
  - w^θ_n = |R_n|nDm_n/(νs²) and w^r_n = |R_n|rDpm_n/(νs²);
  - ‖w‖₂ := (2Σ_{n≥1}w_n²)^{1/2}, the factor 2 accounting for ±n;
  - the sum is explicit for n ≤ 8s + 400. Beyond that, w^θ_n ≤ 6nyqⁿ/ν and w^r_n ≤ (6/ν)qⁿ(ny + r²), with q = 1/(1+y), using |R_n| ≤ 3n and ρ_n ≥ n − 1. The Σn²xⁿ and Σxⁿ tails are summed in closed form. So there is **no n-truncation** (this is an improvement over 30 R10).

**Output weight.** The ratio of output to input weight is (|k|/|k′|)^{1/2} ≤ 1 + √(|j|/K), which is absorbed into G_A and C_A. Hence

  **‖𝔰𝒢P‖_{X_η→𝔖} ≤ Λ_η(K) := sup_{k≥K}[G_A(T(s_k) + N₀(s_k)) + Dir(s_k)].**

Every piece is decreasing in s: T ∝ s^{−3/2}, N₀ ∝ s^{−2}, and Dir ∝ s^{−1}(ηs_K)^{−1/2} or s^{−1}. On the grid k ∈ {K, 2K, 5K, 20K} the sup sits at k = K. Monotonicity is INDICATIVE (grid).

Breakdown at K = 287, G_A = 10:

| η | trace | n = 0 | Dirichlet | Λ |
|---|---|---|---|---|
| 0 | 7.34 | 0.33 | 18.96 | 26.6 |
| 0.1 | 7.34 | 0.33 | 8.89 | 16.6 |

**Why Λ is large.** Λ ~ G_A/(νs^{3/2}) = G_A√s/(KΩ) comes from the trace, and ~G_A/(νs) from the Dirichlet part when ω is not localised. **These are the price of knowing ω₁ only in sup.**
- A bounded ω₁ may oscillate in θ at scale ℓ_k, i.e. carry about s angular modes.
- A bounded ω₁ may also extend to y ~ 1, where D_n ≈ 1 for n ≲ 1/y.

Nothing in 19's L₁ bound excludes either.

## 4. Numbers [INDICATIVE, float]

### 4.1 δq and the total loop constant (Ω = 0.42, C_A = 1.3, best η ∈ {0, 0.05, 0.1})
Here q = 4.36G_A/(KΩ) is the 30 §5 leading term, with G_A used as the ‖τ‖_A proxy. Entries are q + δq, with δq in parentheses.

| G_A \ K | 287 | 400 | 600 | 900 | 1300 | 2000 | 3000 | 4500 |
|---|---|---|---|---|---|---|---|---|
| 2 | 1.26 (1.18) | 0.51 (0.46) | 0.21 (0.18) | 0.098 (0.075) | 0.052 | 0.026 | 0.014 | 0.008 |
| 5 | 7.33 (7.15) | 2.91 | 1.17 | 0.52 (0.46) | 0.26 | 0.12 | 0.063 | 0.033 |
| **11.22** (N96 ‖τ‖_A) | **29.4 (29.0)** | 13.4 | 5.35 | 2.35 | 1.17 | **0.535 (0.477)** | 0.264 | 0.133 | **[RC-28: PROVISIONAL (aliased orbit)]**
| 20 | 77.6 (76.8) | 35.6 | 15.5 | 6.9 | 3.4 | 1.56 | 0.76 | 0.38 |

**Thresholds K₂ (log-interpolated):**

| G_A | q + δq ≤ ½ | q + δq ≤ 1 |
|---|---|---|
| 2 | 403 | 312 |
| 5 | 918 | 648 |
| 11.22 | 2080 | 1418 |
| 20 | 3827 | 2572 |

Roughly, K₂(½) ≈ 190·G_A.

At the doc-30 k_w values the answer is the same: 𝒯 is only defined for |k| ≥ K_GP, where L₁ exists, so the loop is evaluated at K = max(k_w, K_GP) = 287 (or 392 for ‖τ‖_A = 20). **None of the four cases closes.**
- k_w = 41 / 100 / 198 (‖τ‖_A = 2 / 5 / 10): δq(287) = 1.2 / 7.2 / 23.8.
- k_w = 392 (‖τ‖_A = 20): δq(392) ≈ 37.

### 4.2 k-dependence
- δq(K) = G_A²·(Ξ·D_fl)/(1−q̂(K))·Λ̃(K), where Ξ·D_fl ≈ 1.91P₁*/(KΩ) and Λ = G_A·Λ̃ (at C_A small).
- Λ̃ ∝ K^{−3/4}, from both the trace (s^{−3/2}) and Dir (s^{−1}(ηs_K)^{−1/2}).
- **Asymptotically δq ∝ G_A²K^{−7/4}.** Measured slopes are −2.25 (287→1000) and −1.90 (1000→3000), because 1/(1 − q̂) also relaxes.
- **Uniformity over k ≥ K:** every factor is evaluated as a sup over k ≥ K (source k′ ≥ K for Ξ, output k ≥ K for Λ). So each table entry bounds the whole tail.
- **Ω:** every factor decreases in Ω (s² ∝ Ω, and 1/(KΩ)). Ω = 0.42 is the worst end. This is structural; the Ω = 0.52 run was not done.

### 4.3 What it adds to the wall block and Z₀
- **A_t with L₁ in the loop (30 §6.1).** 𝔰(L₁⁻¹Eg) = 𝔰(𝒢Eg) − 𝔰𝒢P L₁⁻¹Eg. The new second piece is bounded by the same Λ.
  - Added d½ block: √6·Λ·D_fl/(1−q̂) per unit flux datum (19's sup W|G|, which is ≤ sup W²|G|).
  - That is **3.4e3 at K = 287 and 5.3e2 at K = 2000** (G_A = 11.22, η = 0). **[RC-28: G_A = 11.22 provisional]**
  - The whole wall block (30 §7: 1.2e4 per sup W²|G|, plus this) is multiplied by (1 − q − δq)⁻¹ instead of (1 − q)⁻¹.
  - At K = 2000, G_A = 11.22: +4.5% additive, and (1 − 0.535)⁻¹ = 2.15 against (1 − 0.058)⁻¹ = 1.06. **Net about ×2.1 on the tail wall block.**
- **If A_t is built with 𝒯₀ instead** (computable), then (I − 𝒯)⁻¹ − (I − 𝒯₀)⁻¹ = (I − 𝒯)⁻¹(𝒯 − 𝒯₀)(I − 𝒯₀)⁻¹. This adds to Z₀ the entry ‖𝓛‖·‖𝔰L₁⁻¹E‖·δq/((1 − q)(1 − q − δq)). It is finite only where q + δq < 1, i.e. again K ≥ K₂(1).

## 5. How large is the term really? (shear model) [INDICATIVE, not a bound]

`drift2_model.py` computes the actual per-mode gains for U = τ₀y e_θ, i.e. the steady (j = 0), rotation-invariant (m = 0) part of the wall drift.
- In this model P acts per mode as in(y/r)·.
- The whole-plane mode-n resolvent uses I_nK_n(κ₀r) (a stable scaled recursion); the solver reproduces a C¹ test function to 7e-5.
- The slip is taken by W1.
- The second-order term uses 𝒢 in place of L₁, i.e. a₂ = 𝔰𝒢P𝒢d, which is the leading part of 𝒯 − 𝒯₀.

| K | s | sup_n\|a₁\|·KΩ (30 bound: 4.36) | sup_n\|a₂\|·(KΩ)² | a₂/a₁² | peak n |
|---|---|---|---|---|---|
| 287 | 62.6 | 0.277 | 0.207 | 2.70 | ≈ 0.75s |
| 1000 | 116.8 | 0.273 | 0.204 | 2.74 | ≈ 0.8s |

**Reading.**
- In this model the true second-order constant is **k-uniform, ≈ 0.21τ₀²/(KΩ)²**.
- At τ₀ = 11.22 and K = 287 that is 1.8e-3, against the proved bound of 29.
- **The factor ≈ 1.6e4 is route cost**, from three sources: **[RC-28: 'consistent with' route cost]**
  1. the sup-class passage (§3);
  2. crude Lipschitz data;
  3. the 30 §2 first-order majorant, itself ≈ 16× the model's first-order gain (0.277 against 4.36).
- The model omits m ≠ 0 (u_r, angular structure of τ) and j ≠ 0 couplings. So it is evidence, not a lower or upper bound for the real operator.

## 6. What an arb version needs
1. **M₂, L_g, m₀:** 1-D integrals of |K_ν(e^{iπ/4}r)| (acb Bessel K). Near 0, use the small-argument series; for large r, use |K_ν(z)| ≤ K_ν(Re z) (19 §4.4) and exponential tails. Cheap.
2. **Dir(s):** the Dm/Dpm majorants are already PROVED closed forms (30 W2/W3; |R_n| ≤ s + 2n + 2 is C-R). Needed:
   - an upper Riemann sum in y with monotone envelopes on panels. Dm_n is not monotone in y; use Lipschitz panels as in 19 §4.4;
   - the n-sum is explicit up to 8s + 400, and the tail is closed form (already in the script);
   - the y > 3e3 tail needs an analytic r^{−7/4} bound.
3. **P₁*(η) and q̂_η:** `tail_gp2_arb.py` with the extra factor e^{ηr}. The Re κ − c − η margin must stay ≥ 0.02, and dc ≤ 0.001 near c_K (19 §4.4 accuracy table).
4. **sup over k ≥ K of Λ(s_k):** prove d/ds Λ < 0 piecewise (T and N₀ are explicit powers; Dir needs a monotone-in-s argument or a Lipschitz grid in s up to ∞ with the large-s asymptotics).
5. **Ξ:** elementary (1-D sup).
6. **Data:** G_A and C_A from x̄. **Consistency note:** 19's q̂ uses G₀ = 2.5 (assumed), but G₀ ≥ sup_θ|τ₀| = the wall shear of the mean flow, which is plausibly ≈ 5–11. See R1.

**None of this changes the verdict.** An arb run would only confirm numbers that are ×10–60 above 1 at K = 287.

## 7. What is missing (the honest gap) and routes
The bound fails because ω₁ = L₁⁻¹d is controlled only in a θ-sup class (19), while 𝔖 is θ-Wiener. Routes, cheapest first:
1. **Move the tail start to K₂.** For G_A ≈ 11, K₂(½) ≈ 2.1e3; 19 already has q̂(2000) ≤ 0.154 C-R at the assumed sups. The cost is that the core (per-harmonic certified blocks, 02 v10/v11) must cover 287 < |k| < 2100. With the measured ρ ≈ 0.24–0.38 per harmonic, x̄ has nothing there, but DF(x̄)'s inverse on those harmonics must still be certified. Feasibility is **OPEN** (core-side decision).
2. **One more explicit order.** 𝒯 − 𝒯₀ = −𝔰𝒢P𝒢d + 𝔰𝒢P𝒢PL₁⁻¹d.
   - The first term is fully rotation-structured in the doc-30 mode-Wiener class (𝒢 per mode, P a Wiener convolution in m, y-weights paired with explicit Bessel decay). The model suggests it is O(0.2–3·G_A²/(KΩ)²), i.e. ≲ 0.05 at K = 287. **Formula derivable; not done.**
   - The remainder still passes through Λ and needs ‖𝒢P‖ small on the near-wall-localised class. The far mean flow makes ‖𝒢P‖_X ≈ C₀P₁/√(νKΩ) ≈ 2, not small. So it requires splitting P = P_wall + P_far with an exponentially localised weight, which is the §6.1 moment hierarchy at finite depth. **OPEN.**
3. **An angular-Wiener L₁ bound.** Lemma GP in a class Σ_n sup_r|ω̂_n| (frozen drift is not rotation-invariant, so this is new analysis). **OPEN.**

## 8. Self-referee

| # | objection | outcome |
|---|---|---|
| R1 | G_A ≈ ‖τ‖-scale (≈ 11) while 19's q̂ uses G₀ = 2.5; both are sup\|∇Ū\|-type quantities | **Stands, and it cuts against 19:** G₀ ≥ sup\|τ₀\|, so K_GP at the true G₀ is higher than 287. Then D_fl/(1−q̂) at K = 287 is worse, and so is δq. The K₂ table uses 19's assumed sups and is therefore optimistic. Flagged for List II #8 |
| R2 | Is the √s trace loss an artefact of choosing CS/Bernstein? | Any bound from sup + Lip data only is sharp up to constants: a function with sup A and Lip B can have Wiener sum ~ √(AB)·const (spread over B/A modes). The loss is in the input class, not the lemma. **Survives as stated.** |
| R3 | Lipschitz trace: is differentiation under the integral legitimate at a wall point, where z runs up to x? | The integrand ∂∇G_λ(x−z)U(z)ω(z) is O(\|z−x\|⁻¹), which is locally integrable in 2-D. The difference quotient is dominated after adding and subtracting G_A\|h\|·\|Δ∇G\|, whose integral is the log-Lipschitz modulus, → 0. **Survives.** |
| R4 | Dirichlet: does Parseval per circle use the right measure? | Σ_{n≠0}c_n\|Ĝ_n(r)\| ≤ (Σc_n²)^{1/2}‖G(r,·)‖_{L²(dθ/2π)}, and the ψ(r) mean of 1/W is exact. G_r and G_θ are each bounded by \|G\|. **Survives.** |
| R5 | n-truncation (30 R10) | Replaced by closed-form tails, using \|R_n\| ≤ 3n for n ≥ s + 2 and n/(n−1) ≤ 2. **Improved.** The y > 3e3 cut is still float (tail ~ r^{−3/4}, negligible). |
| R6 | Weighted GP (η > 0): is 19's proof really weight-agnostic? | 19 S1 uses only SM plus a radial majorant, and the method of continuity needs L₀ onto the weighted graph space (kernel × e^{ηr} integrable for η < Re κ − c). **Survives structurally**; constants INDICATIVE. Moot anyway, since η barely helps. |
| R7 | Sup over output k at a grid of four points | INDICATIVE. Each piece is an explicit decreasing power or integral, but no proof of monotonicity is written. |
| R8 | Model: does its tiny δq prove closure? | **No.** It is a single rotation-invariant component, with 𝒢 in place of L₁ in the inner solve. It shows that the bound's slack is route cost; it does not bound 𝒯 − 𝒯₀. Labelled INDICATIVE. |
| R9 | Could the architecture avoid the term altogether by using 𝒯₀ in A? | Then the same δq sits in Z₀ (§4.3), with the same threshold. **No escape.** |
| R10 | Using G_A y for all y overestimates U far out | Only where e^{−b′y} (input) or min(G_A y, C_A)·ψ (Dirichlet) already caps it. The trace uses \|z−x\| globally; U ≤ C_A would help only at \|z−x\| ≳ C_A/G_A ≈ 0.1 ≫ ℓ_k, a small effect. |

## 9. Proposed ledger lines (for 02; not edited here)
- **I#1 wall-drift second-order constant: DERIVED, DOES NOT CLOSE at K_GP = 287.**
  - δq(K) ≤ G_A Ξ_η D_fl(η)/(1−q̂_η)·sup_{k≥K}Λ_η(k) (40 §1–§3; PROVED formula, float constants).
  - δq(287) ≈ 29 at G_A = 11.22 (1.2 even at G_A = 2).
  - q + δq ≤ ½ needs K ≳ 190·G_A (≈ 2.1e3 at 11.22); asymptotically δq ∝ G_A²K^{−7/4}.
  - The actual term (shear model) is ≈ 0.21G²/(KΩ)² ≈ 2e-3, so the gap is the sup→Wiener passage for ω₁ = L₁⁻¹d.
  - Options: (a) move the tail start to K₂; (b) the explicit second order + a localised third-order remainder; (c) an angular-Wiener GP.
- **New datum:** G_A = Wiener sum of sup_{r≥1}|∇U_j| (List II #8). **Flag:** 19's G₀ = 2.5 is below sup|τ₀|, so K_GP must be recomputed with the true G₀.
- **Wall block:** the L₁ loop adds √6ΛD_fl/(1−q̂) (3.4e3 at 287, 5.3e2 at 2000) and the factor (1 − q − δq)⁻¹.
