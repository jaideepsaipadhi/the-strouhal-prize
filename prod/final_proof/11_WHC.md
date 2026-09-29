# 11 — Leaf WHC: far-wake harmonic ladder k ↔ k±1 for x > R₀ (the x̄-free part), Re = 65

Labels: [P] proved (for the stated model, under the stated hypotheses), [C] classical, [E] float/uncertified, [M] explicit model assumption, [open].
Parameters: ν = 2/65, Ω = 0.45, D = 1.4645 (INDICATIVE, FreeFEM run A) ⇒ a = D/√(4πν) = 2.3552, β = a/(2√ν) = 6.713, c₁ = νΩ² = 0.006231, E₁(x) = e^{−c₁x} = 0.536 / 0.288 / 0.154 / 0.083 at x = 100 / 200 / 300 / 400.
Inputs: whc_COUPLING (model, notation Q_k, μ_k, s_k, θ_j), wxi_INVERSE (block model), A2_FARWAKE (causality/Gronwall mechanism), 03 (group-A constants).
Code: scripts/whc65.py (float, N = 20 Hermite modes, ~10 s for parts A–B; part C coupled Galerkin ~5 min per R). Log of the run: numbers below. Not certified.

## 0. Verdict

1. **(i) Phase/oscillation argument: FAILS, [P, model].** The ladder is exactly resonant, see §2. No 1/(kΩ) resolvent gain is available.
2. **(iv) Weights across harmonics: CANNOT make the ladder contractive, [P].** Any diagonal weight, including ρ^{|k|}, is a similarity transform. The best weighted norm of the Volterra majorant equals its Perron root, and that is ≈ the 0↔1 two-cycle gain (§3).
3. **(ii)+(iii) Contraction by choice of R₀: POSSIBLE BUT EXPENSIVE, [E].** With the bordered k = 0 block s₀ = 2, the Perron root at θ₁ = 1 is < 1 for **R₀ ≳ 380** and < 1/2 for **R₀ ≳ 485**. The full θ₁ bracket is in §4. This is worse than whc's Re = 50 table: β went from 4.94 to 6.71, and s₀ = 2 is now carried explicitly (see referee item 1).
4. **Recommended route: CONTRACTIVITY IS NOT NEEDED, [P given H1–H4].** The ladder coupling is a Volterra (τ-marching) operator with integrable-in-τ strength βθ₁E₁(x)μ(x). The A2 causality/Gronwall mechanism therefore gives a finite amplification for **every** R₀:
   ‖ladder inverse‖ ≤ M·exp(M·θ₁·G(R₀)) × (block-diagonal bound),
   with G(R₀) = 3.44 / 1.57 / 0.74 at R₀ = 200 / 300 / 400 [E float quadrature of an explicit integral; see §5].
   **Design point: R₀ = 300** (group A passes there, 03: Γ₁ 1.98, b0_A 13.9). There the ladder factor is e^{1.57θ₁}·M ≈ 4.8 for θ₁ = 1 and M = 1.
   The float coupled Galerkin gives only **1.08–1.42** (§6).
5. **Orbit quantities to certify from x̄ (§7).** The main one is the street amplitude on the cut x = R₀, ϑ_j(R₀) := θ_jE_j(R₀) for j = 1, 2, in the similarity norm. The decay law beyond R₀ need NOT be taken from x̄: it follows from the k = 1 block propagator.

## 1. Model (as whc §1, recomputed at Re = 65) [M]

- **(M1)** Far-wake envelope/similarity model of wxi §1. The O(d) remainders are dropped (d(R₀) = a/√R₀ = 0.136 at R₀ = 300).
- **(M2)** Street harmonic j has the profile Φ₁ = φ₀ (even) and Φ₂ = φ₁, and relative amplitude θ_j times e^{−c_j x}, convected at speed 1.
- **(M3)** The k = 0 block is bordered (φ₀ projected out; momentum flux = A1 border). Its OU propagator on φ₀^⊥ satisfies ‖U₀‖ ≤ e^{−(τ−σ)/2}, so s₀ = 2 and M₀ = 1 in the model.
- **(M4)** The ladder entries are C_{k±1,k} = iβθ(or θ̄)E₁ X_k, with X_k = φ₁K_{kt} + jt·φ₀S_{kt}. The drift terms (c) and the kt·m_j term are omitted as skew (whc §2); see referee item 4.

## 2. (i) Why the phase argument fails [P, model]

- In the envelope variables ζ_k = e^{−ikΩx}x^{−1/2}g_k, the fast phase e^{ikΩ(t−x)} is removed **exactly**.
- The street harmonic ω̄_j carries e^{−ijΩx}. The product ω̄_j·ζ_k therefore carries e^{−i(k+j)Ωx}, which is exactly the phase of the target harmonic k+j.
- The dispersion relation of pure advection is non-dispersive (phase speed = group speed = 1). So the forcing of harmonic k+j is **on-resonance**. After the envelope transform, the operator ikΩ + ∂_x has **no** imaginary part left: it has been used up to cancel the phase.
- The bound 1/(kΩ) holds only for non-resonant forcing. Here the coupling is resonant at leading order.
- Detuning appears only at O(d):
  - The street is convected at U_c < 1. The perturbation is also slowed by the mean deficit, via the skew drift term iγφ₀ of wxi.
  - The two slow-downs agree to leading order. Their mismatch (centreline deficit vs. φ₀-weighted drift) gives a phase slip of order jΩ·a·(1 − 2^{−1/2})·∫x^{−1/2}e^{−c₁x}dx ≈ 7 rad [E, crude].
  - That could be a real extra gain, but it is an O(d) effect whose sign and size depend on U_c(x), which is an orbit quantity. **Not used.**

## 3. (iv) Weights cannot help [P]

Let M ≥ 0 be the Volterra majorant matrix, with M_{k,k'} = s_k·βθ₁E₁(R₀)·μ_{k'} (row 0 carries both links ±1, hence a factor 2).
- A weighted norm ‖u‖ = max_k w_k‖u_k‖ turns M into W M W^{−1}.
- For irreducible nonnegative M, inf_W ‖W M W^{−1}‖_∞ = r(M), the Perron root [C, Collatz–Wielandt]. The infimum is attained at the Perron vector.
- The geometric weight ρ^{|k|} is one such W. So no choice of ρ lowers the bound below r(M).
- Numerically r(M) equals the two-cycle gain √(M₀₁M₁₀) to within 0.5% at every R₀ (table §4). **The ladder is effectively the single 0↔1 two-cycle.**
- The optimal ratio is w₁/w₀ = √(M₀₁/M₁₀) ≈ 2.0 at R₀ = 400. Only the relative weight of k = 1 against k = 0 matters. Tuning ρ does not change r(M).

## 4. (ii)+(iii) Contraction by R₀ [E]

Inputs recomputed at Re = 65:

μ_k(R) = ‖φ₁K_{kt} + jt·φ₀S_{kt}‖ in L²(w):

| R | k=0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| 100 | 1.781 | 0.784 | 0.456 | 0.311 | 0.242 | 0.197 | 0.165 |
| 200 | 2.519 | 0.779 | 0.397 | 0.262 | 0.191 | 0.150 | 0.123 |
| 300 | 3.085 | 0.773 | 0.373 | 0.233 | 0.164 | 0.126 | 0.102 |
| 400 | 3.562 | 0.770 | 0.356 | 0.213 | 0.147 | 0.111 | 0.090 |

- E₁(x)μ₀(x) is non-increasing for x ≥ R, for all R ≥ 100 (checked at x/R ≤ 5). So the sup over x ≥ R₀ is attained at R₀, as whc §4 assumed.

Block constants from the wxi model (drift + base vorticity), s_k = sup∫‖S_k‖dσ and M_k = max‖S_k‖:

| R | s₁ | M₁ | s₂ | M₂ | s₃ | M₃ |
|---|---|---|---|---|---|---|
| 100 | 0.589 | 1.009 | 0.218 | 0.966 | 0.119 | 0.951 |
| 200 | 0.354 | 0.981 | 0.131 | 0.953 | 0.068 | 0.941 |
| 300 | 0.266 | 0.972 | 0.095 | 0.947 | 0.048 | 0.937 |
| 400 | 0.218 | 0.966 | 0.075 | 0.943 | 0.037 | 0.934 |

Perron root r(M) of the ladder k = 0..6, with s₀ = 2 (the two-cycle gain agrees to 3 digits):

| R₀ | θ₁=0.5 | θ₁=1 | θ₁=1.5 | Q₀, Q₁ at θ₁=1 |
|---|---|---|---|---|
| 100 | 3.29 | 6.57 | 9.86 | 11.3, 4.74 |
| 200 | 1.61 | 3.22 | 4.84 | 6.01, 1.99 |
| 300 | 0.83 | 1.65 | 2.48 | 3.20, 0.95 |
| 350 | 0.60 | 1.19 | 1.79 | 2.34, 0.67 |
| 400 | 0.43 | 0.86 | 1.29 | 1.71, 0.47 |
| 450 | 0.31 | 0.62 | 0.93 | 1.25, 0.34 |
| 500 | 0.22 | 0.45 | 0.67 | 0.91, 0.24 |
| 600 | 0.12 | 0.24 | 0.35 | 0.49, 0.12 |
| 700 | 0.06 | 0.12 | 0.18 | 0.26, 0.06 |

**Minimal R₀ for contraction** (log-interpolated):

| | θ₁ = 0.5 | θ₁ = 1 | θ₁ = 1.5 |
|---|---|---|---|
| r < 1 | ≈ 270 | ≈ 380 | ≈ 440 |
| r < 1/2 | ≈ 380 | **≈ 485** | ≈ 545 |

The j = 2 terms (θ₂ ≤ 0.3) change these by < 3% (whc §4); they are not recomputed.

- **Consequence.** The contraction route forces R₀ ≈ 500. The spectral/DtN machinery would then have to cover 100 < r < 500 (compare 03: the annulus 100–200 is already MISSING). **Not recommended.**

## 5. The causality (Gronwall) route — the recommended closure

**Lemma W (ladder inverse by causality) [P, given H1–H4].**

Hypotheses:
- **(H1)** Each diagonal block (k-th harmonic, far-wake operator incl. drift and steady base vorticity; k = 0 bordered) has a propagator with ‖U_k(τ,σ)‖ ≤ M for τ ≥ σ ≥ τ₀ = ln R₀, in L²(w).
- **(H2)** The ladder entries satisfy ‖C_{k,k'}(τ)‖ ≤ βθ₁E₁(e^τ)μ_{k'}(e^τ) (the model bound of §1, at every x, not only at R₀).
- **(H3)** The omitted skew terms (M4) are either absent or absorbed into the blocks without changing M.
- **(H4)** The forcing f ∈ L^∞_τ(ℓ^∞_k(L²_w)).

Conclusion: the ladder system g' = A_D g + C g + f, g(τ₀) = g₀, has a unique solution with
  sup_τ ‖g(τ)‖ ≤ M·(‖g₀‖ + ‖S_D f‖-type term)·exp(M·G), where G := ∫_{τ₀}^∞ ρ(σ)dσ and ρ(σ) = βθ₁E₁(e^σ)·max(2μ₁, μ₀+μ₂, μ_{k−1}+μ_{k+1})(e^σ).

Proof:
- Write the Duhamel formula in ℓ^∞_k: ‖g(τ)‖ ≤ M‖g₀‖ + M∫(ρ‖g‖ + ‖f‖)dσ.
- Apply scalar Gronwall. The row sum bounds the ℓ^∞_k operator norm of C, and the block-diagonal propagator has ℓ^∞_k norm ≤ M.
- **No smallness of ρ is required, only ∫ρ < ∞.** That holds because E₁ decays exponentially while μ₀ grows only like x^{1/2}.
- The same mechanism as A2: causality replaces contraction. ∎

Values with θ₁ = 1 (G scales linearly in θ₁). The column "β·Ei(c₁R₀)" is the μ-free check β·E₁^{exp-int}(c₁R₀).

| R₀ | G | e^G (M = 1) | β·Ei(c₁R₀) |
|---|---|---|---|
| 100 | 8.29 | 4.0e3 | 2.91 |
| 150 | 5.24 | 189 | 1.65 |
| 200 | 3.44 | 31.2 | 0.99 |
| 250 | 2.31 | 10.0 | 0.62 |
| 300 | 1.57 | 4.80 | 0.39 |
| 400 | 0.74 | 2.10 | 0.17 |

Effect of M:
- In the model M = max(M₀, M_k) = 1.01 (M₀ = 1 on φ₀^⊥ by the OU energy identity [P]; M_k≥1 float [E]).
- If instead the true k = 0 block is only known through group A's Γ (1.78 at R₀ = 200), the exponent becomes Γ·G. That is e^{6.1} ≈ 450 at R₀ = 200, and ≈ e^{1.8·1.57} ≈ 17 at R₀ = 300 (Γ at 300 not tabulated in 03; 1.8 assumed [E]).

**Recommended: R₀ = 300.** The WHC factor on the exterior inverse is ≈ 4.8 (θ₁ = 1, M = 1), and at most ≈ 17 with the group-A Γ.
- R₀ = 200 is also admissible, with factor 31–450. That is finite but eats Z-budget.
- These multiply b_k' (wxi) and the k = 0 exterior constant, not b0_A alone.

## 6. Float cross-check: coupled ladder Galerkin k = −2..2 [E]

Setup: N = 20 modes per block, k = 0 bordered, march R₀ → R₀ + 8/c₁ (70 exponential-midpoint steps), metric max_{τ,σ}‖U(τ,σ)‖.
Two sign conventions for the down-link jt term: sd = +1 is whc's literal formula; sd = −1 is conjugate-consistent. The correct one is referee item 3.

| R₀ | uncoupled | θ₁=1, sd+1 | θ₁=1, sd−1 | θ₁=1.5, sd+1 | θ₁=1.5, sd−1 |
|---|---|---|---|---|---|
| 100 | 1.01 | 2.12 | 3.38 | 3.06 | 4.91 |
| 200 | 1.00 | 1.34 | 1.73 | 1.66 | 2.29 |
| 300 | 1.00 | 1.08 | 1.22 | 1.20 | 1.42 |
| 400 | 1.00 | 1.00 | 1.06 | 1.04 | 1.12 |

- The true propagator growth is O(1) even at R₀ = 100, where the majorant Perron root is 6.6. **The contraction requirement is an artefact of the Volterra-norm majorant.**
- The Gronwall bound of §5 is itself ~4× pessimistic at R₀ = 300.
- (The sup∫‖U‖ metric is window-limited by the neutral k = 0 direction and is not reported.)

## 7. What must be certified from x̄ (partly x̄-dependent)

1. **ϑ₁(R₀) := amplitude of the orbit's first harmonic on the cut x = R₀, in the similarity norm, relative to the steady wake vorticity scale aν^{−1/2}x^{−1}.** In the notation above this is θ₁E₁(R₀). All tables scale linearly (G) or like θ₁ (r(M)) with it.
   - Needed: an enclosure ϑ₁(R₀) ≤ ϑ̂, as the sup over the cut.
   - The bound must include the full profile, not only its φ₀ component. Profile content beyond φ₀ enters through ‖Φ'‖, ‖Φ‖ in the μ bound (whc §2 "bounded operators": ≤ 2.51 + 3.54 jt for a unit φ₀ profile). A general profile needs the L^∞-weighted analogue [open, x̄-free once ϑ̂ is given].
   - Note: the interior grid ends at r = 100, so ϑ₁(R₀) at R₀ = 300 is **not** read off x̄ directly. It must come from x̄ at r = 100 propagated through the annulus (the DtN/annulus leaf).
2. **ϑ₂(R₀)**, the same for j = 2 (used with θ₂ ≤ 0.3; < 3% effect).
3. **The decay law for x > R₀ is not an x̄ input.** ū₁ itself solves the k = 1 far-wake block equation plus quadratic terms. So ‖ū₁(x)‖ ≤ M e^{−c₁(x−R₀)}ϑ₁(R₀)·(1 + O(quadratic)), with the same M as H1. What must be closed is a bootstrap (the quadratic self-interaction ū₁ū₀-type terms); it is already inside the NK fixed point [open, x̄-free structure].
   - H2 as stated uses the model E₁ decay. The rigorous replacement is "E₁(x) := M e^{−c₁(x−R₀)}" with θ₁E₁(R₀) → ϑ̂.
   - With that replacement, G(R₀) = ϑ̂·(β/E₁(R₀))·∫… and the tables are unchanged if ϑ̂ = θ₁E₁(R₀).
4. **Physical sanity [E].** The far-wake local Reynolds number 2a/√ν ≈ 27 is x-independent. The model damping c₁x = kt² and the instability scale kt ~ 1 coincide near x ≈ 1/(νΩ²) ≈ 160: this is the secondary-street regime. The wxi float M₁ ≤ 1.01 says the model block has no spatial growth at Re = 65. **If x̄ (or DNS) showed ū₁ growing or plateauing beyond r = 100, H1 is false and this leaf must be redone.**

## 8. Status

| item | status |
|---|---|
| (i) phase cancellation | NEGATIVE, [P, model]: exact resonance |
| (iv) weight tuning | NEGATIVE, [P]: Perron-root invariance; ρ irrelevant beyond the w₁/w₀ ≈ 2 balance |
| (ii)+(iii) contraction | R₀ ≳ 485 for r < 1/2 (θ₁ = 1) [E]; not recommended |
| ladder inverse by causality (Lemma W) | [P] given H1–H4; numbers G(R₀) [E, explicit quadrature, easy to make rigorous] |
| design point | R₀ = 300, factor ≤ M e^{MG} ≈ 4.8 (θ₁ = 1) [E]; float true ≈ 1.1–1.4 |
| x̄ inputs | ϑ₁(R₀), ϑ₂(R₀) enclosures, via the annulus leaf [open, x̄] |
| H1 (block propagator bound M) | k ≥ 1: float only (wxi gaps a–e) [open]; k = 0: model 1, true = group-A Γ |

**Ledger suggestion (for 02, not edited here):** WHC → "REDUCED to H1 + ϑ₁(R₀); no smallness needed (Lemma W); R₀ = 300 factor ≈ 5".

## 9. Self-referee

1. **whc's Q₀ at Re = 50 omits s₀.** Its Q₀ = 2βE₁μ₁ = 4.3 equals the bare product. With the stated s₀ = 2 it would be 8.6. Here s₀ = 2 is kept, which is why r(M) is ~2× whc's two-cycle gain. If the true bordered k = 0 integrated bound is 1, divide the r(M) column by ≈ √2.
2. **s₀ = 2 and M₀ = 1 are model values** (pure OU on φ₀^⊥). The true k = 0 exterior operator is group A's velocity-form problem, and its constants (Γ ≈ 1.8) enter as M₀. Both versions are reported. The k=0 steady base-vorticity term vanishes on φ₀^⊥ only in the kt → 0 vorticity model.
3. **Sign of the down-link jt term** (∂_x of ω̄_{−1} gives +iΩ, not −iΩ). The two conventions differ by ≤ 1.6× in §6, and the majorants (§4, §5) use norms and are insensitive. The Galerkin number should be re-derived before being quoted.
4. **Omitted skew terms (drift (c) and kt·m_j).** They are skew only for the full ladder in ℓ²_k (whc §2), whereas Lemma W is stated in ℓ^∞_k.
   - Fix: run Lemma W in ℓ²_k. The block-diagonal propagator plus skew ladder part then has norm ≤ M by energy only if the blocks are themselves energy-contractive, which B (base vorticity) is not (wxi §2).
   - Alternatively, put (c) into ρ. It is O(d θE) ≤ 0.86·d·θE per whc, ≈ 0.12 θE₁ at R₀ = 300, so it adds < 10% to G.
   - [open, minor].
5. **Majorant evaluated at R₀ only (§4).** This is justified by the monotonicity check of E₁μ₀ (x/R ≤ 5 sampled, not proved). Lemma W integrates over x, so it needs no monotonicity.
6. **Gronwall uses M = sup of the block propagator**, which is float for k ≥ 1 (M₁ = 1.009 at R₀ = 100). It is not a certificate; it inherits wxi gaps (a)–(e).
7. **E₁ = e^{−νΩ²x} assumes convection at speed 1.** With U_c < 1 the true rate is νΩ²/U_c² (larger, favourable), but then the phase is detuned (§2). Neither effect is used.
8. **N = 20, grid 1101, 70–100 τ-steps.** The μ values are close to whc's Re = 50 table (e.g. μ₁ ≈ 0.78), which is expected because jt changes little, but that is **not** a like-for-like check. No N- or step-convergence study was done for μ, s_k or the Galerkin.
9. **G is computed by trapezoid on 60 log-points up to R₀ + 3000.** A rigorous version needs a monotone upper-sum bound on E₁μ, which is a trivial interval computation (not done).
10. **θ₁ ∈ [0.5, 1.5] is inherited from whc §5** (Re = 50 FD orbit, under-resolved). It is not re-measured at Re = 65. It is superseded by the x̄ input ϑ₁(R₀) of §7.
