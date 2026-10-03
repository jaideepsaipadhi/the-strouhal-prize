# 264 — Z1_Mr fallbacks: (a) absorb M[f₀] into the inverted operator, (b) larger R₀, (c) row rebalancing

Parameters: ν = 2/65, D ∈ [1.36, 1.47] (253), 1.3635 for reference, R₀ = 200 unless scanned, final weight (λ₀, R) = (0.95, 6) (255's config; g = 0.9216 at ν = 2/65), e₀ := R₀^{−½}, ε₀ = A e₀, A = D/√(4πν).
Inputs: 255 §1.3 (Z1_Mr = e₀[(F₀^r+F₁^r)Γ + B₀^rΓ_g + F₀^rC_∂τ]) and its Referee R3; 248 §2–3 (κ, drift b, κ_d); 234 §1–2 (f_D k-sups arb; f_r IND rows); A_ROUND4 l.43–57 (level-2 estimate), l.1143–1232 (r8c).
Scripts (scratchpad `a264/`, OMP_NUM_THREADS=1, PPL_NU=0.03076923076923077):
- `z1fb.py`: loads re65/agrp_r8d.py (arb config + transfer), adds the absorbed coefficients to `gammas`, and scans R₀. `PPL_D=<D> R0S="200 400 …" python3 z1fb.py`, ≈ 40 s per D.
- `fdg.py`: mpmath, sup|f_D − AG| on η ∈ [0, 20] (grid 1/20). IND.

Rows used (per 234, IND, R = 100 stand-in, r ≥ 60):
- **f_r-IND**: F₀ 0.55, F₁ 0.51, F₀τ 0.74, B₀ 1.33.
- **all-f₀ E** (255's planning): F₀ 2.74, F₁ 1.45, F₀τ 0.74, B₀ 1.33.

## 0. Finding before the fallbacks: the all-f₀ planning double-counts the Gaussian. Status: **REDUCED** (one identification to confirm)
- 255 defines M_r := M[f₀] − (T̃-part), and says the T̃-part is the f_D Gaussian. The chain's L_c = OU + εT̃ is then already the linearisation about AG. **The coefficient of M_r is f₀ − AG = (f_D − AG) + f_r.**
- The explicit part is negligible (`fdg.py`, float/IND): sup|f_D − AG| ≤ 1.15e-4 (D 1.36) / 1.24e-4 (D 1.47), and sup|∂_η(f_D − AG)| ≤ 1.7e-4 at x = R₀. Both are ∝ 1/X. The τ-rows of f_D are ≤ 1.6e-4 A (234).
- So **Z1_Mr is set by f_r alone**. 255's 0.886 used total f₀ rows, which include F₀[AG] = A ≈ 2.19. Planning with f_r rows (no ∂_τ term):

| D | Γ | Γ_g | Z1_Mr all-f₀ E (255) | **Z1_Mr f_r-IND** |
|---|---|---|---|---|
| 1.36 | 1.6994 | 4.0434 | 0.884 | **0.508** |
| 1.3635 | 1.7019 | 4.0540 | 0.885 | **0.509** |
| 1.47 | 1.7819 | 4.3868 | 0.940 | **0.546** |

- Dominant term: B₀^rΓ_g, which is 0.38–0.41 of the 0.51–0.55. Most of B₀ = 1.33 is f_r (the f_D part is 1.9e-4, 248 §2).
- **Premise to confirm:** T̃ is the same bilinear form Q(·, k₁) (−f k₁ + f∂_τk₁ − k₁′∫∂_τf) evaluated at f = AG. It must include the ∂_τ and drift pieces, not only the −Gk and G′-parts. If T̃ carries only part of Q(AG, ·), the missing part goes back into M_r with an A-size coefficient. Status: **OPEN (line check of agrp_phi's T̃ vs A_ROUND4 l.1808)**.
- The f_r rows are IND on the R = 100 stand-in. The rigorous per-‖q‖_e route is 15–35× larger (234 §2b). The R = 200 rows are POD (234's `rem234.py` command).
- C_∂τ is still OPEN (255). With the f_r rows, the F₀^r·C_∂τ term costs e₀·0.55·C_∂τ = 0.039·C_∂τ.

## 1. Fallback (a): invert L_c + e^{−τ/2}M_r (Grönwall absorption, not Neumann). Status: **first level REDUCED (formula derived here, numbers arb-in/float-out); level 2 is the binding cost**

### 1.1 First level (energy E = ⟨κk, k⟩_w, κ = 1 + e^{−τ/2}f)
The three pieces of M_r[f]k and what each costs in dE/dτ:
- **∂_τ coefficient.** κ = 1 + e^{−τ/2}f gives ⟨κ∂_τk, k⟩ = ½ d⟨κk,k⟩/dτ − ½⟨κ_τk,k⟩. Here |κ_τ| ≤ e^{−τ/2}(F₀/2 + F₀τ). The norms are equivalent: (1 − e₀F₀)‖k‖² ≤ E ≤ (1 + e₀F₀)‖k‖².
- **Zero order.** 2|⟨e^{−τ/2}(f + ∂f-terms)k, k⟩| ≤ 2e^{−τ/2}(F₀ + F₁)‖k‖² (the same bookkeeping as 248's c₀).
- **Drift.** 2⟨bk′, k⟩_w = −⟨(b′ + 2m′b)k, k⟩_w, with |b′| ≤ e^{−τ/2}F₀τ and |2m′| ≤ 3 (core m′ = η/4, |η| ≤ 6; tail m′ ≤ 0.758). So the cost is ≤ e^{−τ/2}(F₀τ + 3B₀)‖k‖².
  - No Γ_g-type loss: the drift is absorbed by integration by parts against the weight. That is the whole gain over Neumann, where B₀ multiplies Γ_g.

Result: the r8c rate εc₂ − g(1−k) becomes **ε(c₂ + c₁/A) − g(1−k)/(1 + εF₀/A)**, with
  **c₁ = (F₀ + F₁) + ½(2F₀τ + 3B₀ + F₀/2)**,
and Γ, Γ_g pick up the factor √((1+e₀F₀)/(1−e₀F₀)).
- The OU gap survives in the rate for every ε ≤ ε₀: g/(1+ε₀F₀/A) ≥ 0.886 (all-f₀ rows) and 0.9153 (f_r).
- The loss is O(e^{−τ/2}), so it only reshapes the growth window.

### 1.2 Level 2 (multiply by −L_c k; Γ₁ = 1/((1 − a)√g))
- Here κ cannot be moved to a time derivative. Write ∂_τk = κ^{−1}[...], so (κ^{−1} − 1)L_c k is a relative perturbation of the dissipation.
- The extra part of ‖R‖ in units of ‖L_c k‖ is
  **Δa = e₀[F₀/(1 − e₀F₀) + (F₀+F₁)/g + B₀·c_d]**, with c_d := sup‖k′‖_w/‖L_c k‖_w on the flux-free odd class.
- c_d: 0.943 in H (Hermite ladder, sup_{n≥3} 2(n+1)/n² = 8/9; IND for w). The crude rigorous w-bound is ‖v′‖ + 1.5‖v‖ ≤ 3.04. **c_d = 0.943 is used below. With 3.04, Δa rises by 0.197·B₀e₀/0.0707.**

### 1.3 Numbers (R₀ = 200; `z1fb.py`)

| D | rows | c₁ | Γ (base → a) | Γ_g (base → a) | Δa | a_g+d₂+Δa | Γ₁ (base → a) | b0_A (base → a) |
|---|---|---|---|---|---|---|---|---|
| 1.36 | f_r-IND | 3.93 | 1.699 → 1.830 | 4.043 → 5.263 | 0.210 | 0.781 | 2.43 → **4.77** | 18.5 → **41.0** |
| 1.36 | all-f₀ E | 7.61 | → 2.482 | → 8.342 | 0.650 | 1.221 | **FAIL** | FAIL |
| 1.3635 | f_r-IND | 3.93 | 1.702 → 1.834 | 4.054 → 5.278 | 0.210 | 0.784 | 2.44 → **4.81** | 18.6 → **41.5** |
| 1.47 | f_r-IND | 3.93 | 1.782 → 1.986 | 4.387 → 5.792 | 0.210 | 0.850 | 2.89 → **6.95** | 23.5 → **68.0** |
| 1.47 | all-f₀ E | 7.61 | → 2.752 | → 9.269 | 0.650 | 1.290 | **FAIL** | FAIL |

Readings:
- (a) sets Z1_Mr ≡ 0, but it moves the cost into the level-2 constant. **Γ₁ roughly doubles (×2.0 at D 1.36, ×2.4 at 1.47) and b0_A ×2.2–2.9.** The loop was already 1.15 at (0.95, 6), D 1.47, and 0.941 only at (0.98, 7) (Referee 255 R2). The loop is superlinear in n₀, LkJ and m₂. **(a) at R₀ = 200 is almost certainly fatal for the loop at D 1.47.** Not rerun here: r8b is not wired to the absorbed a.
- With all-f₀ rows, (a) fails outright (a > 1). Only the §0 identification (f_r rows) makes it arithmetically possible.
- Level-2 split: in Δa = 0.210 (f_r), the pieces are F₀-κ 0.040, zero-order 0.081, drift 0.089. A variable-κ level-2 argument that avoids the κ^{−1} relative loss saves ≤ 0.04.
- **Verdict (a): REDUCED; viable only for Γ, Γ_g. At R₀ = 200 it trades a Z1 ≈ 0.5 for Γ₁ ≈ 5–7. It is a net loss unless the loop has more room than it does now. It is useful combined with (b) (§2 table).**

## 2. Fallback (b): larger R₀. Status: **scaling CLOSED (arb-in/float-out, rows held fixed); interior cost POD-scale**
- Z1_Mr = e₀·(...), and Γ, Γ_g also fall, because ε₀ = A R₀^{−½}. So the decay is **faster than R₀^{−½}**.
- The f_r rows are held at their R = 100 values, which is conservative: the IND trend is 0.86 → 0.42 over r 40 → 95.

| R₀ | D | ε₀ | Γ / Γ_g | Z1_Mr f_r (B) | Z1_Mr all-f₀ (B) | (a)+(b): Γ₁ / b0_A, f_r | (a)+(b) all-f₀: a / Γ₁ |
|---|---|---|---|---|---|---|---|
| 200 | 1.36 / 1.47 | 0.155 / 0.167 | 1.70/4.04; 1.78/4.39 | 0.508 / 0.546 | 0.884 / 0.940 | 4.77/41.0; 6.95/68.0 | FAIL |
| 400 | 1.36 / 1.47 | 0.109 / 0.118 | 1.45/2.82; 1.49/3.07 | 0.264 / 0.283 | 0.491 / **0.517** | 2.10/15.7; 2.27/17.9 | 0.81/5.3; 0.84/6.6 |
| 440 | 1.47 | 0.113 | 1.47/2.91 | — | **0.477** | — | 0.80/5.1 |
| 700 | 1.36 / 1.47 | 0.083 / 0.089 | 1.32/2.06; 1.35/2.24 | 0.157 / 0.167 | 0.313 / 0.327 | 1.64/12.0; 1.70/13.0 | 0.59/2.5; 0.61/2.7 |
| 1000 | 1.36 / 1.47 | 0.069 / 0.075 | 1.26/1.79; 1.29/1.89 | 0.117 / 0.123 | 0.242 / 0.250 | 1.48/10.8; 1.52/11.5 | 0.48/2.0; 0.50/2.1 |

- **Z1_Mr < 0.5 needs:**
  - all-f₀ rows: R₀ ≥ **430** (D 1.47) or ≥ 400 (1.36).
  - f_r rows: R₀ ≳ **220** (D 1.47, interpolated between 200 and 400). At D ≤ 1.3635, R₀ = 200 is already 0.51.
- Base-chain side effect of R₀ = 400 (no fallback): Γ₁ 2.89 → 1.72 and b0_A 23.5 → 13.1 at D 1.47. **Larger R₀ also repairs the loop problem of 255 R2**, since every A-constant falls with ε₀.
- (a)+(b) at R₀ = 400, f_r rows: Z1_Mr = 0 with Γ₁ 2.27 and b0_A 17.9 (D 1.47). This is **below the current R₀ = 200 base chain**.
- **Interior cost.** The far-wake cut equals the orbit domain radius, so R₀ = 400 needs an R = 400 orbit.
  - Area ×4 at fixed h, so DOF ×4. Newton/LU time is ×8–16 (dense-block scaling). The R = 200 orbit is already pod-only.
  - It also needs re-certification of every R₀-dependent interior item: the collar/ring cut-offs, B_tail through e^{0.2η_b²} and η_b(R₀), the traces at x = R₀ (A-iii), and ‖q‖_e on the new band.
  - R = 100 → 200 moved Cd by 3–5%. R = 400 may move it again, and D is an interval anyway (253).
  - Loss check: the (1 − ν/R₀) terms and d₂ only improve. The interior residual at R₀ = 400 is unknown (**POD**).
- The R₀ = 400 orbit needs the gal/ pipeline with R = 400. The pipeline flags follow 77_GALERKIN_PIPELINE_RUNBOOK; they are not re-derived here. Status of the orbit: **POD (not run)**.

## 3. Fallback (c): weighted rebalancing of the k₁ row. Status: **CLOSED (negative) for row scaling; the only working "rebalancing" is a time weight, which is (a)**
- Z1_Mr = ‖L_c^{−1}e^{−τ/2}M_r‖ maps k₁ → k₁. It is a **diagonal** entry of the Z1 block matrix.
  - Row/column scaling S⁻¹Z1S leaves diagonal entries unchanged.
  - For a nonnegative block bound matrix, the best weighted norm is ≥ the spectral radius, which is ≥ max diagonal entry (Perron).
  - **Therefore Z1_total ≥ Z1_Mr under any row scaling.** It cannot be traded against other Z terms. Scaling only redistributes off-diagonal entries, and 255 (B) has Z1_offdiag ≡ 0 anyway.
- **Core/tail sub-rows** (split k₁ at |η| = η_b):
  - The 2×2 block has spectral radius ≥ the core–core entry. The core–core entry carries sup_{|η|≤η_b} of the f_r rows, which is where the sups sit (f_r is core-localised).
  - The core–tail entries are Gaussian-small (L²_w ramp mass, 255 √J = 0.125 before the barrier).
  - Gain ≤ the tail share of the rows. **No usable gain** (not computed further: bounded by the diagonal argument).
- **What does work: a τ-weight.** L_c^{−1} is causal (marching in τ) and the M_r coefficient decays like e^{−(τ−τ₀)/2}.
  - Split k₁ into τ ∈ [τ₀, τ₀+T] and τ > τ₀+T. The late block has Z1 ∝ e^{−T/2}.
  - The early block, in a growth-allowing norm sup e^{−μ(τ−τ₀)}, has diagonal ~ c/(g+μ) at a cost of e^{μT} on the output.
  - Optimising μ and T reproduces a Grönwall bound. **That is fallback (a) at level 1**, and it inherits (a)'s level-2 cost. It gives no independent route.

## Recommendation
1. **First, confirm §0.** Check that T̃ is Q(AG, ·) with all three pieces. Then run the POD `rem234.py` rows on the R = 200 orbit.
   - If it holds, Z1_Mr (Neumann, reading B) is **0.51–0.55 plus 0.039·C_∂τ**, not 0.89–0.95.
   - That is within reach only if Z1_chain + Z1_Mr < 1 with margin. It still needs C_∂τ and a rigorous f_r bound (the rigorous per-q route is 15–35× too large, 234).
2. **If 263 reports Z1_Mr ≥ 0.7 (all-f₀-type rows, or §0 fails):** use (b), R₀ ≈ 400–450. This is the only fallback that improves every constant at once:
   - D 1.47: base Γ₁ 1.72, b0_A 13.1; Z1_Mr 0.28 (f_r) / 0.52 (all-f₀, needs R₀ ≥ 430).
   - Combined with (a) and f_r rows it gives Z1_Mr = 0 at Γ₁ 2.27.
   - Cost: an R = 400 orbit (POD) plus re-certification of the R₀-dependent interior items.
3. **(a) alone at R₀ = 200: do not adopt.** It doubles Γ₁ and triples b0_A at D 1.47 on a loop already at 1.15. With all-f₀ rows it fails (a > 1).
4. **(c): drop.** Diagonal floor, proved above.

## Summary
| item | result | status |
|---|---|---|
| §0 double count | M_r coefficient = f₀ − AG; sup\|f_D − AG\| ≤ 1.3e-4. Z1_Mr (f_r rows) 0.508 / 0.509 / 0.546 at D 1.36 / 1.3635 / 1.47, vs 0.88–0.94 all-f₀ | **REDUCED** (T̃ ≡ Q(AG,·) line check OPEN; f_r rows IND; C_∂τ OPEN) |
| (a) absorb M_r | rate ε(c₂+c₁/A) − g(1−k)/(1+εF₀/A), c₁ = F₀+F₁+½(2F₀τ+3B₀+F₀/2); gap survives (≥ 0.886). f_r: Γ 1.83–1.99, Γ_g 5.26–5.79, Γ₁ 4.8–6.9, b0_A 41–68. all-f₀: a > 1, **FAIL** | **REDUCED**; not viable alone at R₀ 200 |
| (b) larger R₀ | Z1_Mr < 0.5: R₀ ≥ 430 (all-f₀) / ≳ 220 (f_r); R₀ 400 base Γ₁ 1.72, b0_A 13.1 (D 1.47); (a)+(b) at 400: Γ₁ 2.27 | scaling **CLOSED** (arb-in/float-out); interior **POD** |
| (c) row scaling | Z1 ≥ diagonal Z1_Mr under any scaling; the τ-weight version = (a) | **CLOSED (negative)** |

02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 263/264
(Hostile referee; same section appended to 263 and 264. Scripts rerun: `a264/z1fb.py` at D 1.47, R₀ 200/400/430 — reproduces every 264 number used below.)

**R1. 263 vs 264 are the same quantity; no real disagreement.** Both define Z1_Mr = e₀[(F₀+F₁)Γ + B₀Γ_g + F₀C_∂τ] with coefficient f₀ − AG. Differences are inputs only:
| | config | rows F₀/F₁/B₀ | Γ_g (D 1.47) | no-∂τ Z1_Mr | ∂τ term (C_∂τ = m₂ ≈ 14.4) | total |
|---|---|---|---|---|---|---|
| 263 | (0.98, 7) | 0.382/0.425/1.334 (246 flux-matched) | 4.29 (interval) | 0.506 | 0.390 | 0.896 |
| 264 | (0.95, 6) | 0.55/0.51/1.33 (234) | 4.39 | 0.546 | 0.039·m₂ ≈ 0.56 (m₂ of (0.95,6) is larger still) | **≈ 1.1** |
264's 0.51–0.55 is **not** an improvement on 263; it is 263's "without ∂τ" column on worse rows and the looser config. With the ∂τ term, 264's rows give Z1_Mr > 1 at D 1.47. 264 §0's "0.886 → 0.51" gain is real only for the Γ-term (both docs agree B₀ and ∂τ terms are pure f_r).

**R2. 264's premise T̃ ≡ Q(AG,·) with all pieces: CONFIRMED by reading (not a line-by-line arb check).** agrp_phi.py / A_ROUND4 l.371–377: the chain linearises (I − εT₀)f_τ = Lf − εGf, so after d: (I − εT̃)φ_τ = L_φφ − εG̃φ. The ∂τ-coefficient piece at AG **is** εT̃ (on the left), the zero-order piece is G̃, and the drift piece ∫₀^η∂_τ(AG) ≡ 0. Nothing A-sized leaks back into M_r. Status: CLOSED (structural), the §0 identification stands.

**R3. C_∂τ = m₂.** Right order, wrong space as written. f_r∂_τk is not bounded on sup_τL²_w (∂_τ unbounded); the only meaningful Neumann is right-preconditioned, ‖M_r L_c⁻¹h‖ ≤ e₀F₀·m₂‖h‖, and m₂ bounds ∂_τL_c⁻¹h only in window-L². So C_∂τ = m₂ is correct **iff** the data norm is window-L² — 263's OPEN flag is correct and binding. Neither doc may drop this term; 264 §2's R₀ table omits it throughout (see R5).

**R4. Joint vs sequential.** A Neumann series (I + L_c⁻¹M_r)⁻¹L_c⁻¹ **is** reading (S) by definition; (J) is the "fold into Grönwall" lever (263 §4.1 = 264 (a)), not a Neumann. So the relevant tolerance for the current structure is (S): **z < 0.051 at D 1.47, 0.32 at D 1.36**. Caveat against 263: (S) as run scales n₀, n₁, LkJ, m₂ by the level-1 1/(1−z). Level-2 quantities (Γ₁, m₂) need Z1_Mr measured in the level-2/∂τ norms, which is ≥ the level-1 value (M_r has a ∂τ and a drift piece). So 0.051 is an **upper** bound on the tolerance; the truth is tighter. Either way, 0.75–1.1 vs ≤ 0.05 at D 1.47: fails by ≥ ×15.

**R5. 264(b) spot-check.** Reproduced exactly: R₀ 400, D 1.47 base Γ₁ 1.7172, b0_A 13.116, Z1_Mr (no ∂τ) f_r 0.283 / all-f₀ 0.517; R₀ 430 all-f₀ 0.487 (so "≥ 430" OK). But: (i) all numbers exclude the ∂τ term (at R₀ 400 ≈ e₀F₀m₂(400) with e₀ = 0.05; m₂(400) not computed — must be); (ii) "Z1_Mr < 0.5" is the wrong target — the target is the (S) loop tolerance at the new R₀, which was not computed (loop at R₀ 400 not rerun; b0_A 13.1 < 16.6 suggests a larger margin, unquantified). The "(b) repairs every constant" claim is CLOSED only as scaling of the A-constants, rows held fixed; everything interior is POD.

**R6. 264(c) diagonal argument. ACCEPTED** with one correction: the Perron bound applies to the nonnegative block **bound** matrix; it shows no scaling of *that bound* helps, not that the true operator norm can't be smaller. Conclusion (drop (c)) stands; τ-weight = (a) is correct.

**Verdict.** Core Z1 with Neumann at R₀ = 200 is **FATAL at the IND level** (not proved fatal: rows are R = 100 stand-in). Needed at D 1.47: Z1_Mr ≲ 0.05 (upper bound); have 0.90 (263 rows) – 1.1 (264 rows), ∂τ term alone 0.39–0.56 ≫ budget. No plausible x ≥ 200 row decay gives ×15–20.
**Recommended route:** (1) abandon Neumann for M_r; (2) primary = 263 §4.1 / 264 (a) Grönwall absorption **combined with** (b) R₀ ≈ 400: (a)+(b) f_r at D 1.47 gives Γ₁ 2.27, b0_A 17.9 (reproduced) — rerun the r8b/r8c loop with the absorbed a at R₀ 400 before anything else (light, arb); (3) settle the κ-route/window-L² lemma for the ∂τ piece (needed by (a) too, since c₁ uses F₀τ); (4) POD: f_r rows on R = 200 orbit (rem234.py) and an R = 400 orbit. (a) alone at R₀ = 200: reject (Γ₁ 6.95, b0_A 68.0, reproduced).
