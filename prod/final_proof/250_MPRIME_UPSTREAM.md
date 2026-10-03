# 250 — Lemma M′ repaired: resolvent (upstream-safe) barrier, upstream exponential piece, k = 1 factor

Inputs: 242 §3 (Lemma M′) and Referee 242 R3 (M′ → REDUCED: a non-increasing majorant of σ on ℝ has infinite integral); 232; 197 / A_ROUND4
l.1867 (Lemma V identity (∂₁ − νΔ)e^{−βd} = e^{−βd}(β/r)[d(1−2νβ)+ν], d = r − x); A_ROUND4 l.1572 (Lemma V for the base flow, V1/V2 reduced).
Parameters: ν = 2/65, D = 1.3635, R = 200, β = 13 (Lemma V), β_H = ⅛ (H_β), u_* = 0.834, γ₁ = 4.75e-3 (IND, 242), C_β = 1.583.
C² cut convention: not involved (no cut-off in this doc).

## 0. Summary
| # | item | status | key number |
|---|---|---|---|
| 1 | Kato step for the complex equation (iΩk term) | CLOSED | Re(ω̄·iΩkω/\|ω\|) = 0 |
| 2 | Lemma M″ (resolvent barrier, replaces monotone majorant) | **CLOSED as a lemma** (hypothesis inf_D Ū_x ≥ u_* as in 242) | sup\|ω\| ≤ max_{r=R}\|ω\| + u_*⁻¹∫_ℝσ, no majorant |
| 3 | upstream source ∫_{−∞}^{x₀}σ | REDUCED (gradient form of Lemma V, constant G_V not computed) | ≤ U_up·G_V·e^{−65}/13 at x₀ = R − 5 |
| 4 | Prop U: upstream exponential weight with TRUE drift on {x ≤ 0} | CLOSED given sup_{x≤0, r≥R}\|Ū − e₁\| ≤ 0.09 (REDUCED to base-flow sup) | \|ω_k\| ≤ (S_* + K)e^{−β′(r−x−R)} |
| 5 | global 2-D exponential barrier e^{−β′(r−x)} with true drift (rewritten v56, §5; row fixed v60 by 277) | drift: **NOT an obstruction** (v55 "NEGATIVE" retracted — sign of w₁ was lost); barrier **OPEN** — obstruction is the boundary trace on r = R (needs \|ω_k\| ≤ Me^{−2β′R} at θ = π) | condition r·w₂² ≤ 2ν(a − sup\|w₁\|): β′ = 8 passes (Oseen ×30, bootstrap ×4.4); β′ = 13 Oseen only |
| 6 | k = 1 factor | 3.40 → **3.48** (constant-G, lens incl.) ; **1.42** if sup\|∇Ω̄\| ∝ x^{−3/2} incl. w_A row (IND) | was 3.4 (242 §3 also prints 0.27 — inconsistent, see §5) |

## 1. Kato (complex case)
Equation: (iΩk + Ū·∇ − νΔ)ω_k = s_k, ω_k complex. Where ω ≠ 0: Re(ω̄ Lω)/|ω| = (Ū·∇ − ν Δ)|ω| + ν|∇ω|²_⊥/|ω| ≥ (Ū·∇ − νΔ)|ω|
since Re(ω̄·iΩkω) = 0. Distributionally (Kato, Δ|ω| ≥ Re(sgn ω̄ Δω), ω ∈ H¹_loc ∩ C²): **(Ū·∇ − νΔ)|ω_k| ≤ |s_k| in D**. The oscillation
drops out entirely; no k-dependence survives in the barrier. CLOSED.

## 2. Lemma M″ (replaces M′)
**Hypotheses.** D = {r > R}; div Ū = 0 not needed; Ū_x ≥ u_* > 0 on D; ω → 0 at ∞; σ(x) := sup_{y:(x,y)∈D}|s| ∈ L¹(ℝ).
**Barrier.** κ := u_*/ν. g(x) := κ∫_x^∞ e^{−κ(t−x)}σ(t)dt ≥ 0 (resolvent of 1 − κ⁻¹∂ₓ), B(x) := u_*⁻¹∫_{−∞}^x g.
- g′ = κg − κσ ⇒ **g − κ⁻¹g′ = σ exactly**; ∫_ℝ g = ∫_ℝ σ (Fubini, ∫κe^{−κs} = 1).
- LB = Ū_x g/u_* − νg′/u_* ≥ g − κ⁻¹g′ = σ ≥ |s| (uses g ≥ 0, Ū_x ≥ u_*). **No sign condition on σ′; no majorant.**
- 0 ≤ B ≤ u_*⁻¹∫_ℝσ, B → 0 as x → −∞.
**Comparison.** v = |ω| − B − m, m = max_{r=R}|ω|: (Ū·∇ − νΔ)v ≤ 0, v ≤ 0 on r = R, limsup_{∞} v ≤ 0 (ω → 0, B ≥ 0). Weak maximum
principle on D ∩ {r < ρ} with v ≤ δ on r = ρ for ρ ≥ ρ(δ), δ → 0. ∎
  **sup_D|ω_k| ≤ max_{r=R}|ω_k| + u_*⁻¹∫_ℝσ,  and pointwise |ω_k(x,y)| ≤ m + u_*⁻¹∫_{−∞}^x g.**
This is exactly the 242 statement, now with the referee's objection removed: the smoothing kernel κe^{−κs} (length ν/u_* = 0.037) does what
the monotone majorant was meant to do. **R3 resolved. Status: CLOSED as a lemma.** Remaining hypothesis inf_D Ū_x ≥ u_* = 0.834 over ALL
of D (sides/upstream included: potential part 1 ± 1/R², Oseen source |·| ≤ D/(2πR) = 1.1e-3; wake deficit ≤ ε(R) = 0.155 gives 0.845 ≥ u_*
— 242's input, unchanged, IND via w_A row).

## 3. Upstream source (x < x₀)
s = −u_k·∇Ω̄ − N_k. Take x₀ = R − 5. For x ≤ x₀ every point of the D-slice has d = r − x ≥ R − x ≥ 5 (and d ≥ 2|x| for x ≤ −R).
Needs **Lemma V′: |∇Ω̄| ≤ G_V e^{−βd} on {d ≥ 5, r ≥ R}**, from Lemma V + interior parabolic/elliptic gradient estimate on unit balls
(β = 13 ⇒ the ball costs e^{13}, absorbed by G_V). Then
  ∫_{−∞}^{x₀}σ ≤ U_up·G_V∫_{−∞}^{x₀}e^{−β(R−x)}dx = U_up G_V e^{−65}/13 ≈ 4e-30·U_up G_V.
Negligible for any sane G_V, but **REDUCED**: G_V not computed; U_up = sup|u_k| upstream is the velocity-off-strip gap common to 232/242
(ψ = harmonic(trace) + Γ∗(ω1_D), phase-aware) — not repaired here. N_k upstream: same structure (products of k-modes), same status.

## 4. Prop U — 2-D upstream exponential weight with the true drift
Ū = e₁ + w. ∇d = (x/r − 1, y/r), |∇d|² = 2d/r. With a := 1 − 2νβ′:
  (Ū·∇ − νΔ)e^{−β′d} = β′e^{−β′d}[(da + ν)/r − w·∇d] ≥ β′e^{−β′d}[a·d/r − |w|√(2d/r)].
On D_up := D ∩ {x ≤ 0}: d/r ≥ 1, √(2d/r) ≤ 2 ⇒ bracket ≥ a − 2|w|_∞. At β′ = 13: a = 0.2; need |w|_∞ ≤ 0.09 on D_up (true: ~1.1e-3).
**Prop U.** B_U := (S_* + K)e^{−β′(d−R)}, S_* = right side of M″, K := sup_{D_up}|s|e^{β′(d−R)}/(β′(a − 2|w|_∞)) (finite for β′ ≤ β by
Lemma V′; K ≤ U_up G_V e^{−βR}/(β′·0.198)). On ∂D_up: arc (d ≥ R) and line x = 0 (d = r ≥ R) ⇒ B_U ≥ S_* ≥ |ω|. Comparison as in §2:
  **|ω_k(x,y)| ≤ (S_* + K)·e^{−β′(r − x − R)} on {x ≤ 0, r ≥ R}**, i.e. ≤ e^{−2β′|x|}-decay upstream, e^{−β′(r−R)} on the sides.
Status: CLOSED given (i) |w|_∞ ≤ 0.09 on D_up (REDUCED to base-flow sup, Lemma V hypotheses V1/V2) and (ii) G_V (Lemma V′, REDUCED).
With 1 − x₀/R replaced by t₀ for a line x = x₁ > 0 the same holds with bracket ≥ a t₀ − 2|w|: at x₁ = R − 5, t₀ = 0.025, a t₀ = 5e-3 vs
2|w| ≈ 2.2e-3 off-wake — valid only off-wake, so x₁ = 0 is the stated version.

## 5. Global 2-D exponential barrier with the true drift — REWRITTEN v56 (Referee 250 R4; 257 §4)
The v55 text bounded w·∇d by |w||∇d| and lost the sign of w₁; its "negative finding" (|w|²r ≤ 2aν, fails 4.81 vs 0.0615) is **RETRACTED**.
Supersedes row 5 of §0 (row 5 now reads: "NEGATIVE for the stated reason: retracted. Obstruction = boundary trace (OPEN)").
Exact: −w·∇d = w₁t − w₂y/r, t = d/r = 1 − x/r, |y/r| = √(t(2−t)) ≤ √(2t). Hence
  (Ū·∇ − νΔ)e^{−β′d} ≥ β′e^{−β′d}[(a − |w₁|)t − |w₂|√(2t) + ν/r],  min_t ⇒ **condition r·w₂² ≤ 2ν(a − sup|w₁|)**, a = 1 − 2νβ′.
| β′ | a | 2ν(a − 0.155) / (a − 0.167, D = 1.47) | r w₂² Oseen (r\|w₂\| ≤ 0.38, r = 200) | with bootstrap r\|w_{A,2}\| ≤ 0.6 |
|---|---|---|---|---|
| 8 | 0.508 | 2.17e-2 / 2.10e-2 | 7.2e-4 ✓ (×30) | 4.8e-3 ✓ (×4.4) |
| 13 | 0.200 | 2.8e-3 / 2.0e-3 | 7.2e-4 ✓ | 4.8e-3 ✗ |
(sup|w₁| ≤ 0.1129·D + a_U, 257 §3; the D-rows use a_U = 0.) **The drift does NOT obstruct the global barrier e^{−β′(r−x)}** (β′ ≈ 8, w in the
Oseen + bootstrap class). In the wake r − x ≈ νη²/2, so it would give |ω_k|² ≲ e^{−β′νη²} with β′ν = 0.246 > β_H = ⅛ — exactly the Gaussian
η-decay of the true ω_k that the H_β tail needs (any β′ > β_H/ν = 4.06 suffices in the exponent).
**The real obstruction is the boundary trace** (251 §2.2): comparison needs |ω_k| ≤ M e^{−β′(R−x)} on r = R, i.e. ≤ M e^{−2β′R} = e^{−3200} at θ = π
(β′ = 8, R = 200; still e^{−1624} at β′ = 4.06). A uniform NK-ball sup on the circle cannot certify this; the source s_k must also be e^{−β′d}-weighted.
Trace-localised variant (exponential barrier on a parabolic wake region {s ≤ s₀}, 251's polynomial barrier outside, M ≥ e^{β′s₀}×(poly bound)
on s = s₀): not done; it would give Gaussian decay only for |η| ≤ √(2s₀/ν), and the H_β tail beyond still needs a decaying bound. **OPEN.**
Lemma V (Oseen drift, w = 0) is unaffected.

## 6. k = 1 factor (recomputed)
σ(x) ≤ sup|U₁|(x)·G(x) (+σ_N), sup|U₁| ≤ C_β x^{−½}A₁(R)e^{−γ₁(x−R)} (Lemma S, IND closure), G(200) = 1.345e-2.
| variant | ∫σ / (C_βR^{−½}A₁(R)) | factor = /u_* (u_* = 0.834) | factor at u_* = 0.80 | status |
|---|---|---|---|---|
| 242 (G constant, 1/γ₁) | 2.832 | 3.395 | 3.540 | structure valid via M″ |
| + lens x ∈ [R−5, R] (crude: full G, full sup\|U₁\|) | +0.071 | **3.48** | **3.63** | lens velocity REDUCED (common gap) |
| + upstream x < R − 5 | +O(e^{−65}) (G_V ≤ 283, 257 §2) | 3.48 | 3.63 | REDUCED (Lemma V′ inputs) |
| G(x) = 1.345e-2 (R/x)^{3/2} (w_A row assumed ≤ same rate) | 1.112 | **1.42** | **1.48** | IND (w_A-row decay unproved) |
| γ₁ = 4.77e-3 / 3.83e-3 (β ¼ / v29) | — | 1.33 / 1.47 (+0.085) | — | IND |
u_* = 0.834 is not attainable at D = 1.47 (257 §3: inf Ū_x ≥ 1 − 0.11293·D − a_U = 0.8340 − a_U); the u_* = 0.80 column needs a_U ≤ 0.046 / 0.034 (D = 1.3635 / 1.47).
Resolvent smoothing costs nothing in ∫ (∫g = ∫σ). 242 §3's "0.27" is inconsistent with its own table (Referee R5 confirms) — use 3.48 (safe) / 1.42 (IND).
**Tail certification of 242 §4** (|ω_k| ≤ W_k controls ∫_{|η|>ETA}|φ|²e^{βη²}): M″ gives the unweighted sup only. Corrected reason (v56): the
maximum principle CAN supply the Gaussian η-decay as far as the drift is concerned (§5: r w₂² ≤ 2ν(a − |w₁|) holds in the wake with margin ×4–30
at β′ = 8); what it cannot supply is the weighted boundary datum e^{−β′(R−x)} on r = R (e^{−2β′R} at θ = π), plus an e^{−β′d}-weighted source.
Item stays **REDUCED/OPEN** — obstruction = boundary trace, not the drift.

## 7. What remains
1. inf_D Ū_x ≥ u_* over all of D (IND via w_A row).
2. Lemma V′ constant G_V; |w|_∞ ≤ 0.09 on {x ≤ 0} (base-flow sups).
3. sup|u_k| in lens/upstream/off-strip (phase-aware Γ∗(ω1_D)) — common 232/242 gap, untouched.
4. x^{−3/2} decay of the w_A row of ∇Ω̄ (for 1.42); else use 3.48.
5. Gaussian decay of true ω_k in η for the H_β tail (Theorem-A analogue, k ≠ 0) — OPEN/REDUCED, not reachable by barriers.
No POD work needed for this doc (all numbers: mpmath quadrature, <1 s).

## Referee 250/251/252
Hostile pass, Sept 30. Checks are by hand and with one-line floats (IND). This section is appended identically to 250, 251 and 252.

**250**
| item | verdict |
|---|---|
| R1 Kato, complex case | **Agree, CLOSED.** Re(ω̄·iΩkω) = 0. The identity Re(ω̄Lω)/\|ω\| = L\|ω\| + ν\|∇ω\|²_⊥/\|ω\| has the correct sign. |
| R2 Lemma M″ | **Agree as a lemma.** g − κ⁻¹g′ = σ, ∫g = ∫σ, and LB ≥ σ each check. B depends on x only, so Ū·∇B = Ū_xB′. No sign on Ū_y is needed. **The hypothesis inf_D Ū_x ≥ 0.834 is not "IND via the w_A row".** It needs sup_D\|w_A\| ≤ ~0.011 on ALL of D, including U = {r>R₀, x<R₀}. 251 §2.3 marks a_U = sup_U\|w_A\| **OPEN**. So M″'s hypothesis is REDUCED to an OPEN item. Downgrade row 2 to "CLOSED as a lemma; hypothesis OPEN on U". |
| R3 Prop U | Agree, conditional as stated. |
| R4 Negative finding §5 | **The reason given is wrong.** It bounds w·∇d by \|w\|·\|∇d\| and so loses the sign of w₁. Exactly: −w·∇d = w₁t − w₂y/r with t = d/r and \|y/r\| ≤ √(2t). The bracket is therefore ≥ (a − \|w₁\|)t − \|w₂\|√(2t) + ν/r. The condition becomes **r·w₂² ≤ 2ν(a − sup\|w₁\|)**, not \|w\|²r ≤ 2aν. In the wake, w₁ ≈ −ε (0.155) and r\|w₂\| ≲ 0.38 (Oseen; 251 C2). At β′ = 8, a = 0.508 and the right side is 2.1e-2. The left side is 7.2e-4 (Oseen) and 4.8e-3 (with 251's bootstrap r\|w_{A,2}\| ≤ 0.6). **The drift does NOT obstruct the global e^{−β′(r−x)} barrier.** That barrier would give \|ω\|² ≲ e^{−β′νη²} with β′ν = 0.246 > β_H = ⅛, which is the Gaussian η-decay that §6 calls unreachable. The **real** obstruction is the one in 251 §2.2: the data on r = R must satisfy \|ω\| ≤ Ce^{−β′(R−x)}, i.e. e^{−β′·2R} at θ = π, and the NK ball cannot certify that. Rewrite §5 and §6 accordingly. Row 5 becomes "NEGATIVE for the stated reason: retracted. Obstruction = boundary trace (OPEN)." A trace-localised variant (exponential barrier on a wake sector, with the polynomial barrier of 251 outside) is worth one line. It is not done. |
| R5 k=1 factor | Numbers reproduce: 2.832/0.834 = 3.396, +0.085 gives **3.48**, and 1.112/0.834 + 0.085 gives **1.42**. The finding that "0.27" in 242 is inconsistent stands. |

**251**
| item | verdict |
|---|---|
| R6 Constant | 2.83·5.766·√32.5 = **93.03**, not 93.95 (a 1% slip). Both instances still reproduce: **0.043 / 0.082**. |
| R7 C_cac = 7.234 | Reproduces. Agree (PROVED modulo the standard absorption). |
| R8 BOOKKEEPING (§1.5): **ANSWERED.** | Group A's k=0 data include the Reynolds forcing. A_ROUND4 l.1093 has (Y_A) with g = Σω_{−j}u_j^⊥ and q = Σu_j·∇ω_{−j}, and "row G_k must be added". ROUTE_B_MATH l.7 (Lemma A) and B_ROUTE l.20 say "k=0 block fed only by the Reynolds stress". ASM_T2REG l.81 confirms reading G (F_ext = Reynolds stress in ‖F‖_Y). **So the first alternative holds: N0 ≥ Γ·‖q‖, which is O(A₁²), NOT residual-sized.** Consequences: (i) 243 §3 / R6 "N0 ~ 2e-5" is **withdrawn**. (ii) σ_R is not double-counted: it enters H2 as the local source, while N0 enters through the similarity rows. **But both are now O(A₁²).** Lemma G ≈ 93√(G·σ) then scales like A₁², not √(residual·A₁²). (iii) The 232 target ∇w_A ≲ 1e-2 on r ≥ 200 is **not reachable by this route**, unless it is split as w_A = w_R (explicit Reynolds response, computed/quadrature) + w_res (residual-sized). **Recommendation:** subtract an explicit Oseen response to −curl⟨u′·∇u′⟩ built from x̄ and put only the remainder in Theorem A. This is the same structure as the Oseenlet split. **Status: OPEN → REDUCED to the split.** |
| R9 Collar splice | Agree, CLOSED as a lemma. It needs the one-sided rows on U, which are OPEN. |
| R10 Barrier on U (p ≤ ν/2) | The s = 0 line check holds: only ν/(2r)·(something) survives, and p = 0.012 fails in the table, consistent with ν/2 = 0.0154 minus the drift terms. The grid is IND; the minimum at s = 0.005 needs an s ∈ [0, 5e-3] refinement. The script's s-grid starts at 0, so this is covered. Agree, CLOSED (lemma), margin IND. |
| R11 K∗(ω_A1_D) on U | Agree, OPEN. |

**252**
| item | verdict |
|---|---|
| R12 Inventory | Verified: 00_THEOREM l.26 is indicative only; FF_ST/FF_DRAG at gal_checks l.38/533; run_gal.sh l.71 = 0.1375–0.1403 / 1.34–1.40. The ledger l.869 misattribution stands. |
| R13 Prize | Agree: no St range is required, and (e) is a branch check only. |
| R14 Domain direction (§2c point 2) | **Contradicted by the repo's own FreeFEM data.** The finite-domain FreeFEM gives St 0.1394–0.1397 / C_d 1.362–1.367 (gal_checks). The large-domain FreeFEM gives 0.1442 / 1.4645. The larger domain gives larger St and C_d there too, the same direction as R=100→200. Point 2 is therefore not evidence for resolution over domain. Remove it or reverse it. The pair is still confounded (point 3 stands). |
| R15 Confounding | Agree. The degree-14 run shows that degree moves St by only 4e-4. It fixes the element count at 19 on [1,200], so wake element length stays ~2× that of R=100. **It does not address element density.** POD test (i) is the right one. |
| R16 Window | Agree: [0.135, 0.150] / [1.30, 1.50], tol 0, plus an INFO row. |
| R17 Side flag D | **CONFIRMED, and sharper.** agrp_r8c l.41 uses `arb(_D)`, a point value, not an interval. 1.3635 is the **small-domain FreeFEM drag** (window 1.362–1.367). All orbits give 1.391–1.456 (+2–7%). A = D/√(4πν) scales linearly. Every group-A constant is at the wrong D and is not enclosure-valid. **Required:** set PPL_D to the certified interval [D̄ ± r_D], run as an arb ball, and re-run agrp_*. **OPEN (blocking for group-A numbers).** |
