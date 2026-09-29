# 107 — Ledger deletions: B9, B13, 98 F-2 / G_P, gal_bc row-B symbol error

2026-09-28. Sources read: ROUND_V22_CONTEXT, 02_LEAF_LEDGER v17–v23, REFEREE_LOG (80–81, v21, v22 all, 101, 103/104), 70, 74, 80, 81, 90, 93, 98, 103, scripts/gal/gal_bc.py and defect_dd.py. **02_LEAF_LEDGER.md not edited.** No numerics; each item is a logical-dependency argument.

## 0. Summary

| item | verdict | absorbed into |
|---|---|---|
| B9 (isolated small σ of L₀, 6.9e-8, collocation) | **DELETE-with-absorption** | B8 (production run of Theorem B at k = 0, `b8_drag0.py` on x̄) + NK assembly (Z₀ through ‖𝒜‖). One engineering fallback note moves to B8. |
| B13 (QF budget) | **DELETE-with-absorption** (route P) | B12 (whole defect ‖F(x̄_G)‖, both components) + pipeline (x̄ is a converged physical Galerkin element). Route W: re-open only if chosen; requirements in §2.3. |
| 98 F-2 (T-row P̃ jump) and g←P̃ trace constant G_P | **DELETE** | nothing (structurally zero, Thm 103-1). The r = 98 Dirichlet-pin question is moot. 103's own ×99 price stays under EXTERIOR COUPLING; its velocity-form requirement attaches to B12. |
| gal_bc row-B ring-symbol error 3.9e-4 | **DELETE-with-absorption** | pipeline (GAL_DTN=exact default at M ≥ 350; sync defect_dd/gal_jac to the exact row) + B12 (book the DtN closure error with the ssrc closure-model gap). No arb check of X needed if X is frozen as operator data (§4.3). |

---

## 1. B9 — isolated small σ_min(L₀)

### 1.1 What the proof uses at k = 0
The NK inequality (01) consumes only the quantities Y, Z₀, Z₁, Z₂ built from an **approximate inverse 𝒜** and certified bounds on it. At the core level the chain is:

1. **74 Lemma (perturbation)**, 56 Theorem 1: for each block L_k, certinv2 certifies T ≥ |L_k*⁻¹|w, hence *invertibility* of L_k* and ‖L_k*⁻¹‖_w ≤ β/(1−θ). This is a conclusion of the certificate, not a hypothesis.
2. **81 Lemma B′** items 1–4: hypotheses are (a) every block of A_BD invertible — supplied by (1); (b) γ ≠ 0 — supplied by 90 Theorem B with U = u₁, V = −φ₁ᵀ, C = 1 (90 §2.4: 𝐒 ∌ 0 *is* "γ enclosed away from 0"); (c) Ŝ invertible — the b×b arb inverse of 90 (B4). Conclusion: exact inverse of M_BD, with Z₀ = ‖𝒜_{·f}A_off‖ (item 4).
3. **k = 0 bordered by D** (81 §1.2, 90 §3b): Theorem B with the drag border; output |M_D*⁻¹|[w; w_b] ≤ [T + (|W̃|+ΔW)Σℓ; Σℓ], and s_D enclosed (C6b).

None of (1)–(3) assumes a spectral gap, a count of small singular values, or a bound σ_min ≥ c. The only kernel/Fredholm statement in the border lemmas is **81 Lemma B′ item 6** (ker A = span t, φ·t ≠ 0, ℓ·u ≠ 0), which 81 labels "exact-core version, used only as a sanity statement"; the proof path uses items 1–4 with A_BD, whose invertibility is certified directly. 70 Lemma B item 5 (the same kind of statement) is superseded by B′ (REFEREE 80–81: "Lemma B′ ✓ … corrected item 5"). 01 mentions λ_amp only for the amplitude-cap discussion (N5.1), not the k = 0 core. **So no spectral input beyond the certified bounds exists.**

### 1.2 The dichotomy
Let σ be the observed isolated singular value (81 §1.3 table, collocation on non-orbit states; REFEREE 80–81 "unresolved").
- **(a) Artifact of the collocation discretisation.** The certified object is the *Galerkin* k = 0 block of gal_jac on doc 80's layout (90 S1–S2: "the true Galerkin k = 0 Jacobian", with L₀ᴰ − L₀ − uvᵀ = 0 exactly). A collocation singular value is not an eigen/singular value of that operator and enters no inequality. Irrelevant.
- **(b) Present in the Galerkin L₀ (or L₀ᴰ).** Then ‖L₀⁻¹‖_w is large, so certinv2's T is large, or Theorem 1 fails (no certificate). Large T enters the NK constants only through ‖𝒜‖ in Z₀ = ‖𝒜_{·f}A_off‖, in Z₂, and in the Y = ‖𝒜F(x̄)‖ multiplier. A failed certificate means the B8 production run fails. Either way the effect is *already an output* of B8 + NK assembly. It is never a hidden assumption. 70 §4 point 1 says this explicitly ("‖Ŝ⁻¹‖ exposes it automatically; nothing is hidden"). 81 §1.4 says it too ("certinv2 will see directly as a large ‖(L₀ᴰ)⁻¹‖_w").

### 1.3 γ ≠ 0 and s_D ≠ 0
These are the only nondegeneracy scalars in the chain. Both are **B8** outputs: γ from Theorem B at k = 1 (90 C6), s_D from Theorem B at k = 0 (90 C6b). Their production values are 90 §7's OPEN row ("s_D, γ on the production Re = 65 orbit", command `b8_drag0.py`). B9 adds nothing to that row.

### 1.4 What moves to B8 (completeness, not soundness)
Theorem B certifies L₀ *unbordered* first (90 §2.3 cost (i)). If a Galerkin mode existed that D-bordering lifts, L₀ could fail certification while M_D is fine. 81 §1.4 says the observed mode is D-independent (overlap ≤ 3e-6), so the risk is small. The fallback is still one line: run Theorem 1 directly on the bordered matrix, which 81 §1.3's arrowhead spec allows. 81's acceptance test (isolation < 10, ‖(L₀ᴰ)⁻¹‖_w within ×10 of k = 1) is a **budget diagnostic** of B8's production output. It is not a separate proof obligation.

**Verdict: DELETE-with-absorption.** Nothing independent remains. Add to B8: "production run reports ‖(L₀ᴰ)⁻¹‖_w, s_D, γ; if Theorem B fails at step (B1) only, retry Theorem 1 on M_D directly."

---

## 2. B13 — QF budget

### 2.1 What QF is
67 §2.2 defines (QF)_n = ⟨F, t_n⟩ for physical core tests t_n, i.e. QF is the **core-tested component of the defect F(x̄)**. 80 Lemma QF bounds it by η_k‖f̃_k‖ **only when x̄ is stored and polished in the w-frame** (route W, test space W ≠ Test(J)). That is the only situation in which QF is a *derived* quantity that needs its own budget: Y_S,QF = A_core·η·‖f̃‖ (80 §1.2; REFEREE 66–67 MAJOR).

### 2.2 Under route P it is a component of the measured defect
Route P (80 §1.4 decision, 93 §2 "route P stands", v18/77 pipeline): x̄ = x̄_G ∈ J is solved with physical tests. Then:
- **Y.** F(x̄_G) = QF(x̄_G) + (I−Q)F(x̄_G). Both components come from the one arb/dd evaluation of the full residual. defect_dd.full_residual covers all Galerkin rows, the closure rows and the phase row. Y_S uses ‖C·QF‖ and Y_T uses ‖(I−Q)F‖ (67 §2.1, 75's Schur split). QF(x̄_G) is the Newton/refinement floor (80 §1.4: ≤ 2⁻⁷⁰-relative after 76 §2.3's refinements). It is *measured*, not estimated, so no η, no phase transfer and no A_core·η‖f̃‖ term arises. REFEREE 80–81 put it this way: "tautological … the whole cost moves to Y_T".
- **Z₀, Z₁, Z₂.** These depend on DF(x̄), D²F and 𝒜, never on F(x̄) (01; 81 B′ item 4). QF has no Z-entry under either route.
- **What remains** is ‖(I−Q)F(x̄_G)‖ ≤ F_T^max (93 §1: 3.4e-12 at the 78 closure constants, lower at current constants), together with the resolution requirement K ≥ 29 (≥ 33 for derived targets; REFEREE v22 93 (i)) and the unresolved spatial margin at tight targets (93 (ii)). These are the **B12 defect target** plus **pipeline resolution**. 93's own status table already files the targets under B12.

### 2.3 If route W is ever used
It would need all of the following:
- (i) Book Y_S,QF = a_S·η_k·‖f̃_k‖ in Y_S, with η_k certified. 80 Lemma QF: η_k = sup_t dist(e^{−ikS}t, W)/‖t‖ needs an *enclosed* sup, not the SVD estimate. The t must be the −PΔ tests (80 §11 OPEN).
- (ii) η ≤ 0.07–0.085 (93 §2). That means the trial margins Δp ≈ 1.25κh + 8 (+64 at k = 25) and ΔM up to +1559 at r = 100 (80 §1.3).
- (iii) A certified phase transfer e^{ikS} with a truncation bound (67 §2.2 "route PROVED; bandwidths INDICATIVE").
- (iv) 93's ×0.66–2.4 overshoot closed at final (C_TA, E_x).

80 judges route W a net loss, so this list is recorded and not scheduled.

**Verdict: DELETE-with-absorption** into B12 (the full defect, both components, including the (I−Q)F target in the ℓ²(w) norm that 101-referee requires) and the pipeline (x̄ converged in J; K ≥ 29–33).

---

## 3. 98 F-2 and G_P

### 3.1 Theorem 103-1
REFEREE "103/104": "Thm 103-1 ACCEPT … 72 l.45 defines H with f·n = 0 on all of ∂D … ⟨∇π, Ay⟩ = 0 for any π ∈ H¹(D). There are no boundary, trace or collar leftovers in the D rows." Consequently DF_{r,P̃} = 0 for every D row r (c, t, g), as a *column* statement valid for every P̃ ∈ X_P (103 R1).

- **F-2** (98 §3: the T-row jump term ≲ 119θ_T/θ_P) exists only if the T rows carry 1_A P̃. The T rows are D rows tested against Ay ∈ H (72's Stokes pairing), so the entry is identically 0. The 98 referee's worry was the jump at 98/99 in a globally non-H¹ P̃. That does not arise: P̃ never enters those rows, so no regularity of P̃ is used. **Subsumed.**
- **g←P̃ via G_P** (98 Lemma 98-1, C_tr = 0.664861, G_P = 0.039 at α = ½ / 0.665 at α = 1): this bounds an entry that is now exactly 0. The E_x < 1.8 threshold it created (v22 ledger) goes away. C_tr stays a valid arb constant, but nothing consumes it. **Subsumed.** The same holds for 98's t←P̃ (0.0719) and c←P̃ (1.443/θ_P), and for 102's t←P̃·e←t = 53 loop.
- **Dirichlet pin at r = 98 (Q_DD) / pin at 99 (F-1):** both were proposed only to kill the ∮P̃(Av)_r term in the D rows (REFEREE 78: "Dirichlet at 98 too, or book it as a trace constant"). That term no longer exists, so the question is **moot**. What remains is the *choice of projection in the P-row*: 103 §1 requires Q_N, since Q_D gives P̃←P̃ norm exactly 1. That is part of the priced item below and is not a pin question.

### 3.2 What remains (not deleted, stays in EXTERIOR COUPLING)
- 103's own price: Q_N plus continuity at 99 forces the collar extension, so **×√(1+κ_ext(m)²) = ×99 at m = 1 on e←g and on ℓ←g** (REFEREE 103 MAJOR: the ℓ←g edge was missed; Perron 3.44–3.53 at every ε). The lever is an extension collar r₂ > 100 (κ_ext(1) = 31 at 110, → 10), or an m-resolved trace bound beating κ_ext at m ≲ 10, or L_ℓg ≲ 7e-4.
- ×1.42 on the spatial-tail entries (m ≥ 264), valid only if no low-m spatial-tail modes exist (103 R4).

### 3.3 The velocity-form requirement → B12
103 §1 l.39: "The D residual of x̄ must be evaluated in velocity form, P N(ū) with the pressure solved globally, not with P̃ patched in on A … I did not check it." This is a property of the **defect evaluation**, so it attaches to **B12**. Add a check: defect_dd / gal_core D rows contain no 1_A P̃ term, plus a test that the D-row residual is invariant under adding any π ∈ H¹(A) to the P̃ slot. It also has a Jacobian half: A_D in 78/84 must be rebuilt P̃-free if it was built with P̃ (103 R1). That goes to the assembly/pipeline item.

**Verdict: DELETE** (F-2 and G_P). The ×99 stays under EXTERIOR COUPLING (OPEN). The velocity-form condition is added to B12.

---

## 4. gal_bc row-B ring-symbol error 3.9e-4

### 4.1 Superseded
REFEREE v22 gal_bc/newton: the exact Jacobi–Anger DtN was verified independently. ω = e^{λx}W, μ² = λ² + 2λikΩ, decaying branch Re μ > 0, Φ_mn = I_{m−n}K_n, correct derivative shift. The trace error is ≤ 1.9e-11 at M = 384 (k = 0; 1.3e-12 at k = 1). 3.9e-4 was the *asymptotic ring symbol* remainder (flat in M, ∝ 1/R at k = 0). It is a property of dtn='symbol' only. The item as stated (a 3.9e-4 row error) therefore no longer describes any operator the proof needs.

### 4.2 Residual engineering actions → pipeline
1. `gal_bc.DTN_MODE` still defaults to `'symbol'` (gal_bc.py l.239). Production at M ≥ 350 must set GAL_DTN=exact. Doc 80's M = 603 qualifies; M = 256 gives 1.2e-3 at k = 0, so M < 350 is forbidden. It is better to make `exact` the default and raise when M < 350.
2. **defect_dd.closure_rows (l.657–694) implements the *symbol* row B** (the `q2`, `tsin`, `Rm` ring-symbol form). If x̄ is produced with the exact row and the defect is evaluated with the symbol row, the certified F is a different operator. Its residual would then carry the 3.9e-4 symbol error times the trace size, which is fatal against 1e-12 targets. defect_dd and gal_jac (`Closure.dense_blocks`) must use the same `exact_dtn` X. This sync is a must-fix under the pipeline item. It is the same class of fix as 92's v22 sync.
3. REFEREE wording fixes: the error is up to 1.9e-11 at n = 80 (not 4.5e-13), ‖X‖ = 3.6, and rank 58/769 (upstream traces treated as ω_r = 0). These should be stated in gal_bc's docstring.

### 4.3 Is an arb check of the DtN matrix required?
Split by what X is in the proof:
- **As part of the discrete operator.** Define the certified Galerkin model with row B := R(ω_r − Xω), where X is the *stored* float64 matrix (exact binary data, frozen once and hashed). Then certinv2 (Lrad = 0 for those entries) and defect_dd (X enters as exact constants, like `B.ex(...)`) are rigorous for that operator **without** any arb recomputation of X. No arb check is needed for the discrete certificate.
- **As an approximation of the true Oseen exterior.** The difference between X and the true DtN (≤ 2e-11 at the probed m ∈ {0, 1, 4}; the remainder grows like m⁴, so high m is unprobed) is a *closure-model error*. It is the same kind of error as the ssrc gap that REFEREE v22 (92) required "must be booked in the closure-model/tail error". It is **not** covered by the dd bound, so it attaches to **B12**, in the same line as ssrc. The bound must be rigorous: either an arb enclosure of ‖(X − X_true)ω‖ over the trace space (arb Bessel I_n, K_n for complex μR ≈ 1.6e3 at n ≤ 603; the 95 fix shows arb K is fine only with the Hankel/DLMF remainder route at large |z|), or an argument that the exterior slot (Ê/lift/Lemma 3′) rather than the closure row carries the continuum interface. In the latter case row B only affects x̄'s quality and the preconditioner, and no bound is needed. Which case applies depends on whether the r = 100 closure rows survive in the final F (66/78's lift moves the r = 100 traces into ℒ; 72 R-100). The **B12 owner must state which case applies**. In both cases the requirement is not separate from B12.

**Verdict: DELETE-with-absorption.** Pipeline: exact default at M ≥ 350, sync defect_dd/gal_jac, freeze X. B12: book the X-vs-true DtN closure error with ssrc, or show the closure rows are not in the final F.

---

## 5. Status table

| item | status | evidence |
|---|---|---|
| B9 not an independent obligation | CLOSED (DELETE → B8 + NK) | §1: 74, 90 Thm B/B-rad, 81 B′ items 1–4; B′ item 6 / 70 item 5 unused on the proof path |
| B13 not an independent obligation under route P | CLOSED (DELETE → B12 + pipeline) | §2: 67 §2.2, 80 §1.4, 93 §1–2, REFEREE 80–81 |
| B13 route-W requirements | RECORDED (dormant) | §2.3 |
| F-2, g←P̃/G_P, t/c←P̃, 53-loop | CLOSED (DELETE, = 0) | Thm 103-1, REFEREE 103/104 |
| r = 98 / 99 pin | CLOSED (moot) | §3.1 |
| ×99 on e←g, ℓ←g | OPEN (stays in EXTERIOR COUPLING) | 103 §2, REFEREE 103 MAJOR |
| velocity-form D residual (+ P̃-free A_D) | OPEN → B12 (+ assembly) | 103 l.39, R1 |
| row-B 3.9e-4 | CLOSED (superseded) | REFEREE v22 gal_bc ACCEPT |
| GAL_DTN=exact default; defect_dd/gal_jac sync; freeze X | OPEN → pipeline | gal_bc.py l.239; defect_dd.py l.657–694 (symbol form) |
| DtN closure-model error (high m unprobed) | OPEN → B12 (with ssrc) | §4.3 |

## 6. Self-referee

- **R1 (B9, could a small σ break NK soundness without showing up in T?)** No. Theorem 1 is a rigorous upper bound for |L*⁻¹|w, and a true near-singularity can only make T large or make the certificate fail. The one way to be misled would be a spectral assumption used *outside* certinv. I searched 01, 70 and 81 for gap, spectral and isolated-value hypotheses. The only hits are 01's λ_amp (the amplitude cap, not k = 0) and B′ item 6 (sanity only). **Residual risk:** B8's production run may *fail*. That is a B8 failure mode, correctly owned by B8.
- **R2 (B13, is QF(x̄_G) = 0 actually assumed anywhere?)** Route P does not need QF = 0. It needs QF to be *measured* in Y_S, and it is, because defect_dd evaluates all rows. If a Y assembly drops Y_S's QF part on the assumption "QF = 0 by construction", that would be a bug. B12 must include the core-tested residual in Y_S explicitly.
- **R3 (F-2, T rows really D rows?)** 98 raised F-2 conditionally: "if the T rows also carry the P̃ column (Petrov–Galerkin tests Ay ∈ A(T))". Under 72's pairing the tests are Ay ∈ H with f·n = 0 on ∂D (R = 100 included), and the referee confirmed there are no collar leftovers. The deletion rests on the code satisfying 103's velocity-form requirement, so it is conditional on the §3.3 check. That is why the condition is attached to B12 explicitly.
- **R4 (row B, is the arb question really optional?)** Only if the frozen X is taken as *definition*. This does not remove the continuum question. It relocates it to the closure-model error in §4.3. I did not verify whether the r = 100 closure rows survive in the final assembled F after 72 R-100 and 66's lift. That is flagged to the B12 owner.
- **R5.** I ran no numerics. Every cited value is from the referenced doc or referee entry, and I rechecked none of them.
