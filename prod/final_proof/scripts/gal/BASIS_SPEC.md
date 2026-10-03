# BASIS_SPEC — core / lift / tail classification for the Galerkin builders

> **2026-10-01 — v67: production BC is DTN (309); 0F statements superseded.**

2026-09-28. Written for 79_OUTER_EDGE_V2 §4. **Rev. 1 (same day):** REFEREE 78–79 corrections (§2.1 Ê at |k| ≥ K_E), 80 §3.4 layout with global M = 603, M_w rules marked PROVISIONAL, lift element implemented (§6). It implements the basis requirements of 72 (R-100, MB, the free m = 0 flux dof), 66 §4.2 (the trace lift ℒ), 54 §1.2 (T_k per mode) and 71 T6 / REFEREE N71-2 (the wall element's M_w). It is a contract. Nothing in `scripts/gal/*.py` was edited; §6 lists the places where the current code departs from it.

Conventions are those of `API.md`:
- ψ(τ, r, θ) = Σ c[k, m, j] e^{ikτ} e^{imθ} φ_j(r), with u = (ψ_y, −ψ_x) and ω = −Δψ.
- The radial basis is `RadialBasis(elems, p)`: C² quintic-Hermite vertex functions (node i, order q ∈ {0, 1, 2}) plus (1−ξ²)³ Jacobi bubbles B_{e,n}, n = 0 … p_e − 6.
- Every rule below depends only on (|k|, |m|, node or element, q or n). It is therefore invariant under realness (k, m) → (−k, −m) and under Fix(S) (k, m) → (k, −m).

## 1. Parameters (fixed by the proof, not by the builder)

| symbol | meaning | value / constraint | source |
|---|---|---|---|
| mesh | radial nodes 1 = x₀ < … < x_E = 100 | **80 §3.4: 28 geometric elements** (p = 44 ×3, 64 ×17, 57, 48, 42, 37, 33, 30, 19, 18; nodes dyadic to 2⁻¹⁰), then the lift element **[100 − δ, 100], p = 5** split off element 28 (29 elements). `RadialBasis.from_layout('doc80')`; scaled test version `'doc80_small'`. Supersedes the 33(a1) layout and 81 §2 (p = 72) | 80 §3.4, 66, LEDGER v19 |
| δ | width of the last (lift) element [100 − δ, 100] | **δ = 1/128.** The one hard constraint is 100 − δ > 99, so that supp ℒ ∩ A = ∅ with A = [98, 99] (Lemma 3′). 66's block-triangular c-row route also needs δ ≤ 2ν·0.3/U_max = 0.0148 at U_max = 1.25 (66 used U = 1, which gives 0.018). 79 §2 bounds the whole D-space directly, and that bound does not depend on δ. 1/128 satisfies both | 66 §4.2, 79 §2 |
| M_w | core angular cutoff on the wall element [1, 1.5] | ~~263~~ **WITHDRAWN** (80 §2.3, REFEREE 80–81 MAJOR): M_w = M = 603. Every rule below that mentions M_w is **PROVISIONAL** until the (MB)/wall treatment is re-derived | 80, REFEREE 78–79 |
| M_e | core angular cutoff on element e | **global M = 603 on every element, including the wall** (80 §3.4: sin² collapses wherever M jumps; `gal_basis.DOC80_M`). The lift element inherits M_far = 603 | 71 T5, 80 |
| n₀,e | first TAIL bubble index on element e (core degree N_e = n₀,e + 5) | 71 T5 / 54 §4 table (p_e = 48 / 24 / 32 / 32 …). Lift element: n₀ = 0 (no core bubbles) | 54, 71 |
| K_E | first time-tail harmonic | 130 … 287 (59 / 72 table; OPEN, 75) | 59, 72 |
| K_gal | harmonics carried by the Galerkin x̄ | K_gal < K_E (K = 25 today) | 77 |

## 2. Classification of every basis function (per Fourier mode (k, m))

Three classes: **CORE** (J; certified by certinv), **LIFT** (ℒ; 66 §4.2), **TAIL** (T for |k| < K_E, E for |k| ≥ K_E; analytic, never in the certified matrix).

### 2.1 Harmonic k
- **|k| ≥ K_E.** Every non-lift function is E (time tail). **ψ″(100) (node E, q = 2, every m) and the flux dof ψ₀(100) (node E, m = 0, q = 0) are in Ê** at |k| ≥ K_E (78 F1; REFEREE 78–79): the codimension-1 space Ê replaces E there, so these two are not LIFT and not CORE for |k| ≥ K_E. The remaining lift functions (q = 0, 1 at m ≠ 0; q = 1 at m = 0) are LIFT. The Galerkin x̄ has none of these harmonics (K_gal < K_E).
- **|k| < K_E.** The rules of §2.2 apply.

### 2.2 |k| < K_E, mode m

**PROVISIONAL (M_w withdrawn):** every row below that uses M_w (node 0 q = 2, the (MB) consequence, the clamped run 264 … 603, tests 3–4) is on hold. With the global M = 603 of 80 these rules degenerate (M_w = M, no clamped run); they are kept only so that the 71 T6 route can be restored if 80 is reversed.

| basis function | rule | reason |
|---|---|---|
| node 0 (r = 1), q = 0, 1 | absent (ψ = ψ_r = 0 built in) | no-slip |
| **node 0, q = 2** (wall vorticity ψ_rr(1)) | CORE iff \|m\| ≤ M_w, else TAIL | **(MB)**: this is the only basis function with ω(1) ≠ 0 |
| node i, 1 ≤ i ≤ E − 1, q = 0, 1, 2 | CORE iff \|m\| ≤ max(M_{e_left}, M_{e_right}), else TAIL | 54 §1.2 rule 2. With a global M = 603 this puts the r = 1.5 nodal functions of modes 264 … 603 in the CORE, so that the wall-tail functions of those modes are clamped at 1.5 (71 T6, c = 263/261; REFEREE N71-2) |
| node E − 1 (r = 100 − δ) | same rule, with M_right = M_far | the core's smooth continuation onto the lift element |
| bubble B_{e,n} | CORE iff n < n₀,e and \|m\| ≤ M_e, else TAIL | 54 §1.2 rule 1 |
| lift element, bubbles | TAIL (n₀ = 0); builders use p = 5 there (no bubbles) | ℒ is exactly the three node-E functions |
| **node E (r = 100), m ≠ 0, q = 0, 1, 2** | **LIFT**, for every m: \|m\| ≤ M_far is in the Galerkin vector, \|m\| > M_far is the analytic sector of 79 §2 | **(R-100)**: no CORE or TAIL function has a trace at r = 100 |
| **node E, m = 0, q = 0** (ψ₀(100)) | **CORE: the flux dof.** It is never pinned: 59's ψ₀(100) = 0 is dropped (72 P3). Its row is its own Stokes-pairing row | 72 P3, U5 |
| node E, m = 0, q = 1, 2 | LIFT | (R-100) for the swirl u_θ = −ψ₀′ |

**Consequences (the invariants a builder must test, §5):**
- **(R-100).** Every CORE and TAIL function satisfies ψ = ψ_r = ψ_rr = 0 at r = 100. The only exception is the m = 0 flux function, which has ψ₀(100) ≠ 0 but ψ₀′ = ψ₀″ = 0 there, and so lies in 𝒱. Every LIFT function is supported in [100 − δ, 100] and vanishes to second order at 100 − δ.
- **(MB).** ω(1) of a CORE function is nonzero only for |m| ≤ M_w, and of a TAIL function only for |m| > M_w. Bubbles and nodal functions at nodes i ≥ 1 all have ψ = ψ′ = ψ″ = 0 at r = 1.
- **Wall element, modes 264 … 603.** On [1, 1.5], all bubbles and the ψ_rr(1) function are TAIL, while the r = 1.5 nodal functions are CORE. This is the clamped run required by 71 T6.
- **Counts per (k, m), |k| < K_E.** LIFT has 3 functions (2 at m = 0). The m = 0 CORE gains 1 (the flux dof). Under Fix(S), m = 0 occurs only at odd k (ψ parity −1: c[k, 0] = −(−1)^k c[k, 0]).

### 2.3 x̄ may be richer than the core (67)
The Galerkin state x̄ may carry TAIL-class functions: p_e > N_e, M > M_e on some element, or ψ_rr(1) of modes above M_w. 67 allows x̄ ∉ J, because x̄ is only a point of X = J ⊕ T. The builder must then **report the TAIL-class part of x̄ separately**, as coefficients and as ‖Δ(x̄_T)‖, because the residual bookkeeping of 67 §2.3 (QF ≠ 0, REFEREE 66–67 MAJOR) needs it. LIFT-class coefficients of x̄ (its r = 100 traces) are always allowed. They are the physical traces, and for |m| > M_far they are ≤ 7.8e-49 (66 §4.1).

## 3. Rows (the pairing, 72)

Every row is **b(x, y) = ⟨F(x), A y⟩** with **A = −PΔ** (72 §1.1), y being the test function of the row. The exceptions are listed here.

| row of … | test / equation |
|---|---|
| CORE and TAIL functions (including ψ_rr(1) and the m = 0 flux function) | Stokes pairing ⟨F, A y⟩. Ay uses π = a(r/R)^{\|m\|} + b r^{−\|m\|} from 72 P0, with a = ω_y(1) and b = ω_y(R) (b = 0 for these y). No boundary terms arise |
| LIFT q = 2 (ℓ₂: ψ = ψ′ = 0, ψ″ = 1 at 100) | **c-row**: the Stokes pairing with y = ℓ₂. Here ℓ₂ ∈ D(A) (its velocity vanishes at 100), but ω(R) ≠ 0, so P0 is used with b ≠ 0 (66 §4.2) |
| LIFT q = 0, 1, m ≠ 0 | **Proof:** the two components of the velocity T-row (18 / 66 §4.2). **Galerkin x̄ model:** `gal_bc` rows A (Laplace DtN) and B (Oseen ω-row). Never test with Aℓ₀ or Aℓ₁: those fields are not in D(A) |
| LIFT q = 1, m = 0 | **One** swirl row (u_r ≡ 0 at m = 0, so the velocity T-row has one component). **v67: default is DTN (309; c₁ = 1.41259776637, C², edge N).** **v62–v66 (0F, then default):** the row is **R ψ₀′(R) = 0**, i.e. V(R) = −ψ₀′(R) = 0 — the Dirichlet velocity edge of the 0F test space (ψ₀(R) free, v(R) = 0) SETTLED in **240 §0 item 1 / §1** (c₁ = 1.34235915305, arb) and 241. Pre-v62 (`GAL_BC_M0=DTN`) this slot held `gal_bc` row B at m = 0 (free/DtN swirl edge; 240 §0: c₁ = 1.40899391969, the DtN row of 240 is OPEN for m ≥ 1). Both `gal_bc` (`m0_edge()`) and `defect_dd.closure_rows` (v62b) read `GAL_BC_M0`. Row A at m = 0 (R ψ₀′ = source) must **not** be imposed in either mode: it would force the exterior m = 0 swirl at r = R to its potential value |
| CORE m = 0, node E, q = 0 (flux) | its own Stokes-pairing row, never overwritten (72 P3) |

Certinv certifies **L_cc^A** (the CORE block in this pairing), not the ψ/ω rows of 34 (72 §1.3, S4). The LIFT block for |m| ≤ M_far is finite. It is part of the certified finite system, bordered with the CORE block.

## 4. The sector |m| > M_far of the lift (not in any Galerkin vector)
It is handled analytically, with the inverse bound C_hm of 79 §2: 108.7 at U = 1 and 127.8 at U_max = 1.25 on the real annulus. Its T-row slot and the lift-defect entry are in 79 §5. Builders only need to know that nothing above M_far exists in x̄ except LIFT coefficients, and that these are set to 0 in x̄ and bounded in Y₀ by 66 §4.1.

## 5. Required tests (add to `tests/`; each is cheap)
1. **Classification table.** For a given (mesh, p_e, M_e, M_w, n₀,e), produce `cls[k, m, j] ∈ {CORE, LIFT, TAIL}` and check the counts of §2.2.
2. **R-100.** For every j with cls ≠ LIFT: |φ_j^{(q)}(100)| = 0 for q = 0, 1, 2. The single exception is the m = 0 flux function, with q = 0 ≠ 0 and q = 1, 2 = 0. For every LIFT function: support ⊂ [100 − δ, 100].
3. **MB.** ω_j(1) = −(φ_j″ + φ_j′/r − m²φ_j/r²)(1) ≠ 0 only for (node 0, q = 2). Check that CORE has |m| ≤ M_w and TAIL has |m| > M_w among those.
4. **Clamped runs (71 T6).** On the wall element, for 263 < |m| ≤ 603, every TAIL function has ψ = ψ′ = ψ″ = 0 at r = 1.5.
5. **Flux.** No row writes ψ₀(100) = 0. The m = 0 node-E q = 0 row is a Stokes row, and the Jacobian column of ψ₀(100) is nonzero.
6. **Pairing.** ⟨∇q, Ay⟩ = 0 for every CORE and TAIL row and the c-row. This test exists in test_core; extend it to ℓ₂ with b ≠ 0.
7. **Lift width.** δ = 1/128 and 100 − δ > 99. **Implemented** in `tests/test_basis.py` (`test_lift_structure`, `test_lift_continuity_and_bc`, `test_lift_quadrature_and_conditioning`, `test_doc80_layout`), together with R-100 for all non-lift functions and support of ℒ.

## 6. Where the current code departs from this spec (not edited; for the owners)
- **`gal_bc.boundary_rows`** overwrites the q = 0 row (row A) and the q = 1 row (row B) **for every (k, m), including m = 0**. At m = 0 this deletes the flux dof's Stokes row, which contradicts `gal_core`'s own docstring and 72 P3, and it imposes row A at m = 0. **Fix:** at m = 0, leave q = 0 as the Galerkin row, put row B in the q = 1 slot, and do not use row A.
- **Mesh — FIXED in gal_basis (rev. 1).** `RadialBasis(elems, p, lift_delta=δ, lift_p=5)` splits off [100 − δ, 100]; `.lift_elem`, `.delta`, `.lift_idx` (= `trace_idx`, owned by the lift element). Node scaling is `node_scale='auto'` (max adjacent h where adjacent h differ > 4×, else the old min rule), so the r = 100 − δ vertex functions stay O(1) on the wide neighbour. Builders must still pass `lift_delta` (or use `from_layout`); the default constructor is unchanged. Original note: `uniform_geometric(E)` makes the last element several units wide. The r = 100 vertex functions, which are LIFT, then overlap A = [98, 99] and break the premise of 66 §4.2 / Lemma 3′ (supp ℒ ∩ A = ∅). **Fix:** append the lift element [100 − δ, 100] with p = 5.
- **`gal_core` stand-in** (pin ψ, ψ′, ψ″(R) = 0 except the flux) is consistent with §3 until `gal_bc` is wired in.
- **Class labels — FIXED:** `bubble_idx[(e, n)] -> j` now exists. Original note: add `bubble_idx[(e, n)] -> j` next to `vertex_idx`, so that §5 test 1 can be written without reading `_pieces`.
