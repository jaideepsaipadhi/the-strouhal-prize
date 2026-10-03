# 313 — Item 2, orbit-free parts: an exact k = 0 edge row at M = 128, a transparent time tail Ê, and T2's remaining budget

2026-10-01. Continues 309 §2–§5 (ledger item 2, "[A3] C satisfies 117-T up to a Z₁ defect").
Inputs: 309, 306, 117, 105 v66, 85 (Lemma 3L, Thm 1), `scripts/gal/gal_bc.py`, `gal_dtn_k1.py` (pattern for an env-selected exterior row), `BASIS_SPEC.md` §3, `jcheck.py`.
Labels: PROVED / CLOSED (arb) / EXACT / IND / OPEN.

**Code edited** (backups `*.bak_v67_313`; the existing `*.bak_v67` are the pre-v67 snapshots and were left as they were):

| file | change |
|---|---|
| `gal/gal_bc.py` | new env **`GAL_DTN_K0` = `off` (default, unchanged behaviour) \| `arb`**. `k0_dtn_mode()` is frozen per process. `Closure.k0_table()` loads `_dtncache/dtnK0arb_v1_M{M}_R{R}_Re{Re}.npz`; it builds the table in-process only if M ≤ 32 or `GAL_DTN_K0_BUILD=1`, and otherwise raises with the build command. `rows_from_omega` at k = 0 under `arb` returns R(ω_r − X₀ω). `dense_blocks`, the Jacobian, the PC and the DNS all go through this path. The k = 0 row stays Ω-free |
| `gal/defect_dd.py` | `closure_rows` **refuses** `GAL_DTN_K0=arb` (NotImplementedError). The dd tables do not carry X₀ yet, so this blocks a silent residual/certificate mismatch |
| `gal/gal_newton.py` | checkpoint meta now records `bc_m0` and `dtn_k0`. This is the "writer" half of 309 §1.4; the refusal of mismatched conventions in gal_checks / certinv is still owed |
| `gal/gal_pc.py` | `oseen` mode treats the dense exact k = 0 row like `exact` mode (local split) |

**New files** (`scripts/a313/`):

| file | what | runtime | log |
|---|---|---|---|
| `dtnk0_313.py` | arb builder of X₀ (`build`); machinery test against a closed form (`polytest`) | 20 min (M = 128, R = 300, 2 procs, shared box); 110 s (M = 24) | `build_M128_R300.log`, `build_M24_R300.log`, `polytest313.log` |
| `ref313_pde.py` | independent reference: direct Fourier–Chebyshev solve of the exterior Dirichlet problem | 2–5 s per run | `ref313_M128_R300.log`, `ref313_M24_R300.log` |
| `sym313.py` | symbol-row defect on band-limited exterior data; out-of-band coupling c(m′) | 10 s | `sym313_M128.log`, `sym313_M24.log` |
| `jtrace313.py` | J·v vs FD on the k = 0 trace rows only | 20 s | `jtrace313.log` (+ `jcheck313.log`) |
| `trunc313.py` | orbit-side numbers: \|ω_h\|, the table-defect bound, r_trunc,0 | 5 s | `trunc313_M24.log` |
| `test_k0arb313.py` | regression test (inline build at M = 6) | 2 s | `test_k0arb313.log` |
| `dtnK0arb_v1_M128_R300.0_Re65.0.npz` | the production table (copy of the `_dtncache` file; sha256 prefix `4ab3844feb2a8fde`) | — | — |

## 0. Verdict

| item | status |
|---|---|
| (a) exact k = 0 row at production M = 128, R = 300 | **CLOSED (arb) + implemented.** X₀ = P_M X P_M is the exact Oseen DtN on band-limited traces, with **max radius 8.8·10⁻¹⁶** (including the float rounding of the declared table) against max\|X₀\| = 10.57. Independent PDE reference: **max\|X_ref − X₀\| = 1.6–3.2·10⁻¹²** (relative 1.5–3·10⁻¹³) at M = 128 and M = 24. Requirement ≤ 10⁻⁹: met |
| what (a) removes | the k = 0 symbol defect on band-limited exterior data: **1.37·10⁻⁴** (m′ ≤ 64), rising to **4.4·10⁻²** (m′ = 127) and **9.9·10⁻²** (m′ = 128) relative to R\|ω_r\|. Also 309's "invisible upstream part" at k = 0: there is no pseudo-inverse any more, so nothing is invisible |
| Newton/Jacobian | **consistent.** On the k = 0 trace rows, J·v vs FD agrees to 4·10⁻¹² (h = 10⁻⁴) in both modes. The row is visibly active in the Jacobian (\|Jv\| on those rows 11.146 → 11.358). `jcheck.py` passes unchanged. Re-polish test at M = 24 converges in 3 Newton steps with both PCs |
| new item exposed by (a) | **r_trunc,0 = (I − P_M)X ω_h,0**: the exterior ω_r above M. Per unit trace mode it is ≤ 10⁻¹⁰ for m′ ≤ 16, 7·10⁻⁸ at 64, 1.6·10⁻⁵ at 96, 1.6·10⁻² at 124, and 0.70 at 128. **It is decided by the orbit's own k = 0 trace content near the band edge (OPEN, orbit; formula and script given)** |
| (b) Ê | **Dirichlet reflection removed: r_Ê ≡ 0, EXACT (Lemma 313-E, PROVED).** Pose Ê on the exterior domain Ω₁ = {r > 1} with the coefficients of L_w. Then 85's Lemma 3L and Thm 1 hold verbatim, with invertibility by continuation. Cost: the 85 sups taken over Ω₁ for the blended field (orbit, cheap). K_E is unchanged when the sup sits in D₂, which is where it sits. θ_Ê ≤ 0.0334 (309 §3) is **withdrawn** from Z₁ |
| (c) T2 budget | §3. What remains: r_int and r_lift (certinv2 run, as before); **r_trunc,0 (new, orbit)**; and the **k ≠ 0 symbol remainder** (309: 2.8·10⁻⁶–2·10⁻⁵ per mode at k = 1). r_0F, r_Ê and the k = 0 table defect are 0 or ≤ 10⁻¹⁵ |
| **Must the converged orbit be re-polished?** | **YES.** It solves the symbol k = 0 row, and the new row changes the k = 0 edge equations (M = 24 test: \|R\| 2.6·10⁻⁷ → 5.4·10⁻³; Ω −7.3·10⁻⁴ relative; C_d −1.1·10⁻³). Pod command in §4 |

## 1. (a) Exact k = 0 row

### 1.1 Closed form [PROVED]
- At k = 0, put ω = e^{λx}W with λ = Re/4. Then (Δ − λ²)W = 0, and decaying exteriors are W = Σw_nK_n(λr)e^{inθ}.
- On r = R, with z = λR and G_n = λK_n′(z)/K_n(z), Jacobi–Anger gives the exact operator on Fourier coefficients:

  **X = λC + T₊ diag(G_n) T₋**,  (T₊)_{mn} = I_{|m−n|}(z),  (T₋)_{nm′} = (−1)^{n−m′} I_{|n−m′|}(z),  C = (S₊ + S₋)/2.

  This follows from ω_r = λcosθ·ω + e^{z cos θ}·G(e^{−z cos θ}ω).
- The exterior Dirichlet problem is well posed for every trace. So for every band-limited trace ω (|m| ≤ M), **P_Mω_r = X₀ω with X₀ := P_MXP_M**. The row R(ω_r − X₀ω) = 0 is therefore exact on the Galerkin trace space. Nothing is fitted, and there is no rank truncation.
- Compare `exact_dtn`. Its Φ⁺ is exact only on the 17 visible directions at M = 128. The other 240 directions are mapped to ω_r = 0, which is why 309 found it rank-starved.

### 1.2 Arb evaluation [CLOSED, arb] (`dtnk0_313.py`)
- **Precision.** The n-sum cancels from e^{2z}/(2πz) down to O(λ), because T₊T₋ = I. It is therefore summed in arb at ~2z/ln 2 + 200 bits (**14 292 bits** at z = 4875), with the precision lowered per n-chunk as the terms shrink (340–14 205 bits).
- **Symmetry.** The ±n terms are folded into even and odd blocks (X commutes with θ → −θ, and X is real).
- **Bessel values.**
  - I_j: backward recurrence from arb `bessel_i(J)`, `bessel_i(J+1)`. All terms are positive, so there is no cancellation. Checked against direct arb values at j = 0, 1, M, 2M+7.
  - K_0: arb `bessel_k` loses ~2z/ln 2 bits at this argument. It is evaluated at boosted precision until its relative accuracy is ≥ top + 8 bits.
  - K_1: from the Wronskian I₀K₁ + I₁K₀ = 1/z, which has no cancellation.
  - K_n: forward recurrence, also positive and cancellation-free. Checked against direct values at n = 2 and M.
- **Tail |n| > N [PROVED].** Use |G_n| ≤ λ(1 + n/z), from K_{n+1} = K_{n−1} + (2n/z)K_n ≤ (1 + 2n/z)K_n. Use I_{j+1} ≤ (z/(2(j+1)))I_j, from I_j − I_{j+2} = (2(j+1)/z)I_{j+1} > 0. Then

  Σ_{|n|>N} ≤ 2λ I_{N−M}² [(1 + N/z)q²/(1 − q²) + q²/(z(1 − q²)²)],  q = z/(2(N − M + 1)).

  At N = 7511 this gives **≤ 7.4·10⁻³³**, which is added to every radius.
- **Output.** X (float midpoints) and Xrad, a rigorous entrywise bound on |X_true − X|: arb radius + tail + |mid − float|.

| run | N / top prec | max\|X₀\| | max Xrad | time |
|---|---|---|---|---|
| **M = 128, R = 300, Re = 65** | 7511 / 14 292 | 10.5691 | **8.83·10⁻¹⁶** | 1184 s |
| M = 24, R = 300 | 7407 / 14 291 | 10.3989 | 8.31·10⁻¹⁶ | 109 s |
| `polytest` M = 16, R = 300: G_n := λ(−1 + n²/(2z²)), whose conjugate e^{z cos}(a + bD²)e^{−z cos} = a + b(D − iz sin θ)² is known exactly | — | — | all entries overlap the exact value; **\|X_arb − X_exact\| ≤ 6.4·10⁻³³** | 46 s |

### 1.3 Defect vs an independent reference [CLOSED to 10⁻¹², numerically] (`ref313_pde.py`)
- **Reference method.** Solve (νΔ − ∂ₓ)ω = 0 on R < r < R + L by Fourier (|m| ≤ M_ref) × Chebyshev (N_r) with block-LU in m. Data: ω_m(R) = δ_{mm′} for every |m′| ≤ M, and ω = 0 at R + L. The reference X_ref[m, m′] is ω_m′(R).
- **Independence.** No Bessel functions are involved. The only shared input is the PDE.

| R, M | L = 2 | L = 4 | **L = 6, 8, 12 (N_r = 96–128, M_ref = 512–1024)** | spread over (N_r, M_ref) |
|---|---|---|---|---|
| 300, 128 | — | — | **max\|X_ref − X₀\| = 1.6–3.2·10⁻¹²** (relative 1.5–3.1·10⁻¹³) | ≤ 5.8·10⁻¹¹ (L = 12 at N_r = 96 is under-resolved; 1.7·10⁻¹² at N_r = 128) |
| 300, 24 | 2.5·10⁻⁴ | 7.0·10⁻⁹ | 1.3–3.1·10⁻¹² | ≤ 5.8·10⁻¹¹ |
| 4, 6 | 1.3·10⁻¹² | 1·10⁻¹² | — | 2·10⁻¹² |

- **The L-trend.** The outer edge is characteristic near θ = ±π/2, so its influence decays with L: 2.5·10⁻⁴ → 7·10⁻⁹ → 10⁻¹². It converges to X₀, which confirms that X₀ is the decaying-exterior DtN.
- **Requirement ≤ 10⁻⁹: met with a margin of ≥ 300×.** The certified statement is the arb one (§1.2). The reference shows that the closed form, its sign conventions, and the table are the intended object.

### 1.4 What the symbol row was doing (`sym313.py`, M = 128, R = 300)
Apply the symbol row B (k = 0) to the exact band-limited exterior data (e_{m′}, X₀e_{m′}). Measure ‖row‖/(R‖ω_r‖):

| m′ | 0 | 16 | 64 | 127 | 128 | operator norm |
|---|---|---|---|---|---|---|
| symbol defect | 1.366·10⁻⁴ | 1.364·10⁻⁴ | 1.346·10⁻⁴ | 4.36·10⁻² | 9.88·10⁻² | 6.5·10⁻² |

- The bulk value 1.37·10⁻⁴ matches 309's 2–8·10⁻⁴ on single exterior modes, which also carry the out-of-band part.
- The band-edge blow-up is the symbol's ring collocation at |m| ≈ M.
- With `GAL_DTN_K0=arb` all of this is replaced by ≤ 8.8·10⁻¹⁶ entrywise. For the coarse orbit: R‖Xrad‖₂‖ω‖ ≤ 1.2·10⁻¹⁶ (`trunc313_M24.log`).

### 1.5 The new item: out-of-band coupling r_trunc,0 [formula PROVED; size OPEN, orbit]
- Under the continuation of 306 Lemma 306-1, the interior ω_r has no |m| > M content, but the exterior field does: (I − P_M)Xω_h,0. That is an ω_r jump on r = R, i.e. an edge piece of ρ_h. It is the edge face of the angular truncation, and it belongs with Z₁^c's |m| > M sector, reported in N like r_lift.
- **Bound:** r_trunc,0 ≤ Σ_{m′} c(m′)|ω_h,m′| with c(m′) = ‖(I − P_M)Xe_{m′}‖. The table is saved by `sym313.py` (`*_oob313.npz`).
- M = 128, R = 300, ratio to the in-band ω_r:

| m′ | ≤ 16 | 32 | 64 | 96 | 124 | 127 | 128 |
|---|---|---|---|---|---|---|---|
| ratio | ≤ 1.5·10⁻¹⁰ | 9·10⁻¹⁰ | 7.2·10⁻⁸ | 1.6·10⁻⁵ | 1.6·10⁻² | 0.21 | 0.70 |

  The band-edge values are mostly λcosθ, which shifts m by ±1.
- **Reading:** r_trunc,0 is small iff the orbit's k = 0 trace at R = 300 is resolved, i.e. |ω_h,m′| decays well before m′ ≈ 100.
- Plumbing on the coarse M = 24 orbit (`trunc313_M24.log`): r_trunc,0 ≈ 8·10⁻⁴ against \|ω_r,0\| = 1.1·10⁻⁵. That orbit is badly under-resolved, as expected; it is not production.
- **This is the honest residue of "exact at M = 128"**: the row is exact, but transparency at k = 0 also needs a resolved trace. Production number: `trunc313.py` on the re-polished orbit (§4).

### 1.6 Jacobian consistency and re-polish (small size) [IND, float]
- **`jcheck.py`** on `/tmp/claude-0/sd/r300.npz` (12,6,24,2; R = 300): identical pass in both modes. Rel err 2e-13 (Ω) and 1.6e-15 (random) at h = 10⁻⁴. In arb mode the residual direction gives 2e-10.
- **`jtrace313.py`** (k = 0 trace rows only):

| mode | random k = 0 field, h = 10⁻⁴ / 10⁻⁶ | random field | \|Jv\| on those rows |
|---|---|---|---|
| off | 4.1·10⁻¹² / 3.4·10⁻¹⁰ | 4.4·10⁻¹¹ / 8.6·10⁻¹⁰ | 11.146 |
| **arb** | **4.1·10⁻¹² / 3.3·10⁻¹⁰** | 3.6·10⁻¹¹ / 7.1·10⁻¹⁰ | **11.358** |

  The new row is active in both the residual and J, and consistent.
- **Re-polish from the converged symbol orbit** (`repolish_r300_M24*.log`):

| quantity | value |
|---|---|
| \|R\| when the row is switched | 2.6·10⁻⁷ → **5.4·10⁻³** (all in k = 0) |
| Newton, banded PC | 8.5·10⁻⁵, 7.5·10⁻⁹, **1.2·10⁻¹²** (3 iterations) |
| Newton, `GAL_PC_MODE=oseen` | 3 iterations to 4.8·10⁻¹¹ (gmres 53–71) |
| Ω | 0.4791847999 → **0.4788349909** |
| C_d | 1.550202 → 1.548464 |
| meta | `dtn_k0=arb`, `bc_m0=DTN` |

- **Tests.** `tests/test_bc.py` 53 PASS. `tests/test_gal_bc_0F.py` 24 PASS (default `off` unchanged). `test_k0arb313.py` 6 PASS.

## 2. (b) Ê without a Dirichlet edge: Lemma 313-E [PROVED]

**Why not just put row A on Ê's edge.**
- 85 §2.1(a) uses v = 0 on ∂D to make transport skew.
- With v ≠ 0 at R, Re⟨(Ū·∇)v, v⟩ = ½∮_R(Ū·n)|v|². This term is sign-indefinite: Ū·n ≈ cos θ, and the upstream half is inflow.
- A Laplace-DtN Ê would therefore need a new boundary lemma, and it would still reflect the vortical part. The exact fix is to remove the edge.

**Setting.**
- Ω₁ = {|x| > 1}, with H(Ω₁) and V(Ω₁) = H¹₀ ∩ solenoidal.
- Ū_w is the coefficient field that L_w uses on r ≥ ρ_b (= x̄ on D₂ under T1-a, blended to e₁ outside), and Ũ_w = Σ_{j≠0} χ_wU_j e^{ijΩt}.
- Require Ū_w ∈ W^{1,∞}(Ω₁). If the blend is in velocity, div Ū_w = ∇χ_w·(x̄ − e₁) ≠ 0. Then the real term −½∫div Ū_w|v|² is added to σ̄ in S. Blending the stream function avoids it.
- **A sharp cut χ_w = 1_{r≤R} is not allowed** (306 T1-c's "χ_w ≡ 0 on r > R" must be read as a smooth cut over [R, R + ℓ]).
- Define S_w(s, ε) := sup_{Ω₁}[σ̄_w + s|ω̄_w|/2 + s²ū_w²/(4εν)], together with C̃_w and G̃_w (85 §1) over Ω₁.

**Lemma 313-E.** For |k| ≥ K, put m_w := s|k|Ω − S_w > 0. Then:
1. L_k^w := ikΩ + νA + P[(Ū_w·∇) + (∇Ū_w)] : D(A) ⊂ H(Ω₁) → H(Ω₁) is invertible, with ρ₀ ≤ √(1+s²)/m_w and ρ₁ ≤ √(1+s²)/(2√((1−ε)νm_w)).
2. 85 Thm 1 holds on Ω₁ verbatim (with C̃_w, G̃_w, θ_w).
3. Ê_∞ := (L_E^w)⁻¹ on Ω₁ is the time tail.
4. Its restriction to D₂ is C's |k| ≥ K_E block, and **its 306 defect is r_Ê ≡ 0**, both potential and vortical.

*Proof.*
- **(i) Steps 1–4 of 85 Lemma 3L** use only the energy identity. On Ω₁, 2.1(a) holds for v ∈ V(Ω₁) by density of C_c^∞ solenoidal fields. The form ∫(Ū·∇v)·v̄ is H¹-continuous because Ū is bounded. There is no edge term at R, and v = 0 at r = 1. 2.1(b) is pointwise. So (1−ε)νy² + m_wz² ≤ √(1+s²)‖g‖z, exactly as in 85.
- **(ii) Step 5 (Fredholm on a bounded D) is replaced by continuity in t ∈ [0, 1]** for L^t (coefficients tŪ_w):
  - S_w(t) ≤ S_w, since each term scales by t or t², so m_t ≥ m_w.
  - The D(A) bound ν‖Av‖ ≤ (1 + |k|Ωρ₀ + C̄_wρ₁ + Ḡ_wρ₀)‖L^tv‖ is uniform in t (85 Thm 1, step 5).
  - L^0 = ikΩ + νA is invertible: A is self-adjoint and ≥ 0 on H(Ω₁), and k ≠ 0.
  - Uniform a priori bounds plus invertibility at t = 0 give invertibility at t = 1.
- **(iii) Thm 1** is an ℓ²_w contraction built only from ρ₀, ρ₁, C̃ and G̃, so it transfers unchanged.
- **(iv) Defect.** Ê_∞'s output solves L_w exactly on all of r > 1. In 306 Lemma 306-1, take ũ = Ê_∞y itself: there is no edge, so ρ_h = 0 on this block. It is in the T3 class (L², k ≠ 0; 12 Thm N). ∎

**Consequences.**
- **θ_Ê (309 §3: ≤ 0.0334 at (50, 300), IND in k and r, model gap) is withdrawn.** There is nothing to bound, so the sup over k is moot.
- **K_E.** The 85 threshold changes only if S_w > S_{D₂}. Outside D₂, σ̄ = ω̄ = 0 and ū = 1; in the blend zone ū ≤ 1 + |x̄ − e₁| and σ̄ ≲ |∇χ_w||x̄ − e₁|. The 85 binding point is the shoulder (ū = 1.19 at r ≈ 1.7), so S_w = S_{D₂} unless the blend is steep. **Owed (cheap, orbit sups):** S_w, C̃_w and G̃_w over the blend zone, added to the 85 §6 branch-and-bound list.
- Ê is no longer a D₂ object. C uses it only through 𝒞_{χ₁} (r ≤ ρ_c), the internal T⊕Ê Schur and the 209 Q-leakage. Those couplings are supported where U_j,w ≠ 0, i.e. in D₂ ∪ blend. **105 §1's "v = 0 on ∂D₂" for Ê is replaced by "Ê on Ω₁"; no other 105 statement used the Dirichlet edge** (z_ec is the Caccioppoli decay from the data support, which is unchanged).

## 3. (c) T2's remaining defect budget (306 §3, after 309 + 313)

ρ_h = r_int + r_lift + r_DtN + r_trunc + r_Mfar + r_0F + r_Ê + r_w, and Π_c(k=0) ≤ c_{S₂}N_A‖ρ_h‖_N (306 §4).

| piece | 306 | 309 | **313** |
|---|---|---|---|
| r_0F (m = 0 swirl) | OPEN | DELETED under DTN | **DELETED.** gal_newton now records bc_m0 and dtn_k0 in meta; refusal in gal_checks/certinv still owed |
| r_Ê (time tail) | OPEN | θ_Ê ≤ 0.0334 (IND) | **0, EXACT (Lemma 313-E).** Owed: S_w, C̃_w, G̃_w over Ω₁ (orbit sups) |
| r_DtN, k = 0 | OPEN | symbol, 2–8·10⁻⁴ per mode, ε_vis 6.9·10⁻²; invisible part OPEN | **≤ R·‖Xrad‖₂·‖ω_h,0\|_R‖, Xrad ≤ 8.8·10⁻¹⁶ entrywise (CLOSED, arb), with `GAL_DTN_K0=arb`.** No invisible part. Requires the re-polished orbit |
| **r_trunc,0** (new: exterior ω_r above M) | — | (inside the "aliasing" remark of 309 §2 reading 2) | **≤ R·Σ c(m′)\|ω_h,m′\|**, with c tabulated (≤ 10⁻¹⁰ for m′ ≤ 16, 1.6·10⁻⁵ at 96, O(1) at 128). **OPEN, orbit** (`trunc313.py`). This is now the k = 0 transparency item |
| r_DtN, k ≠ 0 | OPEN | symbol: k = 1 per mode 2.8·10⁻⁶–2·10⁻⁵; ε_vis 1.6·10⁻³ | **unchanged (OPEN-small).** The same closed form with complex G_n(k) = μK_n′(μR)/K_n(μR) gives exact rows. Cost per (k, Ω-anchor) is ≈ 3–4× the k = 0 table (complex arithmetic, \|μ\| ≥ λ). dX/dΩ = T₊ diag(∂_ΩG_n) T₋ is analytic. Not built |
| r_lift (m ≠ 0 rows A/B, c-row residual) | certinv2 `--rhs`, OPEN as a run | — | unchanged: reported in N from the certinv2 run at the R₀ = 300 layout |
| r_int (Z₁^c) | OPEN as a run | — | unchanged. r_trunc,0 belongs to the same |m| > M accounting |
| r_Mfar | EXACT (79) | — | unchanged |
| r_w (wake beyond R) | relocated to 110 K | — | unchanged. Lemma 313-E requires χ_w to be a smooth cut, not 1_{r≤R} |

**Net.**
- T2 = ‖r_int‖_N + ‖r_lift‖_N + ‖r_trunc,0‖_N + ‖r_DtN,k≠0‖_N + O(10⁻¹⁶)·‖ω_h,0‖.
- **No orbit-free piece remains OPEN apart from the k ≠ 0 exact rows**, which are optional: the symbol remainder is 10⁻⁵ level per mode.
- All other entries need the production orbit: the certinv2 run, `trunc313.py`, and N_A (309 §4).
- Against 309's estimate N_A ~ 3·10³, the requirement ‖ρ_h‖_N ≲ 10⁻⁴/c_{S₂} is now **not violated by any orbit-free piece**: θ_Ê and the k = 0 symbol defect are gone.

## 4. Re-polish (pod)

**The converged orbit must be re-polished.** Its k = 0 edge rows are the symbol rows. Under `GAL_DTN_K0=arb`, \|R\| jumps to the 10⁻³ level (at M = 24, R = 300), and Ω and C_d move by ~10⁻³ relative.

**Step 0: the table must exist on the pod.** `bundle.sh` excludes `*.npz` and `_dtncache`, and does not ship `a313/`. Use either option:
- copy `scripts/a313/dtnK0arb_v1_M128_R300.0_Re65.0.npz` to `scripts/gal/_dtncache/` on the pod (sha256 prefix `4ab3844feb2a8fde`, 1.06 MB);
- or ship `scripts/a313/dtnk0_313.py` and run
  ```
  python3 scripts/a313/dtnk0_313.py build 128 300 --procs=8 --out=scripts/gal/_dtncache/dtnK0arb_v1_M128_R300.0_Re65.0.npz
  ```
  This needs python-flint, takes ~5 min on 8 procs, and the result must match the sha prefix.

**Step 1: re-polish** (same environment as `orbit300.sh` step 2):
```
cd scripts/gal && export GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_DTN_K0=arb OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GAL_THREADS=1 \
  GAL_PC_PROCS=9 GAL_ETA_MAX=1e-2 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_PC_CAP_GB=55 && \
python3 -u gal_newton.py --seed /workspace/R300_orbit_23_14_128_8.npz --size 23,14,128,8 \
  --out /workspace/R300_orbit_23_14_128_8_k0arb.npz --maxit 12 > /workspace/R300_k0arb_newton.log 2>&1
```

**Step 2: follow-ups on the new npz** (meta must show `dtn_k0=arb`, `bc_m0=DTN`):
```
GAL_R=300 GAL_RE=65 GAL_DTN_K0=arb python3 ../a313/trunc313.py /workspace/R300_orbit_23_14_128_8_k0arb.npz 23,14,128,8 \
  _dtncache/dtnK0arb_v1_M128_R300.0_Re65.0.npz ../a313/dtnK0arb_v1_M128_R300.0_Re65.0_oob313.npz
```
Then run `na309.py` with `GAL_DTN_K0=arb`. Do **not** run defect_dd with `GAL_DTN_K0=arb`: it refuses by design until the X₀ table is plumbed into the dd tables.

The `_oob313.npz` file is produced by `python3 sym313.py dtnK0arb_v1_M128_R300.0_Re65.0.npz 8 96 1024`, which has already been run in `a313/`.

## 5. Self-referee
- **S1.** "Exact" means P_MXP_M: the exact DtN on band-limited traces. It is not exact for the true orbit trace, whose |m| > M content is the Galerkin truncation. That part is r_trunc,0 (§1.5), and it is stated, not hidden.
- **S2.** The certified object is the arb table, whose Xrad is a rigorous bound. The PDE reference is a float cross-check (IND), and its own error is ≤ 6·10⁻¹¹ judged by self-spread.
- **S3.** The arb `bessel_k` precision loss (≈ 2z/ln 2 bits) is handled by boosting and checked via `rel_accuracy_bits`. At order 1 and prec ≈ 2z/ln 2, arb's `bessel_k` was observed to stall, hence the Wronskian for K₁.
- **S4.** Lemma 313-E inherits 85's hypotheses (sups ASSUMED until certified). It needs Ū_w Lipschitz on Ω₁, and the exterior-domain Stokes operator self-adjoint ≥ 0 (standard: Friedrichs extension on V(Ω₁)). I did not re-derive 105's collar/Schur constants with Ê_∞; §2 argues that none of them used the Dirichlet edge.
- **S5.** The k = 0 table is Ω-free, so its Newton column is unchanged (`rows_from_omega_dOmega` returns 0 at k = 0). The k ≠ 0 rows and the DtN anchor logic are untouched.
- **S6.** defect_dd is blocked rather than synced. The certificate cannot be run with the new row until `dd_tables` carries X₀ as an exact (or interval) dense k = 0 block. **Owed, script-sized.**
- **Reproduce** (from `scripts/a313/`):
  - `python3 dtnk0_313.py build 128 300 --procs=2`
  - `python3 dtnk0_313.py polytest 16 300`
  - `python3 ref313_pde.py 128 300 --L=6,8,12 --Nr=96,128 --Mref=768 --table=<npz>`
  - `python3 sym313.py <npz> 8 96 1024`
  - `GAL_DTN_K0=arb|off GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_DTN_ANCHOR=0.472 python3 jtrace313.py /tmp/claude-0/sd/r300.npz 12,6,24,2`
  - `python3 test_k0arb313.py`

## Referee (v67, 2026-10-01): ACCEPTED
- Logs checked:
  - `ref313_M128_R300.log`: max|X_ref−X₀| is 1.7–3.1e-12 at the resolved (L, N_r). The 5.5e-11 value comes from the under-resolved L = 12, N_r = 96 run, as stated.
  - `test_k0arb313.log`: ALL PASS, including that the k = 1 row is unchanged.
  - `jcheck313.log`: FD relative error at h = 1e-4 is 1.5–1.8e-15.
- The closed form, the tail bound and the polytest form an independent chain, and they agree.
- Notes:
  - r_trunc,0 at m′ near M is O(1) per mode. It is now the live k = 0 term and is decided by the orbit.
  - defect_dd refuses arb mode until X₀ is carried.
  - **The converged orbit must be re-polished with GAL_DTN_K0=arb.** At M = 24 the |R| jump was 2.6e-7 → 5.4e-3.
