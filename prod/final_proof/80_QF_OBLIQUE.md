# 80 — The QF cost of (b′) and the physical oblique angle on the real layout

2026-09-28. This answers REFEREE_LOG "referee of 66–67", item 67 MAJOR (the core component QF ≠ 0 is not booked), and 67 §4 / S5 (sin²∠(J, T_B) must enter γ_Σ; the rule came from one test chain). Inputs read: 67, REFEREE_LOG 66–67, 61, 71, 75, 76, 02 v16–v18. **02_LEAF_LEDGER.md was not edited.** No other proof file was edited. The proposed ledger line is in §6.

Labels: PROVED, COMPUTED-RIGOROUS, INDICATIVE (IND), OPEN.

**Scripts** (all in `scripts/`, float, IND; `OMP_NUM_THREADS=2`):

| script | log | purpose | time |
|---|---|---|---|
| `qf_common.py` | — | the true erf-ramp S (35 §1.1), the 71 layout (edges, p_e, targets, ring M_e) | — |
| `qf_bandwidth.py` | `qf_bandwidth.log` | (A) radial leakage η by exact 1-D SVD with the rational test factors; (B) the 2-D Chebyshev × Fourier ℓ¹ tail of e^{ikS} per element: the margins (Δp, ΔM) | 7.5 min |
| `qf_sector.py` | `qf_sector.log` | angular margin if the transfer is needed only on a wake sector | 20 s |
| `qf_oblique.py` | (library) | per-mode global principal angle J vs T_B in ‖Δu‖ on an arbitrary layout, with 54 §1.2 M-jump bookkeeping and a per-element binder | — |
| `qf_jump.py` | `qf_jump.log` | M-jump test (two orientations, two node rules) and the 71 ring layout | 1.5 min |
| `qf_layout.py` | `qf_layout.log`, `qf_layout_gen2.log` | the 71 elements with global M; generated layouts under the μ rule; verification of sin²_min | 3–5 min per layout |

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | QF lemma | After a w-frame Galerkin polish with test space W, for every physical core test t: \|⟨F_k, t⟩\| ≤ ‖f̃_k‖·dist(e^{−ikS}t, W). So **‖QF_k‖_{J*} ≤ η_k‖f̃_k‖** with η_k := sup_t dist(e^{−ikS}t, W)/‖t‖ | PROVED (§1.1) |
| 2 | Size of the leakage without margin (W has the same index set as J) | η ≈ 0.8 at k = 1 and **η = 1.00 for k ≥ 8** on every h = 4 element (r ≥ 4); 0.05–0.9 on [2.5, 4]; ≤ 0.2 for r < 2.5 (S ≈ const there) | IND |
| 3 | Amplification, against the 76/75 budgets | Y_S,QF ≤ A_core·η·‖f̃‖. With ‖f̃‖ at its own tail slot (9.9e-12) and A_core = 3.88e3 (75): **3.8e-8, i.e. ×13 over the whole Y_S slot (2.9e-9)**. With 63's crude κ_Q ~ 5e6: 5e-5. **The referee's MAJOR is confirmed** | IND (plug-ins) |
| 4 | Resolution that makes it fit (10% of Y_S) | Need η ≤ 7.6e-3 (A_core) or 5.9e-6 (κ_Q). Radial margin Δp over the core's p_e: ≤ 3 for r < 2.5; 8 on [2.5, 4] at k = 25; **62–64 (k = 25) and 116–118 (k = 50) on the h = 4 elements**; rule of thumb Δp ≈ 1.25κ_e h_e + 8, κ_e = k·sup_e\|∂_rS\|. Angular margin (full ring): **ΔM = 208 / 639 / 1559 / 2873 at r = 100** for k = 1 / 8 / 25 / 50 | IND (§1.3) |
| 5 | Decision on QF | **Route P (recommended):** x̄ is solved and stored as a physical Galerkin element of J, with physical tests (this is v18's Galerkin pipeline, doc 77). The demodulated w̃ is used only as a Newton initial guess and preconditioner. Then QF = the exact-residual refinement floor (76 §2.3), with no margin and certinv +0. The cost moves into a single check: ‖(I−Q)F(x̄_G)‖ ≤ 9.9e-12 on the new layout. **Route W** (keep w-storage) needs the margins of item 4 in the x̄ solve. At k = 25 that is p_w = p_e + 64 radially and M_w ≈ 603 + 1559 angularly at r = 100. That exceeds 35's storage gain of ×1.25–1.8, so route W is a net loss | decision; IND |
| 6 | sin² as a function of μ, on the real layout | sin²∠(J, T_B) depends essentially only on μ = m/(a_eΛ_r,e): 0.84 (μ = 0.81), 0.75 (0.98), 0.59 (1.24), 0.48 (1.44), 0.35 (1.70), 0.30 (2.0), 0.11 (2.7), 0.009 (5.6). 67's one-chain calibration (0.77 at μ ≈ 1.3) was optimistic | IND (upper bounds; exact per-mode Gram, truncated T) |
| 7 | **NEW: M-jumps are fatal** | With ring-variable M_e (54 §1.2 sectors, 71 T6, v17's wall M_w = 263), every node where M jumps makes J and T_B **degenerate** for the modes just above the lower M: sin² = 1.7e-4 at m = M_low + 1, falling to 7e-7. This holds for both orientations and both node rules. On the 71 ring layout, sin² goes from 0.67 (m = 91 = M_e) to **1.2e-4 (m = 92)** and to **4.4e-8 (m = 263)** | IND (upper bounds on sin²; robust by 10³) |
| 8 | 71 layout with global M = 603 | sin²_min = **1.5e-3** (element [1.5, 2.5], μ = 8.5). [4, 12] gives 7.2e-3 (μ = 8.5), and the far element 0.84. Unusable | IND |
| 9 | **Fix, and γ_Σ after it** | (i) **Global M = 603 on every element, the wall included** (no M-jumps). (ii) **Radial μ rule: Λ_r,e ≥ max(target_e, M/(μ* a_e))**. This forces geometric elements with b/a ≈ 1 + 0.218μ* at p ≈ 64 on [1, 28]. **[4, 12] becomes 4, 4.859, 5.903, 7.171, 8.712, 10.583, 12.856 with p = 64** (μ* = 1.0). Verified: **sin²_min = 0.738 at μ* = 1.0** (converged: Lt 16/24 agree), and 0.551 at μ* = 1.3. In 75's convention g = ‖T‖/sin² = 69.8/0.738 = **94.6 (+15% on 75's 82.1)**, or 127 (+54%) at μ* = 1.3 | IND; layout table §3.4 |
| 10 | Cost of the fix | Radial Σp_e: 599 (71) → **1504** (μ* = 1.0) or 1190 (μ* = 1.3). Per-harmonic n = Σp_e·(2M+1): 4.2e5 (71 ring, invalid), 7.2e5 (71 global, invalid) → **1.82e6** (μ* = 1.0) or 1.44e6. Both are below 54's planned headline of 1.96e6, but **×2.5 against the 71 layout with global M.** The certinv cost must be rerun through 55/56's model | IND; OPEN (cost rerun) |
| 11 | Still OPEN | P1 (61) recertification of the new elements (new ρ, non-tabulated p); 62 form (b) γ_Σ on the new layout with the convective coupling; route P's check on (I−Q)F; the −PΔ test functions in the leakage lemma (the SVD used −Δ) | OPEN |

## 1. Part (1): the QF cost

### 1.1 Lemma QF [PROVED]
Setting: x̄_k = e^{ikS}w̃_k. F_k = e^{ikS}f̃_k, with S real. W is the w-frame polish test space, so ⟨f̃_k, τ⟩ = 0 for all τ ∈ W in the L²(D) pairing in which the tests act. Let t be any physical core test function (t = −PΔφ, φ ∈ J, or −Δφ in 47's pairing). Then:

  ⟨F_k, t⟩ = ⟨f̃_k, e^{−ikS}t⟩ = ⟨f̃_k, e^{−ikS}t − τ⟩  for every τ ∈ W,

and so |⟨F_k, t⟩| ≤ ‖f̃_k‖·dist(e^{−ikS}t, W). Taking the sup over ‖t‖ = 1:

  **‖QF_k‖_{J*} ≤ η_k‖f̃_k‖,  η_k := sup_{t ∈ Test(J)} dist(e^{−ikS}t, W)/‖t‖ ∈ [0, 1].**

Remarks:
- Only unimodularity and Galerkin orthogonality are used. Pointwise |e^{−ikS}t| = |t| gives η ≤ 1.
- **Sharpness.** η ≈ 1 is attained when W is the demodulated copy of J's own index set: e^{−ikS}t then carries its content |k|g_S·h above W's degree. 67 §3.2 already showed e^{ikS}J nearly ⊂ T_B for k ≥ 4, and this is the same statement.
- **Multiplication bound (used in §1.3 B).** If W ⊇ (Chebyshev degree ≤ p_e + Δp) × (Fourier ≤ M + ΔM) × Test-structure, then η ≤ Σ_{n > Δp or |j| > ΔM}|a_{nj}|. Here a_{nj} are the Chebyshev–Fourier coefficients of e^{−ikS} on the element, and |T_n e^{ijθ}| ≤ 1. This bound is crude (ℓ¹) but safe.

### 1.2 Amplification and budget
In 75's Schur split, the core-tested residual is in Y_S and enters X through C. So **Y_S,QF = ‖C_kQF_k‖ ≤ ‖C‖·η_k‖f̃_k‖**, with ‖C‖ = A_core (75 R4 moved 63's κ_Q risk into it).

Budgets (76 §3, design point Y_tgt = 7.2e-9):
- Y_S slot: 2.9e-9.
- Tail slot: ‖F_T‖ + ‖(I−Q)LCF_S‖ ≤ 9.9e-12. Since ‖F_T‖ = ‖(I−Q)F‖ ≤ ‖f̃‖ (67 §2.1, exact), ‖f̃‖ must itself sit near 9.9e-12.

Evaluations:

| scenario | η | Y_S,QF | vs Y_S slot 2.9e-9 |
|---|---|---|---|
| no margin, ‖C‖ = A_core = 3.88e3 | 1 | 3.8e-8 | **×13 over** |
| no margin, ‖C‖ ~ κ_Q ~ 5e6 (63 R3, crude) | 1 | 5e-5 | ×1.7e4 over |
| requirement at 10% of the slot, A_core | ≤ **7.6e-3** | 2.9e-10 | fits |
| requirement at 10% of the slot, κ_Q | ≤ **5.9e-6** | 2.9e-10 | fits |

The alternative of killing QF by a physical correction δ = −CQF (76 §2.3 refinement) without enlarging W does not escape this cost. It moves the cost into the tail slot as ‖(I−Q)LJ‖·A_core·η‖f̃‖, and ‖(I−Q)LJ‖ ~ β is unestimated and possibly ≫ 1 (75 R3). It does escape the cost if x̄ is *converged* in the physical Galerkin sense (route P, §1.4), because then δ is a truncation-level difference and not an A_core-amplified one.

### 1.3 The resolution that makes it fit [IND]

**(A) Radial, exact 1-D SVD** (`qf_bandwidth.log` A). Settings: θ = 0, the worst case for ∂_rS. Test space {Δ_mφ : deg φ ≤ p_e} (so the 1/r and 1/r² factors are included), and W = {Δ_mφ̃ : deg ≤ p_e + Δp}. The results are m-independent to 3 digits (m = 0 vs m = M_e).

| element (p_e) | k | Δp = 0 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|
| [1, 1.5] (48) | 25 | 8.3e-3 | 4.2e-7 | 4.5e-12 | — | — |
| [1.5, 2.5] (24) | 25 | 0.11 | 1.4e-4 | 6.4e-8 | — | — |
| [2.5, 4] (32) | 25 | 0.89 | 6.4e-2 | 9.3e-4 | 2.2e-8 | — |
| [4, 12] (64) | 1 | 0.79 | 1.2e-2 | 2.6e-4 | 4.9e-7 | 1.2e-11 |
| [4, 12] (64) | 8 | 1.00 | 1.00 | 1.00 | 0.22 | 1.2e-6 |
| any h = 4 element | 25, 50 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

**(B) Margins from the 2-D ℓ¹ tail** (`qf_bandwidth.log` B, true S, full ring). Each entry is Δp,ΔM at η ≤ 7.6e-3 / η ≤ 5.9e-6.

| element | k = 1 | k = 8 | k = 25 | k = 50 |
|---|---|---|---|---|
| [1, 1.5] | 0,0 / 3,6 | 1,2 / 4,7 | 1,3 / 4,8 | 2,4 / 4,10 |
| [1.5, 2.5] | 1,3 / 4,9 | 2,5 / 6,11 | 3,7 / 7,15 | 4,9 / 8,18 |
| [2.5, 4] | 2,5 / 6,14 | 5,11 / 9,21 | 8,20 / 14,33 | 13,31 / 19,46 |
| [4, 12] | 8,24 / 17,50 | 23,70 / 34,104 | **62,168** / 71,208 | 116,306 / 127,352 |
| [28, 36] | 6,75 / 9,158 | 24,229 / 30,336 | 63,557 / 72,683 | 117,1024 / 128,1163 |
| [92, 100] | 6,208 / 9,441 | 25,639 / 31,939 | **64,1559** / 72,1912 | 118,2873 / 129,3262 |

The column "@2⁻⁵⁰" in the log sits at the DCT float floor and is meaningless (S5).

**As a function of k, element and phase gradient.**
- Radial: Δp ≈ 1.25κ_e h_e + 8, with κ_e = k·sup_e|∂_rS| = k g_S·g′ (g′ = (1 + erf u)/2, which is ≈ 0 for r < 2.5 and ≈ 1 for r ≳ 6). This is a Bessel-type tail J_n(κh) of the Chebyshev expansion of e^{iκhs}, and it fits all rows within +8/−4.
- Angular (full ring): ΔM is driven by k g_S r|sin θ| over the ring, plus the kink of the ramp at x₁ = x_on (width w_d/(r sin θ) in θ). The observed range is ΔM ≈ 1.2–4 × k g_S b_e.

**Sector variant** (`qf_sector.log`). If the transfer is needed only on |θ| ≤ θ₀, then ΔM at r = 100, k = 25 falls from 1497 to 525 / 294 / 249 for θ₀ = 0.3 / 0.15 / 0.08. The price is an extra certified term ‖(1−χ)f̃‖·A_core, i.e. f̃ off-wake ≤ 7.6e-3·‖f̃‖. That is unverified.

### 1.4 Decision [decision; IND]
- **Route W** (store x̄ demodulated, polish in the w-frame). The polish is Galerkin, so W is also the trial space. At K = 25 that gives p_w,e = p_e + 64 on every r ≥ 4 element and M_w ≈ 603 + 1559 at r = 100 (full ring). This is several times the physical core, and it more than cancels 35's ×1.25–1.8 storage gain. It is only sensible for the first few harmonics, where the margins are small (k = 1: +8 radial).
- **Route P (recommended).** Solve x̄ as a Galerkin element of the physical J with physical tests. This is exactly v18's decision ("x̄ produced in the Galerkin model the proof certifies"), with 76 §2.3's dd plus 1–2 exact-residual refinements.
  - Then QF(x̄) is the refinement floor, ≤ 2⁻⁷⁰-relative, so Y_S,QF is negligible, with **no margin and certinv +0**.
  - The tail datum is Y_T = ‖(I−Q)F(x̄_G)‖, the physical top content. It is exactly what 76's 9.9e-12 slot budgets, and it no longer carries 67 §2.1's "≈ 1 with w-polish" discount.
  - Demodulation survives as the Newton initial guess and preconditioner, and optionally for evaluating F through exact products (67 §1 uses 2–3).
  - **The one check route P needs:** doc 77 must measure ‖(I−Q)F(x̄_G)‖ per harmonic on the §3.4 layout. That layout's J (Σp = 1504, M = 603 everywhere) is ≫ 35's physical x̄ count (N_tot ≤ 311), so it is expected to fit. The worst case is k ≈ 25 in the far ring, where the physical phase content e^{ikS} needs ~+64 radial degrees if x̄'s content there is not already below 1e-12.
- **67 §0 item 3 / §2.3 must be amended:** "≈ 1 with polish, certinv +0" holds for Y_T alone. Y_S carries A_core·η‖f̃‖ unless route P is used or the margin of §1.3 is paid.

## 2. Part (2): the oblique angle on the real layout

### 2.1 What is computed
- The level-2 energy ‖Δu‖² splits exactly over ψ-modes m (61 §1). So the viscous Gram of J ⊕ T_B, and hence the angle, is **exactly** a per-mode 1-D problem. This is not a model.
- `qf_oblique.angles` builds, for one m, on any layout:
  - **J:** bubbles of degree ≤ p_e on elements with m ≤ M_e, plus the C² quintic-Hermite nodal functions (in J iff m ≤ max(M_left, M_right), 54 §1.2), plus the wall ψ″ function.
  - **T_B:** bubbles of degree in (p_e, p_e + Lt] on elements with m ≤ M_e; all bubbles (degree ≤ p_e + Lt) on elements with m > M_e; and the nodal functions not in J.
- sin² = σ_min((I − P_J)Q_T)². The per-element binder uses the T functions touching element e.
- Truncating T can only *raise* the minimal angle, so every sin² here is an **upper bound**. Lt = 16 vs 24 agree to 4 digits at every reported minimum.

### 2.2 The universal curve sin²(μ)
From `qf_layout.log` (71 elements with global M) and `qf_layout_gen2.log`. μ = M/(a_eΛ_r,e), with 61's conservative Λ_r. Values are at m = M = 603, where every minimum sits. Elements with b/a from 1.09 to 3 fall on one curve:

| μ | 0.81 | 0.89 | 0.98 | 1.10 | 1.24 | 1.30 | 1.44 | 1.70 | 2.00 | 2.67 | 3.06 | 5.6 | 8.5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sin² | 0.843 | 0.801 | 0.746 | 0.676 | 0.587 | 0.607 | 0.478 | 0.352 | 0.303 | 0.109 | 0.087 | 0.0085 | 0.0016 |

The b/a of the element does not enter separately. 67's "thin elements are fine" held only because ring-variable M kept μ ≈ 1 there. The mechanism is 67's: the m²/r² terms of ‖Δu‖ break the hierarchical ψ‴-orthogonality of bubbles once m/r exceeds the radial resolution Λ_r.

### 2.3 NEW: M-jumps destroy the split (`qf_jump.log`)
Two elements [12, 20, 28], p = 32:

| m | M = (100, 300) jump | reversed (300, 100) | no jump (300, 300) |
|---|---|---|---|
| 101 | 1.7e-4 | 9.1e-4 | 0.79 |
| 120 | 7.2e-5 | 3.9e-4 | 0.70 |
| 200 | 5.6e-6 | 3.1e-5 | 0.31 |
| 300 | 7.4e-7 | 4.1e-6 | 0.095 |

- The node rule "nodal in J iff m ≤ **min**(M_l, M_r)" is equally degenerate (9e-4 … 7e-7).
- The binder is always the element with the lower M. For m > M_e, *all* of mode m on it is tail, including the low bubbles. Those, together with J's side of the node, reproduce a J-direction to 10⁻²–10⁻³ in amplitude.

On the 71 ring layout (54 sectors, M_e = ⌈b_e·target⌉):

| m | 0 | 91 (= M_e of [1.5, 2.5]) | 92 | 145 | 212 | 263 |
|---|---|---|---|---|---|---|
| sin²_min | 0.928 | 0.671 | **1.2e-4** | 1.2e-5 | 2.7e-6 | **4.4e-8** |

**Consequences:**
- The viscous Schur factor of 62 is ν·sin²_min, so g ≥ 1e9 on the 71 ring layout. Ring-variable M_e is incompatible with the Schur gluing.
- This kills 54's "sectors" bookkeeping, 71 T6 and v17's variable-M wall (M_w = 263 with modes 264–603 on the r = 1.5 nodes). **J must carry the same angular set on every element.** 71 already recommended a global M, and it is now required.

### 2.4 The 71 elements with global M = 603 (`qf_layout.log`, L0g)
sin²_min = **1.5e-3** at m = 603, binder [1.5, 2.5] (μ = 8.5). The other elements:

| element | μ | sin² |
|---|---|---|
| [1, 1.5] | 3.06 | 0.087 |
| [2.5, 4] | 5.6 | 0.0085 |
| [4, 12] | 8.5 | 0.0072 |
| [12, 20] | 2.8 | 0.14 |
| [20, 28] | 1.7 | 0.42 |
| [28, 36] | 2.7 | 0.11 |
| [92, 100] | 0.81 | 0.84 |

So "split [4, 12] or raise p ×4" (67) is necessary but far from sufficient. Every element with a < M/Λ_r is degenerate.

## 3. The fix and the recommended layout

### 3.1 Rule
(i) Use a global M = 603 on all elements, including the wall element.

(ii) Size each element e = [a_e, b_e] with

  **Λ_r,e ≥ need_e := max(target_e, M/(μ* a_e))**,

where target_e is 71's (175.3 / 36.01 / 17.64 / 6.03 by zone; zone nodes 1.5, 4 and 28 are kept as nodes). p_e is the least p with p/(C_P(p)h_e) ≥ need_e, using 61's C_P table.

In the M-driven region (all of [1, 28], and out to r ≈ 77/μ*), this gives geometric elements of ratio **b/a = 1 + 2·64μ*/(C_P·M) = 1.218 (μ* = 1) or 1.284 (μ* = 1.3) at p = 64.**

### 3.2 Verification (`qf_layout_gen2.log`)

| layout | elements | Σp_e | n = Σp_e·1207 | sin²_min (m = 603) | g = 69.8/sin² (75 conv.) |
|---|---|---|---|---|---|
| 71 ring M_e (54 sectors) | 15 | 599 | 4.2e5 | ≤ 4.4e-8 | ≥ 1.6e9 |
| 71 elements, global M | 15 | 599 | 7.2e5 | 1.5e-3 | 4.7e4 |
| GEN2 μ* = 2.0 (older generator) | 20 | 944 | 1.14e6 | 0.287 | 243 |
| GEN2 μ* = 1.3 | 24 | 1190 | 1.44e6 | 0.551 | 127 |
| **GEN2 μ* = 1.0 (recommended)** | **28** | **1504** | **1.82e6** | **0.738** | **94.6** |

Every element of the μ* = 1.0 layout lies in 0.738–0.776. The minimum does not depend on any single element, so no element is a binder to fix further.

### 3.3 Why μ* = 1.0
- 75 assumed g = 82.1 (15% loss). μ* = 1.0 costs +15% on g. 75's header sensitivity (g 46 → 82 moves the target < 5%) says this is harmless for the target.
- The ε-threshold ε < 0.85/(1 + κ_ct gβ) of 75 R3 scales with 1/g. D2 (ε ≲ 3e-3) is the top blocker, so the +54% of μ* = 1.3 is not worth its 21% saving in n.
- If the certinv rerun (item 10) shows n = 1.82e6 is unaffordable, μ* = 1.3 is the fallback, with g = 127.

### 3.4 Recommended element layout for the Galerkin builders (μ* = 1.0, M = 603 on every element)

| # | [a, b] | h | p | Λ_r (61 C_P) | need | zone target | μ | sin²_min |
|---|---|---|---|---|---|---|---|---|
| 1 | [1.0000, 1.1447] | 0.0724 | 44 | 613.9 | 603.0 | 175.3 | 0.98 | 0.767 |
| 2 | [1.1447, 1.3104] | 0.0829 | 44 | 536.1 | 526.8 | 175.3 | 0.98 | 0.766 |
| 3 | [1.3104, 1.5000] | 0.0948 | 44 | 468.5 | 460.2 | 175.3 | 0.98 | 0.767 |
| 4 | [1.5000, 1.8251] | 0.1626 | 64 | 405.2 | 402.0 | 36.01 | 0.99 | 0.771 |
| 5 | [1.8251, 2.2206] | 0.1978 | 64 | 333.1 | 330.4 | 36.01 | 0.99 | 0.771 |
| 6 | [2.2206, 2.7019] | 0.2407 | 64 | 273.7 | 271.5 | 36.01 | 0.99 | 0.771 |
| 7 | [2.7019, 3.2875] | 0.2928 | 64 | 225.0 | 223.2 | 36.01 | 0.99 | 0.771 |
| 8 | [3.2875, 4.0000] | 0.3563 | 64 | 184.9 | 183.4 | 36.01 | 0.99 | 0.771 |
| 9 | [4.0000, 4.8593] | 0.4297 | 64 | 153.3 | 150.8 | 17.64 | 0.98 | 0.776 |
| 10 | [4.8593, 5.9031] | 0.5219 | 64 | 126.2 | 124.1 | 17.64 | 0.98 | 0.776 |
| 11 | [5.9031, 7.1712] | 0.6341 | 64 | 103.9 | 102.2 | 17.64 | 0.98 | 0.776 |
| 12 | [7.1712, 8.7116] | 0.7702 | 64 | 85.5 | 84.1 | 17.64 | 0.98 | 0.776 |
| 13 | [8.7116, 10.583] | 0.9357 | 64 | 70.4 | 69.2 | 17.64 | 0.98 | 0.776 |
| 14 | [10.583, 12.856] | 1.1367 | 64 | 58.0 | 57.0 | 17.64 | 0.98 | 0.776 |
| 15 | [12.856, 15.618] | 1.3809 | 64 | 47.7 | 46.9 | 17.64 | 0.98 | 0.776 |
| 16 | [15.618, 18.973] | 1.6775 | 64 | 39.3 | 38.6 | 17.64 | 0.98 | 0.776 |
| 17 | [18.973, 23.049] | 2.0379 | 64 | 32.3 | 31.8 | 17.64 | 0.98 | 0.776 |
| 18 | [23.049, 28.000] | 2.4756 | 64 | 26.6 | 26.2 | 17.64 | 0.98 | 0.776 |
| 19 | [28.000, 34.117] | 3.0587 | 64 | 21.5 | 21.5 | 6.03 | 1.00 | 0.767 |
| 20 | [34.117, 41.571] | 3.7269 | 64 | 17.7 | 17.7 | 6.03 | 1.00 | 0.767 |
| 21 | [41.571, 49.571] | 4 | 57 | 14.6 | 14.5 | 6.03 | 0.99 | 0.767 |
| 22 | [49.571, 57.571] | 4 | 48 | 12.3 | 12.2 | 6.03 | 0.99 | 0.759 |
| 23 | [57.571, 65.571] | 4 | 42 | 10.6 | 10.5 | 6.03 | 0.99 | 0.761 |
| 24 | [65.571, 73.571] | 4 | 37 | 9.34 | 9.20 | 6.03 | 0.98 | 0.755 |
| 25 | [73.571, 81.571] | 4 | 33 | 8.33 | 8.20 | 6.03 | 0.98 | 0.747 |
| 26 | [81.571, 89.571] | 4 | 30 | 7.42 | 7.39 | 6.03 | 1.00 | 0.745 |
| 27 | [89.571, 94.786] | 2.607 | 19 | 6.82 | 6.73 | 6.03 | 0.99 | 0.742 |
| 28 | [94.786, 100.00] | 2.607 | 18 | 6.46 | 6.36 | 6.03 | 0.98 | 0.738 |

Notes for the builders:
- Nodes are given to 4 decimals. Use the dyadic rounding of 65 §"element maps"; the μ margin is ≥ 0.2% everywhere, and larger with the true Λ.
- p = 44, 57, 42, 37, 33, 30, 19 and 18 are not in 61's tabulated set, and **every element has a new ρ, so 61 P1 must be rerun on this table** (~160 s). The Λ_r column uses the conservative C_P of the largest tabulated p ≤ p_e.
- **The [4, 12] answer:** it is replaced by elements 9–14 (4, 4.859, 5.903, 7.171, 8.712, 10.583, 12.856), all with p = 64. [12, 28] likewise becomes elements 14–18. 71's radial target 17.64 on [4, 28] (unmet at p = 64 there, C61-2) is now exceeded ×1.5–8.7.
- M = 603 on every element, including [1, 1.5]. The v17 wall M_w = 263 is withdrawn (§2.3). The wall's radial Λ ≥ 460 ≫ 175.3, so q_π is unaffected.

### 3.5 γ_Σ after the fix
- The viscous part of 62's Schur complement is ν·(Gram Schur on T_B) ≥ ν·sin²_min·‖Δt‖². So γ_Σ's viscous factor is **0.738** (upper-bound estimate; a certified value needs the exact J basis and arb).
- In 75's convention g ≈ 69.8/0.738 = **94.6**.
- 62 form (b) (γ_T − λ₊(sym L_tc C L_ct), with the convective coupling) must still be certified on this layout. The angle only sets its viscous ceiling (OPEN, item 11).

## 4. What changes elsewhere (for the authors; not edited)

| doc | change |
|---|---|
| 67 §0 items 3, 5 and §2.3 | "≈ 1 with polish, certinv +0" holds for Y_T only. Book Y_S,QF = A_core·η‖f̃‖, or adopt route P (§1.4). §4's μ calibration is superseded by §2.2 |
| 71 T5/T6, §4 | Ring-variable M_e is excluded (not merely conditional). The layout is §3.4, and T1's c_M uses M = 603 on every element |
| 54 §1.2 / "E headline, sectors" | The M-jump bookkeeping is withdrawn; the n estimate is replaced by 1.82e6 |
| v17 A6 note (wall M_w = 263) | Withdrawn: the wall carries M = 603 |
| 62 / 75 | g = 94.6 (μ* = 1.0) in place of 82.1; γ_Σ form (b) is to be certified on §3.4 |
| 61 | P1 rerun for the 28 new elements and p values |
| 77 (x̄ pipeline) | Route P: physical Galerkin x̄ ∈ J on §3.4 plus 76 dd refinement. Report ‖(I−Q)F‖ per harmonic against 9.9e-12 |
| 55/56 | Cost rerun at Σp = 1504, M = 603 |

## 5. Self-referee (adversarial)

- **S1. Is sin² really the γ_Σ loss, or an artefact of lemma (a)?** It is the minimum of the viscous Gram Schur complement on T_B in ‖Δ·‖. That is an upper bound on the viscous part of any Σ built from this J/T split, in either pairing: the −PΔ form differs by γ ≤ 1 factors applied to both blocks. The loss is real, not a proof artefact.
- **S2. Direction of the numbers.** Truncated T gives sin² ≥ the true value, so every degeneracy claim (§2.3, §2.4) is safe, and the 0.738 is an upper estimate. It is converged in Lt (16 → 24, 4 digits) and in quadrature (NQ 240 vs 400 give 0.9282 at m = 0 on 71, same digits).
- **S3. The M-jump result is numerical, with no analytic proof.** It is robust: two orientations, two node rules, a factor 10³–10⁶ below the no-jump value at the same m, reproduced on the 71 layout at m = M_e + 1. A mechanism sketch is in §2.3. If someone finds a node bookkeeping that avoids it, ring-variable M could return, but none of the natural choices do.
- **S4. μ uses 61's certified (conservative) Λ_r.** The true Λ is ≤ 3% larger, so the true μ is slightly smaller. The curve in §2.2 is in the conservative variable, so the sizing rule is conservative too.
- **S5. The ℓ¹ margins (§1.3 B) are crude upper bounds.** Where comparable, the SVD (A) needs ≤ the ℓ¹ margin (e.g. [4, 12], k = 1: SVD Δp = 8 gives 2.6e-4; ℓ¹ says 8 for 7.6e-3). The 2⁻⁵⁰ column is the DCT noise floor (~1e-13 × 2e6 coefficients). The angular figures are full-ring, and the sector reduction needs an unproven off-wake bound on f̃.
- **S6. Pairing.** The lemma holds in any pairing: t is any test function in L². The SVD used t = Δ_mφ (the −Δ pairing, 1-D). For −PΔ, t carries a harmonic ∇π part, which is analytic on each element, and I expect the same margins. Not computed.
- **S7. Plug-ins.** A_core = 3.88e3 (75's A_SS0 bound) and κ_Q ~ 5e6 (63 R3, crude). The conclusion "×13 over without margin" needs only A_core ≥ 300.
- **S8. Route P's claim "certinv +0"** relies on J resolving physical x̄ at ε_top. This is plausible at Σp = 1504 against 35's N_tot ≤ 311, but it is **not measured**. It is the stated check for 77. The far ring at k ≈ 25 is the place it could fail. If it does, use route W margins for those k only.
- **S9. The J basis.** The builders' J (76's SE basis) may differ from 54's bubbles plus quintic Hermite (e.g. nodal functions of higher order or a different C-continuity). The angle depends on the basis, so `qf_layout.py` must be rerun with the actual basis before γ_Σ is certified.
- **S10. Cost.** n = 1.82e6 is below 54's headline, but it is ×2.5 against the (invalid) 71 global-M layout and ×4.3 against the 71 ring layout. D2's coupled-core cost scales with it. That is the price of a valid split.
- **S11. Time harmonics.** The angle is per-m and k-independent (the viscous Gram carries no k). The QF leakage is per-k and was evaluated for |k| ≤ 50 (F's band, 67 table).

## 6. Proposed ledger line (for the ledger owner; 02 not edited)

> 80 QF/oblique: 67 MAJOR CONFIRMED. ‖QF_k‖ ≤ η_k‖f̃_k‖ (PROVED), with η ≈ 1 for k ≥ 8 without margin, so Y_S,QF ≈ 3.8e-8 = ×13 over the Y_S slot. The fit needs η ≤ 7.6e-3: Δp ≈ 1.25κh + 8 (+64 at k = 25 on h = 4 elements) and ΔM up to +1559 at r = 100. DECISION route P: x̄ is a physical Galerkin element of J (v18/77), with QF at the refinement floor and certinv +0; check ‖(I−Q)F‖ ≤ 9.9e-12 in 77. NEW: M-jumps make J/T_B degenerate (sin² ≤ 1e-4 at m = M_e + 1). Ring-variable M, 54 sectors, 71 T6 and the wall M_w = 263 are WITHDRAWN; global M = 603 everywhere. sin²(μ = M/(aΛ_r)) is universal: 0.75 at μ = 1, 0.30 at μ = 2. 71 layout with global M: sin² = 1.5e-3. FIX: geometric layout (28 elements, b/a ≈ 1.22, p = 64 on [1.5, 41.6]; [4, 12] → 4 | 4.86 | 5.90 | 7.17 | 8.71 | 10.58 | 12.86, p = 64). sin²_min = 0.738, g = 94.6 (+15%), n = 1.82e6. OPEN: P1 rerun for the new elements, γ_Σ form (b) on the new layout, cost rerun. IND (float).
