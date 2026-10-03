# 326 — Item 2 close-out: exact k ≠ 0 rows, the certinv2 (b8) run, the band-edge defect, and N_A on Fix(S)

2026-10-01. Continues 313/317 (ledger item 2, "[A3] C satisfies 117-T up to a Z₁ defect; REQUIREMENT K0"), 309 §2/§4, 306 §3–§4.
Inputs: 306, 309 (+Referee), 313 (+Referee), 317, ledger tail (v69/v70), `gal_bc.py`, `b8_orbit.py`, `b8_block.py`, `certinv2.py`, `na309.py`, `jcheck.py`.
Labels: PROVED / CLOSED (arb) / EXACT / IND / OPEN.

**Code edited** (backups `*.bak_v69_326`):

| file | change |
|---|---|
| `gal/gal_bc.py` | new env **`GAL_DTN_KNZ` = `off` (default, unchanged) \| `arb`**, with the frozen anchor **`GAL_DTN_KNZ_OMEGA`** (float or float.hex). Frozen per process (`knz_dtn_mode`). `Closure.k_table(k)` loads `_dtncache/dtnKarb_v1_M{M}_R{R}_Re{Re}_k{|k|}_Om{hex}.npz` (inline build only if M ≤ 32 or `GAL_DTN_K0_BUILD=1`, else raises with the build command); X₋ₖ = conj Xₖ. Under `arb`, row B at k ≠ 0 is **R(ω_r − [Xₖ(Ω\*) + (Ω − Ω\*)dXₖ(Ω\*)]ω)** and its Ω-column is −R·dXₖ·ω (analytic). `dense_blocks`/Jacobian/PC go through it. New **`check_meta_convention(meta, who)`**: refuses a checkpoint whose `bc_m0 / dtn_k0 / dtn_knz (/Ω*)` differ from the process (warns if meta lacks them) — the refusal owed since 309 §1.4 / 317 S3 |
| `gal/gal_newton.py` | meta also records `dtn_knz` (+ `dtn_knz_omega`, `_hex`) |
| `gal/defect_dd.py` | `closure_rows` **refuses** `GAL_DTN_KNZ=arb` (NotImplementedError), as 313 did for k = 0 before 317. The dd tables do not carry Xₖ yet (owed, §1.6) |
| `b8_orbit.py`, `gal/gal_checks.py` | call `check_meta_convention` (refuse a convention mismatch) |

**New files** (`scripts/a326/`):

| file | what | log |
|---|---|---|
| `ref326_pde.py` | independent PDE reference for any k: (νΔ − ∂ₓ − ikΩ)ω = 0, Fourier × Chebyshev (ref313 + the ikΩ term) | — |
| `sym326.py` | per-k symbol-row remainder on exact band-limited exterior data, operator D_k, out-of-band coupling c_k(m′) | `sym326_M128.log`, `sym326_M24.log` |
| `dtnk_326.py` | **arb builder of Xₖ (and dXₖ/dΩ)** at an exact double Ω\*; `polytest` (complex closed form) | `build_M24_R300_k{1,2}.log` |
| `test_k326.py` | arb table vs PDE reference (X and dX/dΩ by FD) | `test_k326_*.log` |
| `test_knz326.py` | regression for `GAL_DTN_KNZ=arb` (rows, conj at k < 0, Taylor, dΩ, dense_blocks, freeze) | `test_knz326.log` |
| `edge326.py` | (c) band-edge + in-band transparency defects of an orbit, per k, in the Neumann-dual norm N; K0-loop check | `edge326_M24_plumbing.log` |
| `na326.py` | (d) N_A^h on **Fix(S)**, production-feasible (dense packed LU, 10 GB at 23,14,128) | `na326_r300_plumbing.log` |
| `jtrace326.py` | J·v vs FD on the k ≠ 0 trace rows (random + Ω-column) | `jtrace326.log`, `jcheck326.log`, `repolish_r300_M24_exact326.log` |
| `guardtest326.py` | `check_meta_convention` accept/refuse check | `guard326.log` |
| `sym326_M128_R300.npz`, `sym326_M24_R300_Om0.479.npz` | D_k, c_k(m′), rel(m′) tables (k = 0..8 at M = 128, Ω = 0.4392314457) | — |

## 0. Verdict

| item | status |
|---|---|
| (a) k ≠ 0 symbol remainder at M = 128, R = 300 | **Quantified (float PDE reference, IND, ref self-spread ≤ 2.6·10⁻¹²):** per unit trace, relative to R‖ω_r‖, bulk **1.04·10⁻⁴ (k = 1) → 3.1·10⁻⁵ (k = 8)**, band edge m′ = 128: 1.5·10⁻³ → 2.3·10⁻⁴; operator norm ‖D_k‖₂/‖X_k‖₂ = 9.8·10⁻⁴ → 1.6·10⁻⁴ (§1.1). The k = 0 column reproduces 313 digit for digit (1.366·10⁻⁴, 9.88·10⁻²). **This is not small enough to book** against the K0-type threshold (§1.2: ~5‖ω_k‖ in N vs 3.6·10⁻⁶). Hence the 313 approach was extended to k ≠ 0 |
| exact k ≠ 0 rows | **Built and implemented (arb + plumbing); production tables OPEN as a pod run (~2 h, 14 procs).** Closed form Xₖ = λC + T₊diag(Gₙ(k))T₋ with complex Gₙ = μKₙ′(μR)/Kₙ(μR); dXₖ/dΩ via the Riccati form; rigorous tail for complex μ (§1.3). Validation: complex polytest overlaps the exact closed form (≤ 2.6·10⁻³³); vs PDE reference **9·10⁻¹⁴ (R = 4, k = 1, 4, 8)** and **2.3·10⁻¹² (R = 300, M = 24, k = 1)**, radius 8.7·10⁻¹⁶; dX/dΩ vs FD 2–5·10⁻⁹ (FD-limited) |
| Newton / Jacobian with `GAL_DTN_KNZ=arb` | **Consistent.** `test_knz326` ALL PASS. `jcheck.py` passes identically with and without the k ≠ 0 tables (Ω 2.1·10⁻¹³, random 1.6·10⁻¹⁵, residual direction 2.1·10⁻¹⁰ at h = 10⁻⁴). On the k ≠ 0 trace rows alone, J·v vs FD is 3·10⁻¹⁶ (random) and **2.3·10⁻¹⁰ on the Ω-column** (symbol: 9·10⁻⁷, FD-limited); the row is active (\|Jv\| 3.40 → 5.26). The M = 24 re-polish with exact rows at every k converges in 3 Newton steps to 1.2·10⁻¹² (§1.5) |
| (b) certinv2 run | **`b8_orbit.py` (Theorem B, certinv2 engine, Fix(S)-packed k = 0 drag-bordered and k = 1 phase-bordered).** Memory model at 23,14,128,8: k = 0 n = 35 456, interface 9 216, **~5 GB dense + ~6 GB sparse (peak ~15 GB)**; k = 1 n = 71 466 (realified), interface 18 576, **~19 GB dense + ~26 GB sparse check (peak ~45–55 GB)**. Default `--mem-cap 15` would REFUSE k = 1: pass `--mem-cap 55`; run k = 0 and k = 1 as separate processes. Time (scaled from `cert/b8v27/k24.log`, IND): **k = 0 ≈ 1.5–3 h, k = 1 ≈ 6–12 h** on 15 cores. Commands §5 |
| (c) band-edge defect | **Defined + N-norm lemma (PROVED) + script.** r_trunc,k = R(I − P_M)Xₖωₖ; an ω_r jump g on r = R is a pressure jump [p]_m = νRg_m/(im), and ‖ρ_tr,k‖_N ≤ √π·ν·R·S_k/(M + 1), S_k = RΣc_k(m′)\|ω_k,m′\| (§3). **Threshold (k = 0): ‖ρ_tr,0‖_N ≤ ε/(4c_S₂N_A)**, = 8.7·10⁻⁷, i.e. S₀ ≤ 6.8·10⁻⁶ at (ε, c_S₂, N_A) = (0.05, 12, 1.2·10³). Production number OPEN (orbit; command given) |
| (d) N_A | **Two findings.** (1) 309's N_A^h ≈ 2.9·10³ (DTN) is **not the NK-map quantity**: on Fix(S) (where the NK map lives; b8 packing) the coarse checkpoint gives **N_A^h,S = 1.1537·10³**, identical to 309's 0F value — the extra DTN direction was the m = 0 circulation, which Fix(S) excludes at k = 0 (IND, coarse). (2) **na309 cannot run at production size** (`gal_jac.block` allocates ~160 GB at 23,14,128); `na326.py` uses the packed block (dense LU, 10 GB). Loop condition and numeric requirement §4: **N_A ≤ ε/(c_S₂‖ρ_h,0‖_N)**; with N_A ≈ 1.2·10³ (coarse) the edge budget is ‖ρ_h,0‖_N ≤ 3.6·10⁻⁶ |
| Item 2 overall | **REDUCED to pod runs + two owed script-sized items** (defect_dd for k ≠ 0 tables; c_S₂ in arb). No orbit-free analytic piece remains OPEN |

## 1. (a) The k ≠ 0 rows

### 1.1 The symbol remainder, measured (`sym326.py`, M = 128, R = 300, Ω = 0.4392314457) [IND]

Exact band-limited exterior data (e_{m′}, X_k e_{m′}) with X_k from the PDE reference (L = 8, N_r = 80, M_ref = 640; self-spread vs L = 12, N_r = 112 ≤ 2.6·10⁻¹²). rel(m′) = ‖symbol row B_k‖/(R‖X_k e_{m′}‖):

| k | rel, m′ ≤ 96 (flat) | m′ = 124 | 127 | 128 | ‖D_k‖₂/‖X_k‖₂ | ‖D_k‖₂ | oob c_k(m′)/‖P_Mω_r‖ at m′ = 96 / 124 / 128 |
|---|---|---|---|---|---|---|---|
| 0 | 1.37·10⁻⁴ | 3.2·10⁻⁴ | 4.36·10⁻² | 9.88·10⁻² | 6.5·10⁻² | 2.12 | 1.6·10⁻⁵ / 1.6·10⁻² / 0.70 |
| 1 | 1.04·10⁻⁴ | 1.06·10⁻⁴ | 6.8·10⁻⁴ | 1.47·10⁻³ | 9.8·10⁻⁴ | 3.2·10⁻² | 8.6·10⁻⁵ / 1.7·10⁻² / 0.69 |
| 2 | 8.6·10⁻⁵ | 8.7·10⁻⁵ | 3.5·10⁻⁴ | 7.9·10⁻⁴ | 5.2·10⁻⁴ | 1.7·10⁻² | 4.3·10⁻⁶ / 1.1·10⁻² / 0.66 |
| 3 | 7.1·10⁻⁵ | 7.2·10⁻⁵ | 2.3·10⁻⁴ | 5.5·10⁻⁴ | 3.6·10⁻⁴ | 1.2·10⁻² | 5.0·10⁻⁷ / 8.2·10⁻³ / 0.64 |
| 4 | 5.9·10⁻⁵ | 6.0·10⁻⁵ | 1.7·10⁻⁴ | 4.3·10⁻⁴ | 2.8·10⁻⁴ | 9.2·10⁻³ | 8.7·10⁻⁸ / 6.3·10⁻³ / 0.62 |
| 5 | 5.0·10⁻⁵ | 5.0·10⁻⁵ | 1.3·10⁻⁴ | 3.5·10⁻⁴ | 2.3·10⁻⁴ | 7.6·10⁻³ | 1.9·10⁻⁸ / 5.0·10⁻³ / 0.61 |
| 6 | 4.2·10⁻⁵ | 4.2·10⁻⁵ | 1.1·10⁻⁴ | 3.0·10⁻⁴ | 2.0·10⁻⁴ | 6.5·10⁻³ | 4.8·10⁻⁹ / 4.0·10⁻³ / 0.59 |
| 7 | 3.6·10⁻⁵ | 3.6·10⁻⁵ | 8.8·10⁻⁵ | 2.6·10⁻⁴ | 1.7·10⁻⁴ | 5.7·10⁻³ | 1.4·10⁻⁹ / 3.3·10⁻³ / 0.58 |
| 8 | 3.1·10⁻⁵ | 3.1·10⁻⁵ | 7.4·10⁻⁵ | 2.3·10⁻⁴ | 1.6·10⁻⁴ | 5.1·10⁻³ | 4.2·10⁻¹⁰ / 2.7·10⁻³ / 0.56 |

Reading.
- The k = 0 row reproduces 313 §1.4 exactly (an independent check of `ref326_pde`).
- **The k ≠ 0 remainder is a bulk ~10⁻⁴ effect, flat in m′** (not the band edge). It is the truncation of the symbol's asymptotic series in 1/(μR), and it decreases only slowly with k. 309's "2.8·10⁻⁶–2·10⁻⁵ per exterior mode" was normalised by λ‖ω‖ on single exterior modes; per unit *trace* the defect is ~10⁻⁴.
- The out-of-band coupling decays much faster in k (k ≥ 2: ≤ 4·10⁻⁶ at m′ = 96), so r_trunc,k is a k = 0/1 issue.

### 1.2 Why the remainder cannot simply be booked
- With §3's lemma, an in-band row-B defect δ = R·D_kω_k costs ‖ρ‖_N ≤ √π·ν·R·(Σ|δ_m|²/m²)^{1/2} + 2πνR(|δ₁| + |δ₋₁|).
- With ‖δ‖ ≈ 10⁻⁴·R·‖X_kω‖ ≈ 10⁻⁴·300·10‖ω_k‖, that is **≈ 5‖ω_k‖ (m = 1-dominated)**.
- K0-type budget (§4): ‖ρ_h‖_N ≲ 3.6·10⁻⁶. Unless ‖ω_k|_R‖ ≲ 10⁻⁶ for every k, **the symbol rows cannot be certified as transparent at k ≠ 0** with an amplification comparable to N_A. (The k ≠ 0 amplification is the k-diagonal analogue of N_A; it is not computed here. The statement is IND, but the margin is ≥ 10²×.)
- Conclusion: **exact k ≠ 0 rows**, as at k = 0.

### 1.3 Closed form and arb evaluation (`dtnk_326.py`) [PROVED form; CLOSED (arb) per table]
- Harmonic k: (νΔ − ∂ₓ − ikΩ)ω = 0; ω = e^{λx}W gives (Δ − μ²)W = 0 with **μ² = λ² + ikΩ/ν**, Re μ > 0 (= `gal_bc.mu_of`). Decaying exteriors W = Σwₙ Kₙ(μr)e^{inθ}.
- The conjugation is by the *real* e^{±λR cos θ}, so 313's Jacobi–Anger algebra is unchanged: **Xₖ = λC + T₊ diag(Gₙ) T₋**, Gₙ = μKₙ′(w)/Kₙ(w), w = μR. Xₖ,M := P_M Xₖ P_M is exact on band-limited traces (well-posed exterior Dirichlet problem for every k).
- Gₙ is complex and enters linearly, so **Xₖ = λC + X[Re G] + i·X[Im G]**: the 313 machinery (real arb matrices, same precision schedule) runs twice. With `--deriv`, **dXₖ/dΩ = X[Re dG] + i X[Im dG]**, where, from the Bessel ODE in Riccati form (f = Kₙ′/Kₙ):

  dGₙ/dΩ = (ik·Re/(4μ))·(w(1 − fₙ²) + n²/w),  fₙ = Gₙ/μ.

- Ω\* is the **exact double** passed (meta `Omega_hex`).
- Bessel values: K₀(w) and K₁(w) from acb `bessel_k` at boosted precision until rel. accuracy ≥ top + 8 bits; Wronskian I₀K₁ + I₁K₀ = 1/w must overlap 0; forward recurrence K_{n+1} = K_{n−1} + (2n/w)Kₙ (dominant direction); cross-checked against direct values at n = 2 and M.
- **Tail [PROVED].** Let ρₙ = K_{n+1}/Kₙ, so ρₙ = 1/ρ_{n−1} + 2n/w. If |ρ_N| ≥ 1 (checked in arb) and N ≥ |w|, then by induction |ρₙ| ≥ 2n/|w| − 1 ≥ 1 for n > N. Hence |Gₙ| = |μ||1/ρ_{n−1} + ρₙ|/2 ≤ |μ|(1 + n/|w|). With 313's I-ratio bound:

  Σ_{|n|>N} ≤ 2|μ| I_{N−M}² [(1 + N/|w|)x/(1−x) + x/(|w|(1−x)²)],  x = q², q = z/(2(N−M+1)).

  For dG: |dGₙ/dΩ| ≤ (k Re/(4|μ|))(|w|(1 + (1 + n/|w|)²) + n²/|w|), summed in closed form. At R = 300: tail ≤ 10⁻⁴⁷, dtail ≤ 4·10⁻⁴⁴.

| check | result |
|---|---|
| `polytest` 6 4 (complex Gₙ = λ((−1 + 0.3i) + (b + ib′)n²)) | all entries overlap the exact closed form; **\|X_arb − X_exact\| ≤ 2.6·10⁻³³** |
| `test_k326` M = 6, R = 4, k = 1 / 4 / 8 | X vs PDE ref **9.1·10⁻¹⁴ / 9.1·10⁻¹⁴ / 8.1·10⁻¹⁴**; dX/dΩ vs FD 2.1·10⁻⁹ / 3.2·10⁻⁹ / 5.2·10⁻⁹ (FD-limited); radius ≤ 8.7·10⁻¹⁶ |
| `test_k326` **M = 24, R = 300, k = 1** (14 331 bits) | **X vs PDE ref 2.34·10⁻¹²** (= 313's reference floor); dX vs FD 2.65·10⁻⁹; **max rad 8.74·10⁻¹⁶, drad 1.1·10⁻¹⁶** |

### 1.4 Implementation (`GAL_DTN_KNZ=arb`)
- **Ω-dependence.** The true row is exact only at Ω\*. Newton moves Ω, so the declared row is the first-order Taylor expansion **X\* + (Ω − Ω\*)dX\***. It is affine in Ω, so its Ω-column is exactly −R·dX\*·ω and the Jacobian stays consistent.
- **Remainder [IND].** At M = 6, R = 4 the Taylor row has relative defect 1.6·10⁻⁸ at |Ω − Ω\*| = 10⁻³ (k = 1; 5·10⁻⁸ at k = 2), i.e. C₂ ≈ 0.02–0.05·ΔΩ². **Requirement: |Ω_final − Ω\*| ≤ 10⁻⁵** (remainder ≲ 5·10⁻¹² relative). Otherwise rebuild the tables at Ω_final and polish again (1–2 Newton steps). A rigorous remainder needs ∂²X over the Ω-interval (an arb ball in μ through the same builder): owed only if ΔΩ is not ≪ 10⁻⁵.
- k < 0: X₋ₖ = conj Xₖ (T± real, μ(−k) = conj μ(k)), tested.
- **`test_knz326.py` ALL PASS** (k = 1, −1, 2): table vs PDE ref ≤ 1.2·10⁻¹³; row B on exact data at Ω\* ≤ 7.3·10⁻¹⁴; Taylor defect at Ω\* + 10⁻³ ≤ 5.4·10⁻⁸; analytic dRow/dΩ = FD to 5·10⁻¹⁰; dense_blocks = rows; mode change within a process refused.
- **Regression:** `test_bc` 53/53, `test_gal_bc_0F` 24/24, a313 `test_k0arb313` ALL PASS, `test_defect_dd_k0arb` ALL PASS (default `off` paths unchanged).

### 1.5 Jacobian consistency and re-polish at M = 24, R = 300 (12,6,24,2; Ω\* = 0.4791847999) [IND, float]
Tables k = 1, 2 at M = 24, R = 300 (`build_M24_R300_k{1,2}.log`): max rad 8.86·10⁻¹⁶ / 8.88·10⁻¹⁶, drad 1.1·10⁻¹⁶ / 2.3·10⁻¹⁶, 1840 s each on 1 contended proc.

| check | GAL_DTN_K0=arb, KNZ=off | **GAL_DTN_K0=arb, KNZ=arb** |
|---|---|---|
| `jcheck.py` Ω / random / residual dir (h = 10⁻⁴) | 2.13·10⁻¹³ / 1.6·10⁻¹⁵ / 2.07·10⁻¹⁰ | 2.12·10⁻¹³ / 1.6·10⁻¹⁵ / 2.10·10⁻¹⁰ |
| `jtrace326.py` k ≠ 0 trace rows: random (h = 10⁻⁴ / 10⁻⁶) | 2.1·10⁻¹⁶ / 1.0·10⁻¹⁴ | 3.0·10⁻¹⁶ / 2.2·10⁻¹⁴ |
| same, Ω-column | 9.2·10⁻⁷ / 1.7·10⁻⁹ (FD of the symbol's own FD) | **2.3·10⁻¹⁰ / 2.2·10⁻¹⁰** (analytic, affine) |
| \|k ≠ 0 trace rows of R\| at the checkpoint | 3.6·10⁻⁷ | **1.8·10⁻³** (the symbol remainder at M = 24 becomes residual) |

**Re-polish** (`repolish_r300_M24_exact326.log`, banded PC):

| quantity | value |
|---|---|
| \|R\| | 5.49·10⁻³ → 8.5·10⁻⁵ → 7.5·10⁻⁹ → **1.16·10⁻¹²** |
| Ω | 0.4788349872 (k = 0-only re-polish, 313: 0.4788349909, so the k ≠ 0 switch moves Ω by 3.7·10⁻⁹) |
| C_d | 1.548464 (unchanged) |
| meta | `bc_m0=DTN, dtn_k0=arb, dtn_knz=arb, dtn_knz_omega=0.4791847999` |

- This test deliberately left Ω\* at the pre-polish value, so |Ω − Ω\*| = 3.5·10⁻⁴. That demonstrates the Taylor path, but the remainder (~3–6·10⁻⁹ relative, IND) **violates §1.4's 10⁻⁵ rule**. Production must anchor at the k0arb orbit's Ω (§5 step 2), where the expected shift is ~10⁻⁸.
- **Guard** (`guard326.log`): the new checkpoint is accepted under the matching env and refused under `KNZ=off` or Ω\* = 0.48.

### 1.6 Pod cost and what is still owed
- Build cost: the k = 0 table took 1184 s with 2 procs at M = 128; a k ≠ 0 table with `--deriv` is 4 real components → **≈ 10–15 min per k with 14 procs, ≈ 2 h for k = 1..8** (IND). RAM < 1 GB per proc.
- **defect_dd for k ≠ 0 (owed, script-sized, same as 317):** carry X\*, dX\* and their radii in the closure tables, with Ω as the certificate's Ω-ball. Until then defect_dd refuses `GAL_DTN_KNZ=arb`, so the certificate cannot silently evaluate a different row from the one the solver used.

## 2. (b) The certinv2 run

**Script:** `scripts/b8_orbit.py` (90 §3c / 146; certinv2 `border_certify`, Theorem B(-rad)). It works on Fix(S)-packed blocks:
- k = 0: real, M·n, drag border;
- k = 1: complex (M + 1)·n, realified, phase border.

It reports ‖L⁻¹‖_∞, ‖L⁻¹‖₁, the arb-enclosed s_D/γ, the bordered ‖M⁻¹‖, and σ_min lower bounds.

**Inputs:**
- the re-polished npz (meta `dtn_k0 = arb`; `dtn_knz = arb` once §1 is run);
- the same env as the solve (now enforced by `check_meta_convention`);
- the tables in `scripts/gal/_dtncache/`;
- `--dtn` left at auto (symbol at M = 128 < 350 for k ≠ 0 unless `GAL_DTN_KNZ=arb`).

**Memory model at 23,14,128,8** (n = 277 per m, 24 nodes, b8_orbit's own formulas):

| block | n | interface | dense model (6·g² + slabs) | sparse block (nnz est. from k24.log density, p = 14) | peak est. |
|---|---|---|---|---|---|
| k = 0 | 35 456 | 9 216 | 5.3 GB | ~1.3·10⁸ nnz → ~6 GB | **~15 GB** |
| k = 1 | 71 466 (real) | 18 576 | 19.1 GB | ~1.3·10⁸ complex nnz → `post_check` ×4 ≈ 26 GB | **~45–55 GB** |

- **The default `--mem-cap 15` refuses k = 1** (19.1 GB > 15 at the pre-assembly check). Use `--mem-cap 55` and run k = 0 and k = 1 in separate processes.
- `bm` is left full (no Lemma-T truncation) unless the profile shows memory trouble. Run `--profile-only` first (cheap: drop profile + memory model).

**Time (IND).** Scaled by interface³ from `cert/b8v27/k24.log`:
- 16,10,24: k = 0 at 90 s, k = 1 at 467 s, sandbox ~0.04 TF.
- Ratios ×481 and ×436 at 0.3 TF give **k = 0 ≈ 1.5–3 h, k = 1 ≈ 6–12 h**.

**What it closes for item 2:**
- certified ‖J₀⁻¹‖ on Fix(S): the rigorous counterpart of N_A^h,S once the Gram weights are applied, which is owed as a post-processing step;
- the k = 1 block.

The edge-row residuals (r_lift) come from defect_dd (317) on the same npz, not from b8.

## 3. (c) The band-edge defect

**Definition.**
- ω_k, ω_r,k are the orbit trace coefficients at R (|m| ≤ M; k = 0 includes the base).
- The continued exterior field with this band-limited trace has ω_r content above M: **δ_tr,k := R(I − P_M)X_kω_k**. The interior cannot match it, so it is an ω_r jump across r = R in the modes |m| > M (313 §1.5, now for every k).
- ‖δ_tr,k‖₂ ≤ **S_k := R Σ_{m′} c_k(m′)|ω_k,m′|**, with c_k(m′) = ‖(I − P_M)X_ke_{m′}‖ from `sym326` (k = 0 also from 313's `_oob313.npz`).

**Lemma 326-N [PROVED].** Suppose the glued field has continuous (ψ, ψ_r, ω) on r = R and an ω_r jump g (Fourier g_m).
- Its momentum residual is a pressure single layer ρ = [p]n·δ_R with [p]_m = νR g_m/(im) for m ≠ 0. This comes from the tangential momentum balance, where every other term is continuous.
- For φ ∈ Ḣ¹(R²), each Fourier mode satisfies 2·2π|m||φ_m(R)|² ≤ ‖∇φ‖². This is the harmonic extension on both sides.
- Therefore

  ‖ρ‖_N ≤ R√π (Σ_{m≠0}|[p]_m|²/|m|)^{1/2} + |F|,  F = ∮[p]n R dθ.

- For row-B defects δ = Rg: **‖ρ‖_N ≤ √π·ν·R·(Σ_{m≠0}|δ_m|²/m²)^{1/2} + 2πνR(|δ₁| + |δ₋₁|)**.
- For the band edge (|m| > M ≥ 2, so no force part): **‖ρ_tr,k‖_N ≤ √π·ν·R·S_k/(M + 1)**.
- The m = 0 entry (a swirl jump, no pressure) is reported separately. On Fix(S) at k = 0 it is absent.

**Threshold.**
- It must fit one quarter of the K0 edge budget: **‖ρ_tr,0‖_N ≤ ε_K0/(4c_S₂N_A)**, i.e. **S₀ ≤ ε_K0(M + 1)/(4√π ν R c_S₂N_A)**.
- At (ε_K0, c_S₂, N_A) = (0.05, 12, 1.2·10³) and M = 128, R = 300: **‖ρ_tr,0‖_N ≤ 8.7·10⁻⁷, S₀ ≤ 6.8·10⁻⁶** (the script prints both for any given N_A, c_S₂, ε).
- For k ≥ 1 the same form applies with the k-diagonal amplification (OPEN). The c_k are 10²–10⁶× smaller than c₀ at m′ ≤ 96 for k ≥ 2.
- **Practical reading:** S₀/R = Σc₀(m′)|ω₀,m′| ≤ 2.3·10⁻⁸ (M = 128). With c₀(128) = 9.4, c₀(64) = 1.2·10⁻⁶ and c₀(0) = 5·10⁻¹⁰ (313), the test needs **|ω₀,m′| ≲ 2·10⁻⁹ in the last few modes** and ≲ 10⁻² in the bulk (the bulk is never binding). It is a pure resolution test of the k = 0 trace at R = 300.

**Script** `edge326.py ORBIT SIZE SYM326.npz [--k0tab --k0oob --ktab --NA --cS2 --eps --json]`. Per k it prints:
- ‖ω_k‖, the tail fractions beyond m = 96/112/120, and |ω_k,M|;
- the in-band row-B defect against the exact DtN (arb table where present, else the float D_k), with its N-norm and force;
- S_k and ‖ρ_tr,k‖_N;
- the K0-loop PASS/FAIL.

**Plumbing** (`edge326_M24_plumbing.log`): r300.npz at 12,6,24,2. This checkpoint was solved with the symbol k = 0 row and is badly under-resolved, so it is not production.

| k | ‖ω_k‖ | tail beyond m = 18 / 21 | in-band \|δ\| (source) | N + \|F\| | S_k → ‖ρ_tr‖_N |
|---|---|---|---|---|---|
| 0 | 2.1·10⁻⁴ | 0.59 / 0.28 | 7.6·10⁻³ (arb X₀; = the un-repolished symbol row, cf. 313's \|R\| jump) | 8.3·10⁻³ + 2.8·10⁻² | 0.16 → 0.10 |
| 1 | 4.5·10⁻⁷ | 0.35 / 0.24 | 3.8·10⁻⁷ (float D₁) | 8.8·10⁻⁷ + 3.0·10⁻⁶ | 4.1·10⁻⁴ → 2.7·10⁻⁴ |
| 2 | 5.9·10⁻⁹ | 0.66 / 0.42 | 4.1·10⁻¹⁰ | 3.2·10⁻¹⁰ + 1.4·10⁻¹⁰ | 5.5·10⁻⁶ → 3.6·10⁻⁶ |

- The K0 edge loop gives 2.0·10³ against ε = 0.05: **FAIL**, as it must on this checkpoint. Both the band edge (k = 0 trace not decayed, 28 % of ‖ω₀‖ above m = 21 of 24) and the un-repolished k = 0 row fail.
- The script and the definitions work end to end. Production numbers come from §5 step 4.

## 4. (d) N_A and the K0 loop with the exact k = 0 row and Ê on Ω₁

**Loop condition (306 §4, after 309/313/326):**

  **Π_c(k=0) ≤ c_S₂ · N_A · ‖ρ_h,0‖_N ≤ ε_K0**,

  **‖ρ_h,0‖_N ≤ ‖r_int‖_N + ‖r_lift‖_N + ‖r_tab,0‖_N + ‖r_tr,0‖_N + |F_h|Φ_F**.

Deleted from ρ_h,0:
- r_0F: DTN, Lemma 309-1;
- r_Ê: Lemma 313-E, Ê on Ω₁, EXACT 0;
- the k = 0 symbol defect: 313 exact row.

What is left:
- **r_tab,0** (arb table radius). By Lemma 326-N, ≤ √πνR·R‖Xrad‖₂‖ω₀‖ + force ≤ **~5·10⁻⁹‖ω₀|_R‖**, which is negligible.
- **r_lift**: the converged-orbit residual on the edge rows, from defect_dd (317). It is O(Newton floor 10⁻¹⁰)·√πνR ≈ 10⁻⁹.
- **r_int**: the interior Galerkin defect (Z₁^c), from the certinv2/Z₁^c run as before.
- **r_tr,0**: §3, orbit.
- k ≠ 0 rows do not enter Π_c(k = 0). They enter the k-diagonal T2 slots, which is why §1 makes them exact too.

**Finding 1: N_A must be taken on Fix(S).** `na326.py` on the same coarse checkpoint as 309 (r300.npz, 12,6,24,2, DTN):

| quantity | value |
|---|---|
| na309, full coordinates, DTN | 2.932·10³ (next 1.154·10³) |
| na309, full coordinates, 0F | 1.154·10³ |
| **na326, Fix(S), DTN** | **1.153719·10³** (next 4.15·10², 3.37·10², 2.69·10²) |

- On Fix(S) the top singular vector is spread over m = 1 (0.22), m = 2 (0.19), and m = 3–6.
- The DTN-only top direction of 309 is the m = 0 circulation. It lies **outside Fix(S)** (the k = 0 Fix(S) packing has no m = 0 column), so it is not in the NK map's space.
- So **N_A is unaffected by the DTN switch** on the space that matters. 309's "plausibly circulation" is confirmed indirectly: the Fix(S) value equals 0F's to 7 digits. IND, coarse checkpoint.

**Finding 2: na309 cannot run at production size.**
- `gal_jac.block(core, c, Ω, 0, 0)` allocates (2bm + 1)(2M + 1)n² complex, i.e. ≈ 160 GB at 23,14,128. That is b8_block's own warning: 122 GB at 16,14,160.
- 309 §4.2's "minutes to ~1 h" is therefore wrong.
- `na326.py` uses `b8_block.packed_block` (bit-checked against gal_jac.block in its selftest), a dense real LU (35 456², **10 GB**, O(10¹³) flops, minutes), and ARPACK on LU solves.
- It reads `bc_m0/dtn_k0/dtn_knz` from the checkpoint meta and refuses an env mismatch.

**Numeric requirement.**
- **N_A ≤ ε_K0 / (c_S₂ · ‖ρ_h,0‖_N)**.
- Equivalently, with the coarse N_A^h,S ≈ 1.2·10³ and c_S₂ ≈ 12, the whole edge-plus-interior budget is **‖ρ_h,0‖_N ≤ 3.6·10⁻⁶ at ε_K0 = 0.05** (7·10⁻⁷ at ε_K0 = 0.01).
- The arb-certain pieces (r_tab,0, r_lift) are ≲ 10⁻⁸·max(1, ‖ω₀‖), so the requirement falls on r_int (Z₁^c) and r_tr,0 (resolution).
- **c_S₂ (IND):** 306's formula with S₂ = [20, 30], a quintic cut (|χ′| ≤ 0.1875, |Δχ| ≤ 0.067) and sup|Ū| ≤ 1.2 gives 0.012 + 6.45 + 5.33 + (ψ-term) ≈ **12**. 112's conformal Poincaré (pressure term (1.5/ℓ)P_ℓ ≈ 0.48 instead of P₂‖∇χ‖ = 5.3) would give ≈ 7. The arb value is owed (script-sized; only orbit input is sup_{S₂}|Ū|).
- **Production N_A^h,S: run `na326.py` on the re-polished npz (§5).** The rigorous N_A additionally needs the b8 enclosure of the packed J₀⁻¹ (§2) with the Gram weights. That is a post-processing of the certinv2 T-vectors, owed.

## 5. Pod sequence (15 cores / 66 GB; one heavy job at a time)

All from `/workspace/cyl/prod/final_proof/scripts` after `tar xzf core72.tgz -C /workspace`.

```
# 0) regression (2 min)
cd gal && python3 tests/test_bc.py && cd ../a326 && python3 test_knz326.py && cd ..
# 1) 313 step 1 if not yet done: re-polish with the exact k=0 row  ->  R300_orbit_23_14_128_8_k0arb.npz  (313 §4)
# 2) k != 0 tables at Omega* = the k0arb orbit's Omega (exact double), k = 1..8  (~2 h)
OS=$(python3 -c "import numpy as np,json;print(float(np.load('/workspace/R300_orbit_23_14_128_8_k0arb.npz')['x'][-1]).hex())")
for k in 1 2 3 4 5 6 7 8; do python3 a326/dtnk_326.py build 128 300 $k $OS 65 --deriv --procs=14 \
  > /workspace/dtnk326_k$k.log 2>&1; done      # writes gal/_dtncache/dtnKarb_v1_M128_R300.0_Re65.0_k${k}_Om${OS}.npz
# 3) re-polish with exact rows at every k
cd gal && export GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_DTN_K0=arb GAL_DTN_KNZ=arb GAL_DTN_KNZ_OMEGA=$OS OMP_NUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 GAL_THREADS=1 GAL_PC_PROCS=9 GAL_ETA_MAX=1e-2 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_PC_CAP_GB=55 && \
python3 -u gal_newton.py --seed /workspace/R300_orbit_23_14_128_8_k0arb.npz --size 23,14,128,8 \
  --out /workspace/R300_orbit_23_14_128_8_exact.npz --maxit 12 > /workspace/R300_exact_newton.log 2>&1
python3 jcheck.py /workspace/R300_orbit_23_14_128_8_exact.npz 23,14,128,8 > /workspace/jcheck_exact.log 2>&1   # optional, slow
#    check |Omega_final - Omega*| <= 1e-5 (else rebuild step 2 at Omega_final and repeat step 3)
# 4) (c) band edge + in-band defects   (sym326 tables first, ~1.5 h serial; or reuse a326/sym326_M128_R300.npz if Omega within 1e-3)
cd ../a326 && OMP_NUM_THREADS=14 python3 sym326.py 128 300 $(python3 -c "print(float.fromhex('$OS'))") 0,1,2,3,4,5,6,7,8 8 80 640 \
  --out=sym326_M128_R300.npz > /workspace/sym326.log 2>&1
GAL_R=300 GAL_RE=65 python3 edge326.py /workspace/R300_orbit_23_14_128_8_exact.npz 23,14,128,8 sym326_M128_R300.npz \
  --k0tab=../gal/_dtncache/dtnK0arb_v1_M128_R300.0_Re65.0.npz --k0oob=../a313/dtnK0arb_v1_M128_R300.0_Re65.0_oob313.npz \
  --ktab=../gal/_dtncache --json=/workspace/edge326.json > /workspace/edge326.log 2>&1
# 5) (d) N_A on Fix(S)  (10 GB, ~10-30 min)
OMP_NUM_THREADS=14 python3 na326.py /workspace/R300_orbit_23_14_128_8_exact.npz --k 4 > /workspace/na326.log 2>&1
# 6) (b) certinv2 / Theorem B  (profile first; then k=0 ~1.5-3 h, k=1 ~6-12 h, separate processes)
cd .. && python3 b8_orbit.py /workspace/R300_orbit_23_14_128_8_exact.npz --profile-only > /workspace/b8_profile.log 2>&1
OMP_NUM_THREADS=5 python3 b8_orbit.py /workspace/R300_orbit_23_14_128_8_exact.npz --ks 0 --workers 3 --blas 5 --mem-cap 55 \
  --no-svd --cache /workspace/b8cache --store /workspace/b8store0 --out /workspace/b8_k0.json > /workspace/b8_k0.log 2>&1
OMP_NUM_THREADS=5 python3 b8_orbit.py /workspace/R300_orbit_23_14_128_8_exact.npz --ks 1 --workers 3 --blas 5 --mem-cap 55 \
  --no-svd --store /workspace/b8store1 --out /workspace/b8_k1.json > /workspace/b8_k1.log 2>&1
```
The env from step 3 (`GAL_DTN_K0=arb GAL_DTN_KNZ=arb GAL_DTN_KNZ_OMEGA=$OS GAL_BC_M0=DTN GAL_R=300 GAL_RE=65`) must be exported for steps 4–6; b8_orbit and gal_checks now refuse a mismatch. **Do not run defect_dd with `GAL_DTN_KNZ=arb`** (it refuses; §1.6). For defect_dd on step 1's k0arb orbit, use 317's command.

## 6. Self-referee
- **S1.** §1.1–1.2 are float/IND. The *decision* (exact rows at k ≠ 0) rests on a 10²× margin. The arb version of D_k is immediate once the production tables exist (`edge326 --ktab` uses them).
- **S2.** The Taylor-in-Ω row is exact at Ω\* only. The remainder is IND (C₂ measured at small M), so production must satisfy |Ω_final − Ω\*| ≤ 10⁻⁵ or re-anchor. A certified ∂²X ball is owed only if this fails.
- **S3.** Lemma 326-N assumes the glued field has continuous ψ, ψ_r, ω at R. For the band-edge part, the exterior ψ also has |m| > M content, which gives a velocity jump. It is smaller by ~1/m² relative to the ω_r part (Biot–Savart of the same ω content), but it is **not bounded here**. Owed: one line with the m-th mode Green's function.
- **S4.** Finding 1 (N_A on Fix(S)) is on a coarse, under-resolved checkpoint with no recorded convention. That the packed restriction is the NK space is b8's convention (90 §3c). If the final theorem is posed without the S-symmetry, the m = 0 circulation direction (2.9·10³) is back.
- **S5.** The memory and time numbers in §2 are model-based or extrapolated (IND). `--profile-only` gives the drop profile and pre-assembly memory without the solve.
- **S6.** c_S₂ ≈ 12 is IND. ε_K0 = 0.05 is a planning choice, not a ledger number.
- **Reproduce** (from `scripts/a326/`):
  - `python3 sym326.py 128 300 0.4392314457 0,1,...,8 8 80 640`
  - `python3 dtnk_326.py polytest 6 4`
  - `python3 test_k326.py 24 300 1 0.4392314457 8 80 256`
  - `python3 test_knz326.py`
  - `GAL_BC_M0=DTN python3 na326.py /tmp/claude-0/sd/r300.npz`

## Referee (v74, 2026-10-01) — ACCEPTED_WITH_NOTES
**Spot-checked logs:**
- `sym326_M128.log`: k = 1 rel 1.04e-4, edge 1.47e-3.
- `test_knz326.log`: ALL PASS.
- `jcheck326.log`: ≤ 1.7e-11 at h = 1e-8.
- re-polish: |R| 1.16e-12 in 3 Newton steps.
- `na326`: N_A^h,S = 1.1537e3.
- `guard326`: the convention mismatch is refused.

All match the doc.

**Notes:**
- N_A on Fix(S) is coarse (M = 24 checkpoint), so IND.
- The 8.7e-7 edge threshold uses c_S₂ = 12, which is not in arb (owed). The production edge, N_A and certinv2 numbers are pod runs.
- defect_dd still refuses KNZ=arb (owed).
- The re-polish Ω = 0.4788 is the M = 24 stand-in, not 0.43923. Tables must be built at the production Ω*.

Item 2 is REDUCED, as claimed.
