# 325 — Per-mode Biot–Savart coupling for the 319 street model (piece 5/5)

Inputs: 319 (`scripts/a312/319_STREET_FOLD.md`, `scripts/a319/street319.py`), 312, 305 §1.3.
Everything here is numpy float, so every number is **IND**. The quadratic η-closure is still **MODEL** (319 §1.1, unchanged).

Files in `scripts/a325/`:
- `street325.py`: street319 with the true per-mode BS block. `MODEBLIND=1` restores 319 exactly.
- `run325.sh` and `run325b.sh`: the batch. Its logs and JSON are `f325_*`.
- `summary325.py` → `summary325.log`.
- `bsdiag325.py` → `bsdiag325.log`: the block norms.
- `arbcheck325.py` → `arbcheck325.log`: the arb checks.

## 0. Verdict
| item | result |
|---|---|
| Per-mode BS derived and implemented | **Done.** The BS block is now an n_η × n_η block matrix N_k^{(m,a)} per harmonic, with exact Hermite η-factors (§1) |
| Hypothesis "the mode-blind BS causes the fold drift" | **REFUTED.** The fold moves by at most +0.008. n_η 1/2/3/4/5/6/8 (n 48): A₁* = 0.295 / 0.231 / 0.221 / 0.208 / 0.193 / 0.175 / 0.154. With 319's closure: 0.295 / – / 0.220 / 0.200 / – / 0.172 / – |
| Fold converges above 0.2228? | **No.** It is still falling at n_η = 8, with no plateau. The null vector still sits on the top retained mode of k = ±1 ((1,14) at n_η 8) |
| n-stability | n 48 vs 64: 0.231/0.232 (n_η 2), 0.221/0.222 (3), 0.208/0.215 (4), 0.175/0.173 (6) |
| ‖J⁻¹‖ at A₁ = 0.2228 (K_c 4) | n_η 1: **1100 / 1013** (n 48/64). n_η 2: **1.21e4 / 1.08e4**. n_η ≥ 3: **no solution**, because the branch folds first (A₁* 0.2211 / 0.2220 at n 48/64) |
| Consequence | The true amplitude 0.2228 is **not** a regular solution of the η-resolved model. The defect is in the quadratic η-closure (T_{m;ab}), not in BS |

The ‖J⁻¹‖ = 2886 quoted in the task is a different configuration (K_c 8 / 319 settings). Here K_c = 4, and the n_η = 1 value is 1.0–1.1e3.

## 1. The coupling
- **Basis.** The η-modes are the orthonormal Hermite functions ψ_m of the Oseen profile e^{−η²/4}. The unitary transverse Fourier transform satisfies 𝓕[ψ_m] = (−i)^m ψ_m. arb quadrature confirms this for m ≤ 8 to 7e-34.
- **Source factor.** In the model's per-ξ BS representation (305 §1.3), a mode-a source carries
  P_a(x′, ξ) = P_base(x′, ξ) · (−i)^{a−c} h_a(z)/h_c(z),
  with z = √(2νx′) ξ, h_m = H_m/√(2^m m!), and c the base mode of the class (0 for odd k, 1 for even k). For c = 1 the factor q√b is already h₁ up to a constant, so the base case is exact.
- **Test factor.** A mode-m row is tested with
  Q_m = Q_base · i^{m−c} h_m(z_r)/h_c(z_r),
  with z_r = √(νx) ξ. Q_base ∝ e^{−z_r²/2}, so this is the Hermite test at the width of the test itself.
- **Local subtraction.** The local term is ℓ^{(m,a)}, with the source factor evaluated at the row x.
- **Normalisation.** C_k = ‖M_k‖/|ℓ^{(c,c)}|, a single physical constant per k. With n_η = 1 the block is street319/312 exactly. The MODEBLIND regression reproduces the 319 log line for line.
- **Coefficient check.** The polynomial factors h_a/h_c (odd case divided analytically by h₁) agree with an arb recurrence to 1.5e-13 rel. (m ≤ 15).
- **What the block looks like.** The block norms are in `bsdiag325.log` (n 48, n_η 4).
  - The diagonal ‖N^{(m,m)}‖ decays with m. For k = 1: 0.052, 0.036, 0.023, 0.008 for m = 0, 2, 4, 6. This confirms that higher modes induce less velocity.
  - The off-diagonal blocks are comparable in size, 0.01–0.03.
  - All of these are O(1e-2) with the same sign structure at every n_η. Empirically (§2), changing the BS closure moves the fold by less than 0.01, so the fold is set elsewhere.

A first test-width choice, z_r = √(2νx)ξ, was inconsistent with the e^{−z_r²/2} width of Q_base. It gave diagonal norms growing with m and was discarded before the batch.

## 2. Table (K_c 4, trace amplitudes, c_N 0.146, κ₀ 0.01511)
See `summary325.log`. Fold = λ at the last converged step × 0.4975.

| n | n_η | A₁* | smin at fold | top null block |
|---|---|---|---|---|
| 48 | 1 | 0.2950 | 2.0e-4 | (±1,0) |
| 48 | 2 | 0.2313 | 6.7e-6 | (−1,2) |
| 48 | 3 | 0.2211 | 9.1e-6 | (±1,4) |
| 48 | 4 | 0.2078 | 4.5e-5 | (1,6) |
| 48 | 5 | 0.1931 | 5.4e-5 | (1,8) |
| 48 | 6 | 0.1750 | 9.5e-5 | (−1,10) |
| 48 | 8 | 0.1538 | 8.8e-5 | (1,14) |
| 64 | 1 | 0.2598 | 7.7e-5 | (±1,0) |
| 64 | 2 | 0.2324 | 4.0e-5 | (−1,2) |
| 64 | 3 | 0.2220 | 1.1e-5 | (±1,4) |
| 64 | 4 | 0.2145 | 5.7e-5 | (1,6) |
| 64 | 6 | 0.1727 | 3.1e-5 | (−1,10) |

## 3. Reading / next
- **Where the drift comes from.** The downward drift in n_η survives the exact per-mode BS. So it is driven by the η-closure of the quadratic term. The ratios T_{m;ab}/T_{m₀;a₀b₀} grow roughly like √m against the weak OU damping (m − m₀)/(2x). The BS operator does not drive it.
- **What the model cannot decide.** The profile-projected Hermite-Galerkin of the transport, under the 319 normalisation, is not a convergent closure. The model therefore cannot decide regularity at 0.2228.
- **What is needed.** Replace the β·T-ratio closure with the true η-resolved transport: either the Hermite–FD 242 march as the diagonal (283 §2.4 item 11), or the true triple products with physical, un-renormalised coefficients. Then repeat this test.
- **Status.** A1 remains BLOCKED. The piece-5 question has the answer "fold does **not** converge above 0.2228 in this model".

## Referee (v74, 2026-10-01) — ACCEPTED_WITH_NOTES (the "fold is real" reading is REJECTED; it is an artefact of the closure/truncation)
**Accepted:**
- The per-mode BS derivation and the MODEBLIND regression.
- The finding that BS is not the driver (Δ ≤ 0.008).

**Not accepted:** that the falling A₁*(n_η) says anything about the flow. The evidence points to a truncation artefact:
1. **Null vector on the top retained mode at every n_η** ((±1,0) → (±1,2) → … → (1,14)). A genuine fold has a null vector that converges in n_η. A null vector that tracks the truncation edge is the textbook signature of a Galerkin closure with no sink at the cutoff.
2. **The mechanism is visible in the doc itself.** The β·T_{m;ab}/T_{m₀;a₀b₀} ratios grow like √m. The only top-mode damping is the OU (m−m₀)/(2x) ≈ m/2000 at x ~ 10³, which is comparable to or smaller than γ₁. Energy is pumped up the ladder into a weakly damped top mode, so every extra mode lowers the fold. The renormalisation by T_{m₀;a₀b₀} (calibrated so that n_η = 1 reproduces 312) is not a physical coefficient for m > m₀. It imports the n_η = 1 calibration constant into every triple.
3. **The base is not n-converged.** At n_η = 1, A₁* is 0.295 (n 48) against 0.260 (n 64), a 12 % shift. The n_η = 1 fold location is therefore itself unresolved, and 312's referee note (n = 96) is still owed.
4. Hermite truncation and normalisation are covered by (1) and (2). The exact-BS test factor (z_r width fix) was the only normalisation choice checked.

**Where the model is wrong:** the transport closure, i.e. the renormalised T-ratio β^{m;ab}, with no top-mode sink. BS and the Hermite basis are not to blame. The equations as truncated are not a consistent approximation of the true η-transport.

**Owed, all cheap:**
- (a) Rerun n_η = 3, 4 with physical, un-renormalised triple products (β^{m;ab} from the 242 profile directly).
- (b) Rerun with the top mode given its exact OU rate plus a closure sink (e.g. drop T_{top;ab}, or cap the ratio at 1). If A₁* jumps above 0.2228 or stops drifting, the artefact is confirmed.
- (c) n = 96 at n_η = 1, 2.
- (d) The 283 §2.4 item 11 Hermite–FD 242 march as the diagonal, as the definitive replacement.

A1 stays BLOCKED, but on the **model**, not on the flow.
