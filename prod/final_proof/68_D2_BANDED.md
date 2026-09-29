# 68 — D2 / BLOCKER A3: harmonic-coupling decay, banded and windowed coupled inverses

**Date:** 2026-09-28. Sandbox only: 2 shared cores, load 8–10 from other agents, 1 BLAS thread.
**Operator:** the rdeal-patched core. `/root/cyl/prod/spec_*.py` and `omann.py` were copied to a scratch dir and `scripts/rdeal_patch.py` was applied (asserted). The state, X-proxy and bordered Jacobian are those of 57 (`d2z_test.py`).
- "syn" = the 36 §0 synthetic state, r₁ = 0.044, with harmonic decay DEC per step (default 0.45; the orbit's measured rate is ≈ 0.5, 05).
- "raw" = the prolonged N24 K2 orbit.

**Change from 57:** the 3 border scalars are attached to harmonic 1 (`BORDER_K=1`), because J₁₁ without the phase border is singular. The reference ‖J⁻¹‖_X reproduces 57 exactly (N10 K5 syn: 1.1213e6).

**Files (new):**
- `scripts/d2b_test.py`: modes `dec` (coupling decay), `band` (banded P_b), `win` (certified-shape window majorant).
- `scripts/d2b_perron.py`: hybrid splitting, with ρ(E), Perron ρ(|E|) and ‖E‖₂.
- `scripts/d2b_l2.py`: the per-harmonic ℓ² picture against k.
- `scripts/d2b_bandinv.py`: banded approximate inverse, both the "ideal" truncation and "local" windows.
- Logs are in `scripts/d2b_logs/`.

**Not edited:** 02_LEAF_LEDGER.md, `/root/cyl/prod/*`, and every other proof doc.

## 0. Verdict

**A3 is NOT closed.** All three suggested routes were measured.

| idea | result | status |
|---|---|---|
| (c) K×K block-norm majorant, diagonal blocks = EXACT coupled-window inverses (certified-shape) | ρ(M) = 1.6e3 – 2.2e4 for every window layout tried: k_c ∈ {0…4} at K5, and k_c ∈ {4, 8, 12} with w ∈ {1, 4} at K16. Making the diagonal blocks exact does not help. The obstruction is ‖J_kk⁻¹‖_X·‖J_{k,k±j}‖_X ≈ 1e5 × 1e2–1e3 | **DEAD** |
| (c′) is any diagonally weighted norm possible? Perron ρ(\|E\|), hybrid k ≤ k_c exact, per-harmonic above (N10 K8) | k_c = 2/4/6/7 → Perron 7.9 / 4.6 / 2.1 / 1.06. The true ρ(E) is only 0.39–0.02, so E is non-normal. ‖E‖₂ = 1.9e3 / 3.5e2 / 60 / 11 | **DEAD** (no diagonal weighting reaches < 1 unless essentially everything is coupled) |
| (a) coupling decay vs \|k−q\| | ‖J_kq‖_X falls geometrically at the x̄ rate: 2e3 → 25 → 8 → 2.5 → 0.75 → 0.23 → 0.065 → 0.018 for odd \|k−q\| = 1…15, K16 (the even distances run 2.4e3 → 0.11). The exact inverse's blocks ‖(J⁻¹)_kq‖ are **flat for \|k−q\| ≤ 4 (1.1–4.4e5)** and then fall ≈ 0.45–0.5 per harmonic (d = 8: 7.4e3, 12: 2.9e2, 16: 6.5) | MEASURED |
| (a) banded approximate inverse A = Ŷ_B (blocks \|k−q\| ≤ B kept) | **Z₀(B) ≈ Z₀(2)·ρ_x̄^{B−2}**, with Z₀(2) ≈ 3e4–3e5 ∝ cond. The rate tracks the orbit's decay: DEC 0.30 / 0.45 / 0.60 give per-harmonic factors ≈ 0.32 / 0.45–0.50 / 0.60. **Z₀ < 1 needs B ≈ 16–17 already in the sandbox.** Local windows of half-width B + 2…4 reproduce the ideal truncation (8.375e3 vs 8.369e3) | **WORKS in shape; cost linear in K but with W ≈ 2B+5 ≈ 55–75 harmonics at pod conditioning** |
| (b) nested/recursive Schur over harmonic bands | Memory can be streamed, but the flops stay ∝ n²b with n, b ∝ K_c, i.e. **∝ K_c³**. It does not change the order | not a cost fix |
| Is the coupling above K_c = 25 perturbative? (referee of 57, item 5) | **No evidence that it is.** In ℓ² and in X, ‖J_kk⁻¹J_{k,k−1}‖ ≈ 4–9 and ‖J_kk⁻¹J_{k,k−2}‖ ≈ 2–9 at every k = 6…16. 1/σ_min(J_kk) is flat (1.5–2.5e3) in k: no 1/(kΩ) onset up to kΩ ≈ 6.7. That is consistent with 59: the perturbative regime starts only at kΩ ≳ c* = G + C_U√(G_s/ν), i.e. **at K_E itself** | INDICATIVE (sandbox K ≤ 16) |

**Consequence.** Every harmonic 0 ≤ k < K_E must sit inside a *coupled* certified inverse. The cheapest measured shape is route (a): a banded approximate inverse assembled from overlapping coupled windows. Its pod cost at K ≈ 25–340 is **≈ 1e3 pod-h at K = 25 (no gain, W > K) up to ≈ 0.4–1.5e5 pod-h at K_E ≈ 290–340 (pod window W ≈ 57–71)** (§4). The dense coupled route (57) is **1e3 → 2.5e6 pod-h** over the same range. Neither fits an affordable budget above K ≈ 60.

**The only ways out (not solved here):**
- lower K_E analytically: split the per-harmonic mean-flow Oseen part from the oscillatory coupling in the GP-E energy estimate (§5);
- or a norm in which the ψ/wall amplification ‖J_kk⁻¹‖ ~ 1e5 is not charged to the coupling. 48 found ≤ 2.2× for field weights, which is not enough.

## 1. Coupling decay (`d2b_test.py … dec`, N10 K5 and K16 syn)

X-block norms are w_k/w_q·max_i W_i Σ_j |B_ij|/W_j, exact for sup→sup.

| \|k−q\| | 1 | 2 | 3 | 4 | 6 | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|
| max ‖J_kq‖_X | 2.0e3 | 2.4e3 | 25 | 4.5e2 | 87 | 17 | 3.1 | 0.57 | 0.11 | 1.2e-3 |
| max ‖J_kk⁻¹J_kq‖_X (BJ one-step) | 2.6e4 | 2.2e5 | 3.1e4 | 9.5e4 | 2.7e4 | 6.8e3 | 1.6e3 | 3.8e2 | 88 | 0.13 |
| max ‖(J⁻¹)_kq‖_X | 1.1e5 | 4.4e5 | 1.1e5 | 1.2e5 | 3.3e4 | 7.4e3 | 1.5e3 | 2.9e2 | 64 | 6.5 |

- **‖J_kk⁻¹‖_X = 0.5–9e5 at every k ≤ 16, with no decay in k.** ‖J_kk‖_X ≈ 9e3 is flat too. The one-step coupling is therefore ~1e4 × x̄_{|k−q|}, and it falls below 1 only at |k−q| ≈ 16.
- Parity: odd distances are ~100× weaker than even ones, because the synthetic state copies the k = 1/2 shapes. This does not survive on a real orbit.
- **ℓ² view** (`d2b_l2.py`, K16): at k = 6…16, ‖J_{k,k−d}‖₂ = 3–5 (d = 1, 2), 0.65 (d = 4) and 0.03 (d = 8). The ratio ‖J_kk⁻¹J_{k,k−d}‖₂ / ‖J_{k,k−d}‖₂ is ≈ 1–2.7 (1/σ_min ≈ 1.5–2.5e3, flat in k). So the sup/W weight is not the only cause. **The per-harmonic operator is not yet dominated by ikΩ at k ≤ 16.**

## 2. Windowed block majorant (idea (c)) — certified shape

The construction:
- windows W₀ = {0…k_c} ∪ border, W_i = the next w harmonics;
- Y_I = float inv(P_I), T_I = |I − Y_I P_I| + 2γ|Y_I||P_I|, δ_I = ‖T_I‖_X ≤ 2.5e-5;
- M_IJ = (‖fl(Y_I J_IJ)‖ + γ‖|Y_I||J_IJ|‖)/(1−δ_I) ≥ ‖P_I⁻¹J_IJ‖;
- a bound would be ‖J⁻¹‖_X ≤ max_J Σ_I[(I−M)⁻¹]_IJ p_J **if ρ(M) < 1**.

| grid | k_c, w | windows | ρ(M) | max M_IJ |
|---|---|---|---|---|
| N10 K5 | 0…4, w = 1…3 (11 layouts) | 2–6 | 1.08e4 – 1.58e4 | 3.2e4 – 1.2e5 |
| N10 K16 | 4, w = 1 / 4 | 13 / 4 | 2.0e4 / 2.2e4 | 9.5e4 / 1.3e5 |
| N10 K16 | 8, w = 1 / 4 | 9 / 3 | 3.8e3 / 4.0e3 | 6.8e3 / 8.9e3 |
| N10 K16 | 12, w = 1 / 4 | 5 / 2 | 2.5e3 / 1.6e3 | 1.2e3 / 2.2e3 |

- The largest entries sit in the columns of the low core window: the high rows are driven by x̄₁,₂ acting on the k ≤ 3 content.
- The high-window row sums are still 1.5e3–4e3 at k_c = 12.
- **The non-normality that killed the K×K majorant for BJ/DEF (48) is unchanged with exact coupled diagonal blocks.**

## 3. Banded approximate inverse (idea (a)) — the one route that works in shape

A := Ŷ_B = J⁻¹ with harmonic blocks |k−q| > B zeroed ("ideal"), or row-block k taken from the exact inverse of the window {|q−k| ≤ B_w} and then truncated ("local"). Z₀ = ‖I − ŶJ‖_X is float; the certinv rounding term is ~1e-5 (57 route r).

| case | B = 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|---|---|---|
| N10 K16 syn 0.45 | 1.5e5 | 4.6e4 | 1.1e4 | 2.4e3 | 3.8e2 | 79 | 15 | full (1e-5) |
| N10 K12 syn 0.30 | 3.5e4 | 8.8e3 | 1.1e3 | 1.1e2 | 6.0 | full | | |
| N10 K12 syn 0.45 | | | 8.4e3 | 1.6e3 | | full | | |
| N10 K12 syn 0.60 | 3.3e5 | 1.4e5 | 5.4e4 | 1.5e4 | 1.3e3 | full | | |
| N16 K8 syn 0.45 | 2.4e5 | 7.0e4 | 2.3e4 | full (9e-5) | | | | |

- **Local windows** (N10 K12, 0.45), B = 6: B_w = 6 / 8 / 10 give 8.97e3 / 8.375e3 / 8.369e3 (ideal 8.369e3). B = 8, B_w = 8 gives 1.70e3 (ideal 1.58e3). So **a margin of 2–4 harmonics suffices.**
- **Rate law:** Z₀(B) ≈ Z₀(2)·ρ^{B−2}, with ρ ≈ DEC per harmonic. Z₀(2) grows with the conditioning (N10: 1.5e5; N16: 2.4e5; ‖J⁻¹‖_X 1.2e6 → 1.2e7).
- Required half-bandwidth for Z₀ ≤ 0.1: **B ≈ 2 + log(10·Z₀(2))/log(1/ρ)**.
  - Sandbox: B ≈ 17–19.
  - Pod, with cond ×1e2–1e3 over N16 and ρ = 0.5 (05; K_x̄ = 25 caps the coupling range, but not the inverse's decay): **B ≈ 25–32, window W = 2(B+3)+1 ≈ 57–71 harmonics.**
- Once Z₀ < 1, ‖J⁻¹‖_X ≤ ‖Ŷ‖_X/(1−Z₀) is tight: ratio 1.0000–1.0001 at the B where the truncation reaches Z₀ ~ 1e-4.

Because W > K_c = 25, the banded scheme **saves nothing on the 57 core itself**. It only helps for K ≫ W.

## 4. Pod cost at K ≈ 25–340 (model; all INDICATIVE)

**Anchor.** Referee of 57: the coupled structured certificate at K_c = 25, n_k = 9e4 is C₂₅ ≈ 0.7–1.4e3 pod-h, and one G̃ row block is 73 GB. By 56's model, flops ∝ n²b with n = K n_k and b = K s, so the full coupled cost ∝ K³ and the G̃ row block ∝ K².

**Banded windows.** K/c row groups, each certifying c·n_k rows against a window of W·n_k unknowns with b = W·s. That costs ∝ K·W²·n_k²·s at the optimum c ≈ 1–5, plus K/c window factorisations ∝ W³.

| K | full coupled (57 route) | banded, W = 41 (sandbox B) | banded, W = 57–71 (pod B) | G̃ row block (full / window) |
|---|---|---|---|---|
| 25 | 0.7–1.4e3 | = full | = full | 73 GB / — |
| 60 | 1.0–1.9e4 | 0.45–0.9e4 | = full | 420 GB / 200 GB |
| 125 | 0.9–1.8e5 | 0.9–1.9e4 | 1.8–5.6e4 | 1.8 TB / 0.4–0.6 TB |
| 290–340 | 1.1–3.5e6 | 2.2–5.2e4 | 0.4–1.5e5 | 10–13 TB / 0.4–0.6 TB |

- Memory: every row requires chunking G̃ by columns and keeping S̃ out of core (referee of 57, item 4). Neither is implemented. A window at W ≥ 41 is already ≥ 2.7× the K_c = 25 core that does not fit 60 GB.
- Sandbox wall time for a dense inverse on the shared 2-core box: 0.2 s (n = 1345), 6–26 s (3985), 43 s (N16 K8, 4103).

## 5. What would actually close A3 (not done; pointers)

1. **Lower K_E instead of raising K_c.**
   - 59's c* = G + C_U√(G_s/ν) charges the *full* flow U to the coercivity.
   - Idea: invert the per-harmonic mean-flow operator L_k(Ū) exactly and numerically. That is linear in K, using 56 per harmonic. Then charge only the oscillatory coupling (C_osc ≈ 0.25–0.5, G_osc ≈ G/2) to an energy-norm Neumann series.
   - This needs a certified *energy-norm* bound on L_k(Ū)⁻¹. The sandbox 1/σ_min flat at 1.5–2.5e3 says the coefficient-ℓ² version is far from small. **Untested in an energy norm. It is the next measurement.**
2. **Accept a coupled core up to K ≈ 60 and prove K_E ≤ 60.** That requires G ≲ 3 at q ≤ ¾ (59 table), which 60 (G_W ≈ 10–12) says is not the case.
3. **Transfer to a Floquet/time-domain formulation.** Certify the monodromy (time stepping) instead of the harmonic Jacobian. Coupling is then local in time, and the cost scales with time steps × n_k², not K³. This is a different architecture; see 34/35.

## 6. Status table

| item | status |
|---|---|
| X-block coupling decay ‖J_kq‖ vs \|k−q\| | MEASURED: geometric at the x̄ rate |
| decay of ‖(J⁻¹)_kq‖ | MEASURED: flat for d ≤ 4, then ≈ ρ_x̄^d |
| (c) block majorant with exact coupled windows | **DEAD** (ρ(M) ≥ 1.6e3) |
| any diagonal-weight norm for a hybrid split | **DEAD** (Perron > 1 for k_c ≤ K−1 at K8) |
| (a) banded approximate inverse | **WORKS in shape.** B ≈ 17–19 (sandbox), ≈ 25–32 (pod estimate). Local windows converge with a margin of 2–4 |
| (b) nested Schur | memory only. Flops ∝ K³; NOT a fix |
| coupling above K_c = 25 perturbative? | **NO** (INDICATIVE, k ≤ 16). The perturbative onset is ≈ K_E |
| certified Z₀ for all k < K_E at affordable cost | **OPEN.** Best route: 0.4–1.5e5 pod-h at K_E 290–340 |
| **A3** | **OPEN**; the three proposed routes do not close it. The next test is §5.1 |

## 7. Self-referee

1. **The sandbox operator is global Chebyshev, N ≤ 16, K ≤ 16, and the state is synthetic.** Its harmonic shapes repeat with parity, which makes the odd/even coupling pattern artificial. The raw orbit has only k ≤ 2 content, so its |k−q| > 2 coupling is exactly zero, and a raw run was launched to check this. **Every rate and B value is INDICATIVE.**
2. **The "no perturbative onset up to k = 16" claim is at kΩ ≤ 6.7**, which is below 59's c* ≈ 40. It cannot rule out an onset between 25 and K_E. It does say that K_c = 25 is not automatically safe. The referee's item 5 is answered with "unsafe until measured at k ≳ c*/Ω". That regime cannot be reached with a dense sandbox (it needs K ≥ 100).
3. **The Z₀ values in §3 are float.** The certinv rounding term (~1e-5, 57) is negligible against the 1e1–1e5 shown, but the "ideal" rows use the exact J⁻¹. The local rows are the realisable version and agree to 1e-3 relative at B_w = B + 4.
4. **§4's banded cost reuses 56's n²b constants for windows.** It ignores (i) the (K+1) → per-q accumulation that 57's referee required (+26–70 accumulators per row), (ii) the k = 0 ×1.53 R3 looseness, and (iii) the fact that W is a pod extrapolation of a sandbox rate law, fitted over 3 decay values and 2 resolutions.
5. **The majorant test used an X-proxy with far-field W ~ r.** A different proof norm could shrink ‖J_kk⁻¹‖, but 48 bounded field-weight gains at ≤ 2.2× against the 1e3–1e4 needed. The Perron numbers bound *every* diagonal weighting from below, so the §2 verdict does not depend on the proxy weights.
6. Nothing here is COMPUTED-RIGOROUS. 02 was not edited.

**Proposed ledger line (for 02; not applied):** "68: A3 routes measured. The block majorant with exact coupled windows is DEAD (ρ(M) ≥ 1.6e3), and diagonal-weight hybrids are DEAD (Perron > 1). x̄-coupling and J⁻¹ decay at the x̄ rate. A banded approximate inverse works in shape, but needs half-bandwidth B ≈ 17–19 (sandbox) / 25–32 (pod). No perturbative onset for k ≤ 16. Pod cost 0.4–1.5e5 pod-h at K_E 290–340 (vs 1–3.5e6 dense). A3 OPEN; next: an energy-norm bound for L_k(Ū)⁻¹ with oscillatory-only coupling (lower K_E). INDICATIVE, unrefereed."
