# 136 — Bordered coupled core {0,±1,±2} on the real Re = 65 orbit (v27 item 3)

2026-09-29. Responds to REFEREE "113–122" decisive item (2) and to 115's open flag (the Landau amplitude direction left by the phase border). **02_LEAF_LEDGER.md and scripts/gal/*.py were not edited.**
Inputs: 70 (Lemma B), 81, 115, REFEREE "113–122", scripts/gal API (gal_jac.block, border, _probe_R, _trace_rows_c; gal_pc._pack_maps).
New files: `scripts/bcr_common.py` (loader + m-spectrum), `scripts/bcr_block.py` (gal_jac.block restricted to the section |m| ≤ M′), `scripts/bcr_core.py` (the computation), `scripts/bcr_pod.sh` (pod ladder).

## 0. Status table

| # | item | result | status |
|---|---|---|---|
| 1 | Orbit data and m-content | pol_k8 loads (|R| = 5.03e-11, Ω = 0.44143543). Radial-coefficient harmonic norms \|c_k\| = 3.45, 3.64, 0.51, 0.42, 0.094, 0.041, 0.015, 0.0068, 0.0028 (k = 0..8). The angular spectrum is **not** decaying: \|c_0\| is 0.35 at \|m\| = 48 and \|c_1\| is 0.23 at \|m\| = 48 (`bcr_common.log`) | MEASURED |
| 2 | Consequence for the core's structure | The mean fields entering block(k,k′) are **dense in m to M = 48**. An m band (bm < 2M) is therefore not a controlled truncation of the orbit Jacobian. The core has to be m-dense or principal-sectioned (§2) | MEASURED ⇒ design fact |
| 3 | σ_min, cond, ‖M_b⁻¹‖ of the bordered core; Landau exponent and direction; deflated σ | Script ready (`bcr_core.py K M′ 2 Khi`). **Not obtained in this round.** The sandbox was at load ≈ 25 on 2 cores, so this process got 8–14 % of one core. The first run (K = 8, M′ = 4, with a block verification) did not get past the orbit load, `_probe_R` and the 1600-slot pack maps within 40 min | **OPEN (compute)** |
| 4 | ‖M_b⁻¹‖ vs K (8, 16) and vs resolution | Ladder M′ = 4, 8, 16, 24 for both orbits, in `bcr_pod.sh` | OPEN (pod side job) |
| 5 | Coupling {0,±1,±2} ↔ k ≥ 3 relative to the diagonal inverses | Defined and scripted (§3): γ = ‖M_lo⁻¹ B_lh H_h⁻¹ B_hl‖ and ρ (spectral radius), with both the diagonal-harmonic D_h and the full H_h, plus per-k ‖D_k⁻¹‖. The expected size is set by \|c_3\|/\|c_1\| ≈ 0.11 and \|c_4\|/\|c_1\| ≈ 0.026 | OPEN (numbers) |
| 6 | certinv2 block structure and production memory | §4. A dense bordered low core is feasible at the stage-1 layout (≈ 8 GB) and **infeasible at production** (doc80, M = 603: L ≈ 4.4e6, sparse-LU fill ≈ 10¹² nnz). This is the same wall as gal_pc. Proposal: a radial Schur split in which the core factorization is m-dense only on r ≤ r_s | PROPOSAL (memory model PROVED by counting; values of r_s OPEN) |

**Bottom line.** Item 3 is **not closed**: there are no conditioning numbers yet. The minimal missing input is one pod side-job run of `scripts/bcr_pod.sh` (≤ 32 cores, ≤ 8 GB, estimated < 30 min in total). The one new fact is §1 #1–2: the real orbit's mean fields are m-dense. That rules out band-truncated core inverses (bm ≪ M) as proof objects. It also means the {0,±1,±2} core must be factorized m-dense, as gal_pc already found for the preconditioner.

## 1. What `bcr_core.py` computes (definitions; exact, given the orbit)
- **Operator.** A is the real Fix(S)-packed Jacobian restricted to packed slots with |k| ≤ K_c = 2 and |m| ≤ M′. Its entries are gal_jac.block(k, k′) with the FULL orbit c: mean harmonics q = k − k′ up to ±4, so c_3 and c_4 enter the core exactly, and the closure/trace rows are included. Assembly is identical to gal_pc.PackedBandedPC (Pr·Re(J_C U) + Pi·Im(J_C U)). Restricting to |m| ≤ M′ is a principal section, not a band drop: all in-section couplings are kept (bm = 2M′). When M′ = M = 48 it is the exact core.
- **Border.** M_b = [[A, u], [φᵀ, 0]], where u = ∂R/∂Ω and φ = the phase-row gradient, both from gal_jac.border.
- **Norm.** Coefficient ℓ² over (k, m, j), with packed slots reweighted by √multiplicity. That makes the norm the Parseval norm of the complex array, not the packed-vector norm.
- **Small singular values.** The 6 smallest, from `eigsh` on M_b⁻¹M_b⁻ᵀ (sparse LU). Also reported: cond = ‖A‖/σ_min, and |A t|/(‖A‖|t|) with t = ∂_τ x̄, which measures how far the section is from an exact orbit kernel.
- **Floquet exponents.** (A + μG)v = 0, with G = (block(1,1) − block(0,0))/(iΩ) on the Galerkin rows (the ∂_τ mass) and 0 on the trace rows. The exponents nearest 0 come from shift-invert. The **Landau direction** e_L is the real μ < 0 eigenvector not aligned with t (cos < 0.9). Two cosines are reported: of the bottom singular vectors of M_b with e_L and with t, and of e_L with the amplitude proxy Σ|k|c_k (the ε^{|k|} scaling).
- **Isolation.** A second border (column G e_L, row e_Lᵀ) is added and σ_min is recomputed. The ratio σ_min(deflated)/σ_min(M_b) is **the conditioning cost of the amplitude mode** (115 / referee: expected ×5–20).

## 2. Coupling to k ≥ 3 (definitions)
- **Blocks.** B_lh = rows |k| ≤ 2, columns 3 ≤ |k| ≤ K_hi. B_hl is the transpose pairing. D_h keeps the q = 0 (time-mean) blocks only. H_h is the full harmonic-coupled high block.
- **Reduction.** By block elimination, M_full is invertible with ‖M_full⁻¹‖ ≤ ‖M_b⁻¹‖/(1 − γ)·(1 + …) whenever γ := ‖M_b⁻¹ B_lh H_h⁻¹ B_hl‖ < 1. This is the Schur complement S = M_b − B_lh H_h⁻¹ B_hl = M_b(I − γ-operator).
- **Reported numbers.** γ and ρ, for H_h and for D_h. If γ(D) ≈ γ(H), certinv2 can treat k ≥ 3 per harmonic (time-mean diagonal) with a Neumann correction. Also reported: ‖B_lh‖, ‖B_hl‖, ‖D_h⁻¹‖, ‖H_h⁻¹‖, and per-k ‖D_k⁻¹‖ (k = 3..K_hi).

## 3. Why only an m-section, and what the section ladder decides
The full core has L ≈ 243 slots × 129 = 3.1e4 real unknowns with dense m coupling (§0 #1). Two local costs stand in the way:
- gal_jac.block allocates (2bm+1)·97·129²·16 B = 5 GB at bm = 96.
- The local box offered < 0.15 core.

`bcr_block.block_sec` restricts the output-m loop and the dict to |d| ≤ 2M′. The formulas are copied verbatim, and it self-checks against gal_jac.block when BCR_VERIFY=1. The ladder M′ = 4, 8, 16, 24 at K = 8 and K = 16 settles two questions:
- whether σ_min(M_b), μ_L and γ converge in M′ (they should, if the Landau mode is carried by low m at small r);
- whether they depend on the orbit's K. The core only sees c_3 and c_4 through q ≤ 4, and \|c_4\| is 0.094 at K = 8.

A non-converging ladder would mean the m-dense far field (r → 100, Oseen advection m ↔ m ± 1, as in gal_pc's findings) controls σ_min. That would be the raw-ℓ² conditioning of 70 #4a, not the Landau mode. The Floquet and deflation outputs separate the two.

## 4. certinv2: proposed block structure and memory
**Structure (proposal).** The inverse is organised in four blocks:
1. **Core C₀₁₂.** The bordered (Ω, phase) block on |k| ≤ 2, factorized **m-dense**. It adds the Landau border (a column of G e_L plus a row e_L) whenever the ladder shows σ_min(M_b)/σ_min(deflated) ≳ 5. Lemma B (70) applies unchanged with a rank-2 border, because the C-structure conditions hold.
2. **k ≥ 3.** Per-harmonic time-mean inverses D_k, joined to the core by the Schur/Neumann step of §2, with γ certified (interval power iteration or a ‖·‖₁/‖·‖_∞ majorant).
3. **Radial split.** Put r ≤ r_s (core, m-dense, |m| ≤ M_c) in one block, and r_s ≤ r ≤ 100 in the exterior parametrix (105/117, Oseen/wake reference per k, where the m-coupling is the free-stream structure). This is needed only at production.
4. **Norms.** certinv2 reports componentwise T-vectors per (block, slot) (70 §4).

**Memory, counted from the layout (PROVED arithmetic):**
- **Stage-1 layout 16,10,48 (n = 129).** Low core L = fixS_slots(K=2, M=48)·129 ≈ 3.1e4. A dense real LU takes 8L² = 7.9 GB and is in-place, so it fits the 15 GB side job. Assembly needs a streamed version of block_sec: the per-(k,k′) dict is 5 GB at full m, so it has to be accumulated per d. In the current script's form (dict plus 15 complex sparse blocks, ~6 GB), M′ = 48 does not fit 15 GB. **M′ ≤ 24 fits** (< 8 GB).
- **k ≥ 3 per harmonic.** Each slab is 97·129 ≈ 1.25e4 complex, so a dense LU takes 2.5 GB per k. That is cheap.
- **Production doc80, M = 603, nj = 1452 (L1).** The core has L = (5·1207/2)·1452 ≈ 4.4e6. Dense storage would be 1.5e14 B. A sparse LU in radial-major order has a separator ≈ 3017 slots × ~65 radial dofs ≈ 2e5, so fill ≈ 4.4e6 × 2e5 ≈ 9e11 nnz ≈ 10 TB. This is **infeasible**. The m-dense region must be cut to r ≤ r_s with |m| ≤ M_c: memory ≈ 8·(2.5(2M_c+1)·nj(r ≤ r_s))². For example, M_c = 64 and nj(r ≤ r_s) ≈ 600 give L ≈ 1.9e5 → dense 300 GB, which does not fit. M_c = 32 and 400 radial dofs give L ≈ 6.5e4 → 34 GB, which fits the 71 GB pod. **Target: M_c·nj(r_s) ≲ 1.3e4.** This must be matched against the m-decay of the orbit restricted to r ≤ r_s (**OPEN**: measure |ĉ_k(m; r)| for r ≤ 10 from pol_k16 on the pod).

## 5. Self-referee
- **Nothing numerical is claimed except §0 #1.** The m-flatness is a statement about **radial-coefficient** norms. Coefficient norms in the C² basis can overweight the r = 100 trace/lift dofs, so "dense in m" should be re-checked in physical ζ(r, θ) at fixed r before it is used to reject band structures. If the flatness sits only near r = 100, it supports the radial split of §4 rather than contradicting it.
- **G is a stand-in for the Floquet mass on trace rows** (it is 0 there). The closure DtN depends on the time frequency, so μ is exact only up to the exterior's μ-dependence. That is acceptable for locating the Landau direction, but not for certifying μ.
- **An M′-section is a Galerkin sub-problem, not the core.** A ladder that converges is evidence, not proof.
- **The γ < 1 reduction in §2 is standard block elimination.** The certificate still needs γ in the NK norm (12/83/101), not coefficient ℓ². The script's weighting slot is where that norm goes.
- **bcr_block equals gal_jac.block by construction** (the code is copied), but the verification line was never reached in this round.

**Minimal missing input:** run `scripts/bcr_pod.sh` as a pod side job. Then fill §0 #3–5 from `bcr_results.jsonl`.
