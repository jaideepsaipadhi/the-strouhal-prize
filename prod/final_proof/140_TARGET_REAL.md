# 140 — Core inverse ‖C‖ about the real Re = 65 orbit, the NK target it implies, and the Y budget (round v27, item 6)

2026-09-29. Inputs: 121 (layout, ‖C‖ proxy, target formula), 109 §2 (F* = (1−Z)²/(2L‖A‖²), θ_X choice so ‖A‖ = ‖C‖), 116 (τ = (1−ζ)²/σ² replaces (1−Z)²), 127 (σ₃ exact; R3 loss 0.29; 127-Y gain not automatic at R₂ = 100), 102 (L_c = 454), REFEREE "113–122", "124/126/127", ledger v24–v26. Orbit: `/root/cyl/dnsval/pol_k16.npz` (16,10,48,16; |R| = 4.8e-11).
**02 and scripts/gal/*.py are NOT edited.** Everything is float / IND unless marked.

| script | log | content | time (2-core box, load ≈ 30) |
|---|---|---|---|
| `scripts/trr_core.py` | `trr_core.log` | ‖C_k‖ per k (diagonal block of DF(x̄)) and coupled k ∈ {−2..2} block ± (Ω, phase) border, 140 norms, Dirichlet edge | 20–75 s/block, LU ≤ 75 s |
| `scripts/trr_run.sh` | — | the batch that produced trr_core.log | ~35 min total |
| `scripts/trr_ynorm.py` | `trr_ynorm.log` | pol_k16 residual in the 140 Y-norm vs packed \|R\|; m/k shell spectrum of x̄; where the top m-shells live | 90 s |
| `scripts/trr_sinf.py` | `trr_sinf.log` | exact discrete Sobolev constant S_∞(M,K) = sup‖u‖_∞/‖ζ‖ ⇒ Lip upper bound in 140 norms | 4 min |
| `scripts/trr_lip.py` | `trr_lip.log` | Lip lower bound (random + structured probes of B(h,h)) | 3 min |
| `scripts/trr_target.py` | `trr_target.log`, `trr_target.json` | F* table: ‖C‖ × τ × L, Y budget, packed-\|R\| equivalents | 1 s |

## 0. Verdict

1. **Norms fixed concretely (§1).** X = ‖ζ‖_{L²(r dr dθ, Σ_k)} (= ‖∇u‖, no-slip); Y = L² momentum residual projected on the Stokes test space (Riesz of the rows ⟨f, Aφ_i⟩, 72 pressure included); core edge = Dirichlet at r = 100 (the *certified* C of 117/126, not the transparent one). **k = 0 weighted:** X₀ = ‖r^{−a}ζ‖, Y₀ = ‖r^{+a}f‖, a = ½ (operative), a = 1 reported.
2. **‖C_k‖ measured about x̄ (§2) [IND]:**
   - k ≥ 2 is small and converged in M: **31.2 (k = 2), 16.7 (4), 8.2 (8), 4.7 (16)**.
   - k = 0: unweighted 658 → 447 → **359** (M = 8/12/16, still falling); **weighted a = ½: 33.7 → 24.9; a = 1: 8.0 → 6.4.** The weighted k = 0 core is not an obstruction. (The opposite weight, data r^{−a}, gives 1.3e3–1.2e4: the direction matters and is now fixed.)
   - **k = 1 diagonal block diverges with resolution: 802 → 1967 → 9389 (M = 8/12/16).** This is the mean-flow marginality (linearisation about the time mean has an eigenvalue ≈ iΩ, Barkley 2006) — the diagonal k = 1 block alone is not a usable core.
   - **Coupled k ∈ {−2..2} with (Ω, phase) border: 1462 / 470 / 1.72e4 at M = 4 / 5 / 6.** Unbordered: 1462 / 527 / 1.72e4. The values are erratic, and the border does not act on the maximising direction, because at M ≤ 6 the truncated x̄ is not an orbit. The large direction is not the phase mode. The candidates are the mean-flow-marginal / amplitude direction or a truncation near-resonance. **Not converged. The bordered coupled value at M ≥ 16 is the one missing number** (dense N ≈ 2.1e4: pod job, §5).
3. **Lip in the same norms [PROVED form, discrete value exact]:** ‖B(h,h)‖_Y ≤ ‖ζu‖_{L²} ≤ S_∞‖h‖_X², S_∞ = **4.24 / 4.62 / 5.16 / 5.56** at M = 8/16/48/160 (K = 16; log growth in M, √(2K+1) in K). Lower bound from probes: 0.019. So **L ∈ [0.02, 5.6]**, not 454. (454 is 102's weighted-sup row; mixing it with a 140-norm ‖C‖ is inconsistent.)
4. **Target (§3), consistent 140 norms, L = S_∞ = 5.56, Z = 0.5:**

   | ‖C‖ | τ = 0.29 (127 R3) | τ = 1/7.94² (127-Y) | τ = 1/49.9² (R₂ = 100, no 127-Y gain) |
   |---|---|---|---|
   | 470 (bordered coupled, M = 5) | 3.0e-8 | 1.6e-9 | 4.1e-11 |
   | 1.72e4 (bordered coupled, M = 6) | 2.2e-11 | 1.2e-12 | **3.0e-14** |
   | 3000 (109 placeholder) | 7.2e-10 | 4.0e-11 | 1.0e-12 |
   | 9389 (unbordered diag k = 1, M = 16; diverging) | 7.4e-11 | 4.0e-12 | 1.0e-13 |

   **Y budget: Y₀ ≲ 3e-14 … 4e-11 (Y-norm), i.e. ≈ 2e-12 … 2.4e-9 in packed-|R| units** (worst-τ column; the span is ‖C‖ ∈ [470, 1.7e4], unresolved). The optimistic τ = 0.29 column gives 2e-11 … 3e-8.
5. **Does S2 or S3 meet it? NO, neither (§4).**
   - **The Galerkin |R| is not Y₀.** Y₀ = ‖F(x̄)‖ includes the spectral truncation defect. pol_k16 has **no m-decay**: the X-share of the m = 24/32/40/48 shells is 5.4/4.5/4.1/3.9 %, and the |m| ≥ 40 content sits at r > 40 (5.4 % in 40–70, 7.7 % in 70–100; 1e-9 near the wall). This is the far wake: a Gaussian wake of width δ = √(4νr) ≈ 3.5 at r = 100 has angular spectrum ∝ exp(−m²σ²/2), σ = δ/(√2 r) ≈ 0.025 ⇒ relative tail **0.49 at M = 48 (matches the flat spectrum), 3e-4 at M = 160, 1e-12 needs M ≈ 300**.
   - **S2 (16,14,160,16, |R| ≈ 1e-10):** Galerkin part ≈ 1.7e-12 in Y (inside the upper end of the budget only) — but the M = 160 truncation defect ≈ 3e-4·‖x̄‖_X (‖x̄‖_X = 5.53) ⇒ Y₀ ≳ 1e-4–1e-3. **Fails by ≳ 10⁶.**
   - **S3 (doc80 M = 603, DNS |R| ≈ 1e-4):** the tail is negligible (e^{−113}), but the DNS residual is ≈ 1.7e-6 in Y (pol_k16's Y/packed = 0.0173; basis-dependent). **Fails by 4e4 – 6e7** (and by ≥ 60 even in the most optimistic cell).
   - **Minimal missing input:** a Newton-polished x̄ at M ≳ 300 (doc80, M = 603 is enough) with packed |R| ≲ 2e-12 … 2e-9 — i.e. exactly v25's OPEN item (matrix-free multilevel pc per k), plus a certified truncation-defect bound (65/76/82 machinery) at that M.

## 1. Norms (definitions used by every number here)

For ψ = Σ_{k,m} c_{k,m}(r)e^{ikτ}e^{imθ} with Dirichlet data ψ = ψ_r = ψ_rr = 0 at r = 100 (trace dofs removed), ζ = −Δψ:
- **X:** ‖ψ‖_X² = Σ_k Σ_m 2π ∫₁¹⁰⁰ |ζ_{k,m}|² w_X(r) r dr. With w_X = 1 this is ‖∇u‖²_{L²} (no-slip) summed over harmonics, i.e. the time average times 2π.
- **Y:** for the momentum residual f (velocity form, pressure gradient dropped — the 72 Stokes pairing), the Galerkin rows are y_i = ⟨f, Aφ_i⟩ with Aφ the test velocity *including the 72 pressure harmonic*. ‖f‖_Y := the L²(w_Y) norm of the Riesz representer in span{Aφ_i}: ‖y‖²_Y = y^H G_Y⁻¹ y, G_Y = Gram of Aφ_i in L²(w_Y^{−1}). This is ≤ ‖f‖_{L²(w_Y)}.
- **k = 0 (REQUIREMENT K0 of 121, made concrete):** w_X = r^{−2a}, w_Y = r^{+2a}, i.e. output ‖r^{−a}ζ‖, data ‖r^{a}f‖; **a = ½ operative**. This is the L² analogue of 12's (W out, ω in) pair; it is not 12's weighted-sup norm (see R2). k ≠ 0: w = 1.
- ‖C_k‖ := ‖L_X^H J_D⁻¹ L_Y‖₂, G = LL^H (per-m block Cholesky), J_D the Jacobian block restricted to the non-trace dofs, computed by LU + `svds` (tol 1e-5).
- Bordered block: J augmented by the Ω column u = ∂R/∂Ω (restricted to |k| ≤ 2) and the complex-linear phase row ⟨∂_τx̄, ·⟩/‖∂_τx̄‖; the border dof and row have weight 1.

## 2. ‖C‖ about pol_k16 [IND; `trr_core.log`]

x̄ is truncated to the run's M by `gf.resize` (radial basis 16,10 unchanged, n = 129, 126 after removing traces). Block assembly is a matmul copy of `gal_jac.block` (same formulas; `einsum` there was ×20 slower under load).

### 2.1 Per-k diagonal blocks (∂R_k/∂c_k: time-mean linearisation at harmonic k)

| k | M = 8 | M = 12 | M = 16 |
|---|---|---|---|
| 0, unweighted | 658 | 447 | **359** |
| 0, a = ½ (data r^{½}) | — | 33.7 | **24.9** |
| 0, a = 1 (data r¹) | — | 8.05 | **6.38** |
| 0, symmetric r^{−a} both sides, a = ½ / 1 | 2820 / 1.9e4 | 1783 / 1.18e4 | 1329 / 8520 |
| 1 | 802 | 1967 | **9389 (diverging)** |
| 2 | 30.3 | 31.0 | **31.2** |
| 4 | 16.0 | 16.7 | — |
| 8 | 8.2 | — | — |
| 16 | 4.17 | 4.26 | **4.75** |

### 2.2 k = 1
The time-mean k = 1 block is near-singular, and more so as M grows. The diagonal block is the linearisation about the mean flow, which is known to be marginally stable with frequency ≈ Ω (mean-flow marginality). So per-harmonic C_k is not an option at k = 1, consistent with REFEREE "113–122" (115): the core must be the coupled k ∈ {0, ±1, ±2} block with the (Ω, phase) border.

### 2.3 Coupled |k| ≤ 2, bordered
| M | N | bordered | unbordered |
|---|---|---|---|
| 4 | 5671 | 1462 | 1462 |
| 5 | 6931 | 470 | 527 |
| 6 | 8191 | **1.72e4** | 1.72e4 |

At M ≤ 6 the truncated x̄ is far from an orbit of the truncated system, so its ∂_τx̄ is not a near-null vector and the border changes little. Bordered and unbordered agree to 1e-8 at M = 4 and 6. The maximising direction is therefore not ∂_τx̄, and the ×37 jump from M = 5 to M = 6 shows a near-singular mode that moves with the truncation. These values are **not** evidence for the production value, and they do not bound it. The production number needs M ≳ 16, where the k = 1 diagonal block is already 9.4e3.

## 3. Target [IND; `trr_target.log`]
F* = τ(1 − Z)²/(2L‖C‖²), Z = 0.5, ‖A‖ = ‖C‖ (109 §2 choice θ_X = θ‖C‖/‖X‖), τ from 116/127. Full grid in `trr_target.log` (4 ‖C‖ × 3 τ × 3 L). The consistent rows use L = S_∞ (140 norms); rows with L_c = 454 are shown only for comparison with 109/121 and are norm-inconsistent.
- The 109/121 numbers (3e-11, 1.7e-11) used τ = 1 and L = 454. With τ from 127 at R₂ = 100 (σ₃ ≈ 49.9, the 127-Y gain not automatic per REFEREE "124/126/127") they become 1.2e-14 at ‖C‖ = 3000: the σ₃ factor costs ×2500 and must be booked.
- The main lever is σ₃ (×750 between the τ columns), then ‖C‖ (quadratic).
- **Operative budget:** 3e-14 … 4.1e-11 (Y), i.e. 1.8e-12 … 2.4e-9 packed |R| (ratio 0.0173 at 16,10,48).

## 4. Y (defect) budget vs pod S2 / S3 [IND; `trr_ynorm.log`]
- pol_k16: packed |R| = 4.82e-11 ⇒ Y = 8.35e-13 on the Galerkin rows; trace rows 2e-14.
- The m-shell spectrum is flat from m = 24 to 48 (§0.5), localised at r > 40. The k-spectrum decays fast: 0.56 / 0.17 / 0.028 / 7e-4 / 3.4e-6 / 8e-9 at k = 1/2/4/8/12/16. **So K = 16 is adequate, and M is the defect.**
- Wake-width model: relative m-tail ≈ exp(−(Mσ)²/2), σ ≈ 0.025 at r = 100. This gives 0.49 (M = 48; observed 0.04 per shell, flat — consistent), 3e-4 (M = 160), 1e-12 at M ≈ 300.
- S2: fails on truncation (≳ 1e-4 vs 4e-11). S3: fails on residual (1.7e-6 vs ≤ 4e-11). **Neither meets the budget.** What would meet it: a doc80 x̄ Newton-polished to packed |R| ≤ 2e-12 … 2e-9, plus a truncation-defect certificate at M = 603.

## 5. Status table
| item | status | evidence |
|---|---|---|
| Norm pair for C (incl. weighted k = 0) defined concretely | **CLOSED (definition)** | §1 |
| ‖C_k‖, k ≥ 2, about real x̄ | **REDUCED (IND, converged in M to 1–3 %)**: 31 / 17 / 8 / 4.7 | §2.1 |
| ‖C_0‖ weighted (a = ½) | **REDUCED (IND)**: 24.9 (M = 16), falling with M | §2.1 |
| k = 1 per-harmonic core | **CLOSED (negative, IND)**: diverges 802 → 9389 in M (mean-flow marginality) | §2.2 |
| Bordered coupled \|k\| ≤ 2 core at production M | **OPEN**: the M ≤ 6 values (470 / 1462 / 1.7e4, border inactive) are not evidence. Minimal input: `OMP_NUM_THREADS=32 TRR_MEMCAP=9e9 python3 scripts/trr_core.py coupled 16` on the pod (N ≈ 2.1e4 dense ≈ 7 GB, ≤ 15 GB, 32 threads) and M = 24 if memory allows | §2.3 |
| Lip in the same norms | **REDUCED**: L ≤ S_∞ = 5.56 (exact discrete constant at M = 160, K = 16; log-growing in M, √K in K), ≥ 0.02 | §0.3, trr_sinf.log |
| NK target | **REDUCED (IND)**: 3e-14 … 4e-11 (Y) at τ = 1/49.9², L = 5.56, ‖C‖ ∈ [470, 1.7e4]; the full grid spans 3e-14 … 3e-8 | §3 |
| S2 meets budget | **CLOSED (negative, IND)**: M = 160 truncation defect ≳ 1e-4 | §4 |
| S3 meets budget | **CLOSED (negative, IND)**: DNS residual ≈ 1.7e-6 in Y, ×4e4 over | §4 |

## 6. Self-referee
- **R1 (edge).** All C here use a Dirichlet edge at r = 100 (the certified C). 126/127 use a DtN edge. With DtN, k = 0/1 values change (DtN is less reflective). Not rerun, because gal_jac's trace-row probing was too slow on this box.
- **R2 (norm mismatch).** X/Y are L² (ζ-L², projected f-L²), not 12/83's weighted sup. The NK framework's Z₁/exterior blocks are in the sup norms, so a norm-change constant enters ‖A‖ if these are mixed. Everything in §3 is internally consistent only if the whole NK frame is run in the 140 pair, which is not done. 454 and S_∞ differ ×80 for this reason.
- **R3 (S_∞ as Lip).** S_∞ is an exact supremum on the discrete space, so it is a valid Lip bound for the Galerkin map only. The continuum Lip in the ζ-L² norm is infinite (log). A certificate must either keep M fixed with a tail slot, or move to an H^{1+}-type X (which raises ‖C‖).
- **R4 (resolution).** The per-k values at k ≥ 2 converge. The k = 0 unweighted value has not converged (it falls). The coupled values are at M ≤ 6 and are not evidence. The radial basis is 16,10 only (one radial resolution; the orbit is defined there).
- **R5 (Y ratio).** Y/packed = 0.0173 is measured for the 16,10,48 basis. For doc80 or S2 it differs by the basis scaling (not measured). S3's 1.7e-6 is therefore order-of-magnitude.
- **R6 (truncation model).** The wake Gaussian σ model is heuristic. It matches the observed flatness but is not a bound. The ≈ 300 threshold should be checked on the S3 checkpoint's shell spectrum (`trr_ynorm.py` works on any x with its size string edited).
- **R7 (τ).** The τ values are 116/127's k = 1 numbers at their layouts (127's at R₂ = 1e4). At R₂ = 100 REFEREE says the 127-Y gain is not automatic. That is why the operative column is 49.9.
