# 38 — Certified inverse bounds for per-harmonic blocks (`scripts/certinv.py`)

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 overnight). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. The proof must still supply the Lrad enclosure of the exact block, including the unscaled interface rows (34). The 37 sup-route sizes (×10²–10³ n) are infeasible for this tool.

2026-09-27. This file is infrastructure for 33 S3. No proof file was edited.

## 1. What it certifies

**Input:**
- a real matrix L. It is either one harmonic block `realify(B_k)` or any block-tridiagonal-in-k assembly built with `block_tridiag`.
- an optional entrywise radius Lrad. The true operator L* then satisfies |L* − L| ≤ Lrad.
- weights w > 0.

**Norm:**
- ‖x‖_w = max_i |x_i|/w_i
- ‖M‖_w = max_i w_i⁻¹ Σ_j |M_ij| w_j

**Output (rigorous):**
- α ≥ ‖A‖_w
- δ ≥ ‖I − A L*‖_w
- ‖L*⁻¹‖_w ≤ α/(1−δ)

Here A is the float matrix whose rows are the computed y_i ≈ L⁻ᵀe_i. A is never stored. Row i of A and row i of E = I − AL* both come from one transposed solve. So the work splits by column ranges, the jobs do not communicate, and the per-range maxima are combined at the end.

**Rigor.** The model is round-to-nearest in IEEE double, with no directed rounding.
- The solver output Y is not trusted, only required to be finite.
- The residual bound is |e_i − L*ᵀy| ≤ |fl(e_i − fl(Lᵀy))|(1+u) + γ_p|Lᵀ||y| + Lradᵀ|y|. It holds for any summation order, including blocked BLAS and FMA.
- All nonnegative sums are inflated by (1+u)^(n+p+16), with an absolute floor for underflow and flush-to-zero.

The proof must supply the claim that L ± Lrad encloses the exact block. The script supplies everything after that.

**Solvers** (rigor never depends on which one is used):
- `dense`: getrf.
- `splu`: SuperLU.
- `cond`: element static condensation. Each element's interiors are eliminated by dense LU, and the interface Schur complement is factored dense. The script asserts that the interiors of different elements do not couple. For a block-tridiagonal-in-k matrix, put element e's interior DOFs for all k into I_e.

## 2. Sandbox tests (each ≤ 60 s): all rigorous, and tight

| test | n | δ bound (arb true δ) | ‖L⁻¹‖_w bound / arb exact |
|---|---|---|---|
| `selftest rand`, random sparse, w ∈ [1e-2, 1e2], splu and dense | 150 | 5e-11 (2e-12) | 1.000000 |
| `selftest spec`, **real spec_core k=1 block**, N24/Np25 (realified), cond ≈ 2e8, random w | 1300 | 5.5e-7 (7.4e-10) | **1.000001** (4.35281e5); the arb inverse took 55 s |
| `selftest tridiag`, **harm2 coupled Jacobian k=0..2** (spec_pc2 `A_raw`) | 3100 | 3.9e-6; the arb spot-check of 21 columns, including the argmax, gives ≤ 7.8e-8 | 1.000004 against the float inverse |
| `selftest cond`, synthetic radial-element structure, condensation | 949 | 1.5e-12 (2.1e-14) | 1.000000 |

- δ is dominated by the γ_p|L||Y| term, which is pessimistic by about 10²–10³. It is still ≪ 1, so ‖L⁻¹‖ is tight to about 1e-6. The target was within 2×.
- Timings: the dense path at n = 3100 took 1.1 s to factor and 5.5 s to certify on 2 cores.

## 3. Cost at redesign sizes (measured rate, extrapolated)

**Measured rate.** Condensed dense-element matrices (`tim` runs, n = 2–4k) cost **2.5e-9 core-s per nnz per column**. The per-column cost counts nnz(factor) + 2·nnz(L). Use `certinv.py model` to reproduce these numbers.

| case | n | nnz L / factor | memory (64 workers, chunk 256) | core-h | wall on 64 workers |
|---|---|---|---|---|---|
| 33 (c): 15 elements × 6000 | 9e4 | 5.4e8 / 1.1e9 | **98 GB** | 136 | **≈ 2.1 h / harmonic** |
| the same at 1.5e5 (48 workers) | 1.5e5 | 9e8 / 1.8e9 | 139 GB, so use 32 workers for ≈ 100 GB | 375 | ≈ 8–12 h |
| dense block (no element structure) | 1.5e5 | — | 360 GB | 2.3e16 flop | 48 h at 0.13 TF, **infeasible** |

**Honest verdict.** 33's figure of "≈ 13 min/harmonic" is optimistic by about 10× for a tight bound. The floor is n² inverse entries, so a tight weighted norm costs at least n·nnz(factor). One improvement remains: compute the residual Lᵀ·Y as per-element dense GEMMs instead of CSR×dense. That should reach the BLAS-3 rate, about 4e14 flop at 0.13 TF, or **≈ 50 min/harmonic**. It is not yet implemented.

**Totals at 2 h/harmonic.** k ≤ 25 needs about 2 pod-days. K_GP = 287 needs about 24 days. So the tail harmonics need the analytic tail (19/26), not per-k certificates.

## 4. Pod commands

```bash
cd /root/cyl/prod/final_proof/scripts
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1        # one thread per worker; the factor is shared by fork (copy-on-write)
# L_k.npz: scipy.sparse.save_npz(realify(B_k)); E_k.npz: np.savez(iface=..., e0=..., e1=..., ...); w.npy: weights
python3 certinv.py model 9e4 --nnzlu 1.1e9 --nnzL 5.4e8 --workers 64 --chunk 256     # check that it fits in ~100 GB
# one job per column range (four 100 GB jobs, or one with --workers 64):
for r in 0:22500 22500:45000 45000:67500 67500:90000; do
  python3 certinv.py cert L_k.npz --fac cond --elems E_k.npz --w w.npy --cols $r --chunk 256 --workers 64 \
     --out cert_k_${r/:/_}.json
done
python3 certinv.py combine cert_k_*.json      # complete=true is required; inv_bound = alpha/(1-delta)
# optional: --rad Lrad_k.npz, the entrywise enclosure radius of the exact block
python3 certinv.py selftest {rand|spec|tridiag|cond}   # regression tests
```

**Memory knobs:**
- per worker: 40·n·chunk bytes
- shared: the factor, plus 4 copies of L (L, |L|, and their transposes)

On the pod, lower `--workers` before `--chunk`. The 32 OOM came from co-scheduled jobs, so run each certification job alone.
