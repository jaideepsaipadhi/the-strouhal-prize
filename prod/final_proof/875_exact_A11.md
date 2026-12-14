# 875 — Making the inner block exact cuts the transient amplification 40×: 148.5 → 3.8 on J₀

This tests 874's mechanism directly. All inner reduced columns (49 inner radial dofs × 193 Fourier columns) were probed against J₀ at harmonic k = 1 with the full mean flow, all m (probeA11.py: 19 colours × 193 = 3,700 probes, about 2 h on two processes). That gives exact-mean A11 (inner rows) and A21 (outer rows) for every inner column.
- A11 has 23.9M nnz, but most entries are tiny. Dropping entries below 1e-10 of the row maximum leaves 8.7M nnz, with an LU of 32M nnz, built in about 18 s.
- galred: RED_A11_DIR replaces A11 and A21 at k = 1 (fresh build of k = 0, 1 only).

Same test vector as 874 (the old top H¹ singular vector of I − PJ, k = 1, r = 4–16):

| P at k = 1 | Op = J₀ | Op = true J | ‖(I − PJ₀)v‖ Euclidean |
|---|---|---|---|
| inner block from B, bm = 8 (874) | 148.5 | 149.5 | 21.0 |
| **inner A11 and A21 exact (probed)** | **3.79** | **8.77** | **0.45** |

- **Mechanism confirmed.** The inner-zone m-truncation (mean flow beyond |m| = 8 near r ≈ 8) was the dominant inexactness. The Oseen transport amplified it into the far wake: 80% of the output error was in r = 16–48.
- **What remains on J₀ (3.8).** Every block is now probed against J₀ exactly, but the probe values were stored in **complex64**: A22, A12, A21 and A11 all went through 'c8' binaries. With the condition of these blocks, a 6e-8 relative rounding is amplified to O(1) in H¹. 859 already showed f32 factors cost about 3 decades in GMRES. The fix is mechanical: store the probes in f64. That needs a re-probe of about 5–7 h, and twice the disk (about 2.5 GB). There is about 1.3 GB free.
- **True J (8.8) vs J₀ (3.8).** The extra is the harmonic coupling, which the k-diagonal P does not see. That is the k-coupled low-k exact solve again (872), now as a *smaller* correction, because the per-k part is no longer the dominant error.

Note: this is the old worst vector. The new P's own worst direction has to be measured again with GKL once all k are rebuilt exactly.

Next: re-probe in f64 (A22/A12/A21 interface and A11/A21 full, for k = 0..2 plus trace rows for higher k). That needs disk space.
