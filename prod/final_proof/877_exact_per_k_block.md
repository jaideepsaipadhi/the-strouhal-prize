# 877 — The per-harmonic block is now exact: ‖I − P J₀‖_{H¹} = 0.0196 at k = 1 (was 148.5)

## Exact pressure-harmonic rows by real adjoints (rowT.py)
For a residual functional φ(c) = wᴴ(J₀,ₖ c) at harmonic k, its complex row on the symmetric subspace is hᴴ, with
  h = embedᵀ ∘ P_S make_real ∘ zone-packᵀ ∘ jt.jacT(x₀, zone-unpackᵀ(w at harmonic k)).
- Check against forward jac_action on random symmetric c: equal to 11 digits (−7.0475419552e3 − 5.3255752267e3 i both ways).
- Rows computed: every inner selected row on the pressure-harmonic dofs {0–3, 61–66} (772), plus every outer reduced row on those dofs (468): **1,240 adjoints**, about 6.5 s each, about 70 min on two processes.

## Fitting them into the block
galred (RED_PROWS) overwrites those rows of A11/A12 and A21/A22.
- Adjoint rows are only defined on the symmetric subspace. Pasting them in directly made the LU **exactly singular**, because the antisymmetric directions were annihilated.
- Fix: new row = adjoint row + old row − old row ∘ P_sym. P_sym is a per-dof projector in W-coordinates, built from P_S∘make_real by least squares. This keeps the old antisymmetric behaviour, which is irrelevant to symmetric data but keeps the matrix nonsingular.

## Result (pw1.py: power iteration in the H¹ metric, J₀ restricted to harmonic 1)

| P at k = 1 | ‖I − PJ₀‖_{H¹} |
|---|---|
| inner bm = 8 from B (874) | 148.5 (on its worst vector) |
| + exact probed inner A11/A21 (875) | 346 (new worst: wall, low m) |
| **+ exact pressure-harmonic rows (this note)** | **0.0196** |

On the old worst vector it is now 4.6e-4.

The per-k block is now the exact inverse of the time-mean k = 1 block to about 2%, in the proof's norm. 874's mechanism (inexactness × Oseen transport) is fully accounted for: two separate exactness defects, the inner m-truncation and the nonlocal pressure rows dropped by radial probing.

## What this unlocks, and what remains
1. Every k needs the same treatment. A11/A21 probes and the adjoint rows are affine in k (858), so probing k = 0, 1, 2 once covers all k: about 2 h of inner probes and about 70 min of rows, ×3 harmonics with inputs at k = 0, 1, 2 simultaneously, in one pass. Memory per k: inner LU about 0.5 GB. All 11 k ≈ 5.5 GB on top of the rest, so it does **not** fit; k ≤ 3 exact plus bm-based blocks for k ≥ 4 might.
2. The true J also has the harmonic coupling. With P now exact per k, ‖I − PJ‖ is the pure coupling defect (doc 875's 8.8 vs 3.8 on the old vector was the first hint). A k-coupled exact correction at low k is still needed (872), but it no longer has to fight per-k inexactness.
