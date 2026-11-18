# 399 — Coupled certification tooling: certinv2 already certifies the coupled core; only the partition merge was missing

Status: 2026-11-18. Tool + synthetic validation (RUN).

**Finding.** Doc 57's "coupled certinv_struct: NOT BUILT" predates certinv2 (56). certinv2's hypotheses are (i) interiors of different elements don't couple, and
(ii) interfaces form a chain. Both hold for the **coupled** system once element e := ∪_k (element e of harmonic k) and interface i := ∪_k (interface i of harmonic k),
because the k-coupling (ū_j) is pointwise in space. certinv2's recursive chain treatment of the interface Schur complement (sparse LU of the block-tridiagonal S̃)
avoids 57's monolithic-splu memory problem. **The missing piece was only the partition merge:** `coupled_parts.py` (merge_parts + a synthetic coupled builder).

**Validation (synthetic chains, node-diagonal dense-in-angle coupling between k and k ± j):**

| K | E×q×m_ang | bandwidth | n | certified | true | time | RSS |
|---|---|---|---|---|---|---|---|
| 2, 4, 8 | 4×3×6 | 1 | 180–720 | = true to 1e-6 | | < 0.1 s | |
| 8 | 6×5×20 | 2 | 5 600 | 1.537862978468 | 1.537862978465 | 2.8 s | 0.24 GB |
| 16 | 6×5×20 | 3 | 11 200 | 1.72772 | — | 17.6 s | 0.59 GB |
| 24 | 6×5×20 | 5 | 16 800 | 2.02734 | — | 52.8 s | 1.24 GB |

The certificate is tight (relative 2e-12). Time scales ≈ K³ (×6.2 for 2×K; ×3.0 for 1.5×K), as 57/398 modelled.

**Still needed for production:** the real coupled operator. That means the per-harmonic SE blocks (certinv2 `sebuild` / PcHarmSE) plus the off-diagonal ū_j coupling blocks
from the orbit (gal Jacobian, k ≠ l blocks), assembled in the (k, local) ordering and passed with merge_parts. This needs the Re = 50 orbit; the code path is
`se_block` for the diagonals and the gal_jac off-diagonals. Then one timed run at modest (K_c, n_e) pins the 398 cost model.
