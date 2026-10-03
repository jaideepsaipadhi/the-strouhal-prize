# ZONE_SPEC — two-zone angular split (binding contract, v93, 2026-10-02)

Origin: a362/362_ANGULAR.md recommendation (B). Inner disk 1 ≤ r ≤ r_d carries |m| ≤ M_in. The outer annulus r_d ≤ r ≤ R carries
|m| ≤ M_out. One Fourier basis in θ throughout, so per-m Stokes blocks, per-m PC, exact DtN at R and the cert structure all survive.
Template for the process: ENRICH_SPEC.md. **GAL_ZONE unset ⇒ every size string, x_len, cache key, residual, x and test is
bit-identical** (no new code path is taken: `Core.zone is None`).

## 1. Format, token, refusals
`GAL_ZONE="r_d,M_in,M_out"`. Unset, "" or "0" = off. Write `r_d` as `~70` for "nearest element node to 70" (resolved by
P2 against the mesh of the size). A plain `70` must equal a node to 1e-9, or ValueError.
- **Size token** `Z<r_d>:<M_in>`, with r_d = `repr(float(node))`. Example: `8,14,400,8,L0,G8:4.5:40:11,Z72.5:192`. **M_out is the size's
  M** (one band for the stored array). If the env gives M_out ≠ the size's M ⇒ ValueError. `Z0` = explicitly off. String specs take the
  env default exactly as `G`/`X` do; meta dicts never do. `size_str` appends `,Z0` when the env is set but the spec is off.
- Validity: 0 < M_in < M_out; r_d is an interior node (not r=1, not R, not the lift node R−δ); at least 2 elements per zone.
  **Refused (ValueError):** doc80 layouts, together with `X` enrichment (v1 scope), and `gal_dns` (see §7).
- Production: `GAL_R=300 GAL_GRADE=8,4.5,40,11 GAL_ZONE=~70,192,400`, size `8,14,400,8` (40 elements, nodes …61.67, **72.5**, 83.33…).
  **Accuracy flag (362 model, recomputed):** the inner-zone band edge at r = 72.5 with M_in = 192 is 8.3e-4 of the M=128/r=250
  reference ratio 0.41. That calibrates to ≈4e-5, which misses the 351 target 1.6e-5 for r ∈ [45,190]. The alternatives are r_d = 61.67
  (≈1e-5) or M_in = 224 at 72.5. The tests use 72.5 (as instructed); P9's def350 run decides.

## 2. Discretization and unknown layout
- Per element e: **M_e = M_in if b_e ≤ r_d, else M_out.** The basis is unchanged (C² quintic Hermite + bubbles, `RadialBasis`).
- **Active set** `act[m, j]` (bool, shape (2M_out+1, n), k-independent):
  - |m| ≤ M_in: all j.
  - M_in < |m| ≤ M_out: j is active iff **supp φ_j ⊂ [r_d, R]**. That means all bubbles of outer elements and all vertex functions of nodes
    strictly beyond r_d (incl. trace/lift dofs at R). It **excludes the 3 vertex functions (q=0,1,2) at r_d** and everything inner.
    `n_out` = their count (production: 21 outer elements × 9 bubbles + 21 nodes × 3 = **252** of n = 481).
- **Interface condition (modes M_in<|m|≤M_out):** ψ_m = ψ_m′ = ψ_m″ = 0 at r_d, and ψ_m ≡ 0 on [1, r_d]. This is conforming: the
  space stays C² and globally H³, which the Stokes pairing needs (Ay uses ζ′, so ψ must be C² across nodes; clamping only ψ, ψ′ would
  leave ψ″ jumping and break Ay ∈ H). It is a subspace of the single-zone M_out space, so Galerkin orthogonality, Fix(S), reality and
  Lemma B carry over verbatim. **Consistency error:** the best approximation in the zone space differs from the single-zone one by the
  part of ψ* in modes |m| > M_in on [1, r_d + h₁] (h₁ = first outer element). With the wake model at r_d = 72.5, the coefficient tail
  ‖P_{>192}ψ‖/‖ψ‖ = 4.6e-8. The cut to zero across one element costs a factor ≲ (C_inv/h₁)³ ~ 10² in H³, so ≲ 5e-6 in the
  pairing norm. This is below the inner band-edge defect, and it is MEASURED, not assumed (P9 reports it as `'zclamp'`). The
  exact out-of-space content (residual of x̄ in modes M_in<|m|≤M_out tested against inner functions) is a defect term in §8.
- **Storage:** coefficients stay the dense `c` (2K+1, 2M_out+1, n). Inactive entries are ≡ 0 (`Core.unpack` writes zeros;
  `Core.residual` returns 0 there). Products, reality, `P_S`, `make_real` and `gf.pack` all work unchanged on the dense array.
- **Packing:** `x = [ gf.pack(c,−1)[row, j] for row in fixS rows (gf order), j ascending with act[m(row), j] ] + [Ω]`.
  `gf.fixS_mrows(K, M)` → |m| per packed row (new, P4). **x_len = fixS_dim(K,M_in)·n + (fixS_dim(K,M_out) − fixS_dim(K,M_in))·n_out + 1**
  (production: 2 464 905 vs 3 274 649 single-zone M=400). `unpack_x` raises unless len matches (as now).

## 3. Products / dealiasing
Quadrature chunks never straddle r_d (P3 splits chunks at the zone boundary). Zone z ∈ {in, out}, band M_z:
- On inner points, fields of modes > M_in vanish identically. Compute u, ζ with `fields` truncated to (K, M_in), and use
  `gf.product(·,·,Kout=K,Mout=M_in)` on the 3/2 grid N_θ ≥ 3M_in+1 (`gf.dealias_sizes(K,M_in,K,M_in,K,M_in)`). The test functions on inner
  elements are |m| ≤ M_in, so output above M_in is never needed. Outer points: the same with M_out. The base flow (m = ±1) and
  forcing grids `fgrid` are sampled per zone (shape (4K+4, 4M_z+4)).
- Elements containing r_d as their right node are inner. The test functions at the r_d node (|m| ≤ M_in) collect contributions
  from both zones' quadrature, and in each zone the product is exact up to M_in there. Result: the residual equals the single-zone
  M_out residual restricted to `act` **exactly** (alias-free both sides). This is P3's test 3.

## 4. Linear operator, Jacobian, PC
- Stokes/viscous, ∂_τ and the Stokes pairing are diagonal in (k, m): each (k, m) block is an n×n radial matrix, and the zone only
  **restricts it to the index set act[m]**, giving n_m × n_m with n_m ∈ {n, n_out}. The zone introduces no m coupling. The m couplings
  are the existing ones: advection (Oseen, band |m−m′| ≤ bm) gives rectangular blocks n_m × n_{m′} where the band crosses
  M_in. gal_bc rows at R (exact DtN, dense in m, all trace dofs active for every m ≤ M_out) stay low-rank via the existing
  Woodbury (rank 87, M_out ≥ 350).
- `gal_jac`: apply = restriction of the dense apply (the dense array has zeros on inactive entries; columns are inactive ⇒ zero input).
  `block(k,k′,bm,compact=True)` returns per-m compact blocks `{(m,dm): (n_m, n_{m+dm})}`. Never form the (nm,n,n) dense block in zone
  mode (transient 13 GB at production).
- **OseenPC (P6):** per k, natural m-major order over active (m, j) only, N_k = (2M_in+1)n + 2(M_out−M_in)n_out. Assembly is
  **streamed per m-slab** (≤ 16 m at a time). LU via SuperLU as now. `GAL_PC_DTYPE=f32` stores L/U in complex64 (solve
  refined in f64: one iterative-refinement step per apply). **f32 also applies to the Woodbury Z.** Threaded workers as in
  ENRICH_SPEC §3 (P·T ≤ cores, guard 0.85·memcap). The cache key hashes the Z token.
- **Memory model** (`pc_memory_gb` zone branch, f32, bm=1): lu = (K+1)·Σ_m n_m²(1.5+2bm)·(8+4)·1.1; wood = (K+1)·N_k·87·8;
  asm = 16·3·n²·16·1.5 (slab); work = 8(K+1)N_k·16. **Production 8,14,400,8,G8:4.5:40:11,Z72.5:192 (computed):** N_k = 290 017.
  The f64 total is 97 GB. The f32 parts are lu 48.0, wood 1.9 (f32), asm 0.27, work 0.3 = **≈ 50.5 GB**. Add Krylov ≈ 8·x_len·(restart+20)·8 B
  (restart 60: 1.3 GB) and parent RSS ~2 GB ⇒ **≈ 54 GB ≤ 55**. Single-zone M=400 f32 is 95.7 GB. **Note:** f_out = 0.52 here, not
  362's assumed 0.3 (the far mesh is coarse but has 21 elements). Without slab assembly + f32 Woodbury the zone does NOT fit (65 GB).
  **Final test (2026-10-02):** all-f32 diverges at k=0 (exact DtN); default is now mixed (`GAL_PC_K0_F64=1`: k=0 complex128).
  With Fix A's implicit Woodbury + Krylov 40/2: r_d 61.67/M_in 192 = **56.62 GB** (cap 58 on the 71 GB cgroup), 61.67/176 = 54.27,
  72.5/192 = 55.44 (ZONE_VERIFY "Final test").

## 5. Boundary rows at R
- Trace dofs at R are outer-zone and active for all |m| ≤ M_out. `gal_bc.closure_for(M=M_out, …)`, `resolve_dtn(M_out)`. Rows A/B,
  m=0 flux/swirl rows and k=0 rows are unchanged in form.
- **Tables must cover m ≤ M_out:** a313 `dtnk0_313` (k=0) and a326 `dtnk_326` (k=1..K at Ω*). They are dense (2M+1)² arb matrices, so
  storage is ×9.8 vs M=128 (k0: 1.06 MB → ~10 MB). Build time: measured k0 M=24 110 s, M=128 1184 s (2 procs, ∝ M^1.4) ⇒ M=400 ≈
  **5–6 h·2 procs per table**. There are 9 tables (k=0..8, plus `--deriv` at k≠0 ×1.6), so expect ~20–35 h·core on 14 procs, i.e. ~4–6 h wall. P7 adds
  `python3 gal_bc.py tables --M 400 --K 8 --Omega Os --dry` (prints the estimate from a measured M=200 k=0 build first).

## 6. Seeds, checkpoints, refusal
- `gal_newton.prolong_gal(x, from, to)` (P8):
  - single(M_s) → zone(M_in, M_out): `gf.resize` to M_out (zero-pad), then for M_in<|m|: zero the inactive dofs (inner and r_d-node).
    Log the removed norm `zcut` (abs/rel; must be ≤ 1e-6 rel or WARN).
  - zone → single(M_out): exact embedding.
  - zone → zone (different r_d or M_in): via single(M_out), then cut.
  - Radial layout change: `radial_transfer` first, per (k,m), then cut.
- Checkpoints store `size_meta` incl. `zone=(r_d, M_in)`. `check_meta` refuses a Z mismatch. `--resume` with another zone ⇒ exit 6.
  `gal_core.zone_env(tok)` gives the GAL_ZONE string reproducing tok (def350/defect_dd adopt meta).

## 7. DNS
**gal_dns is single-zone only.** With `GAL_ZONE` set or a Z token, it exits 6 ("zone: DNS single-zone only; prolong with gal_newton").
Reason: the CFL dt·1.5·M is set by M_out anyway, so the zone saves nothing in DNS. Seeds come from single-zone DNS (M ≤ 192) and are
prolonged (§6). `final300.sh`/`run_gal.sh` gain `ZONE=` (passes GAL_ZONE to newton/def350/defect_dd only; unset for DNS).

## 8. Diagnostics and certification
- **def350:** element e uses its own M_e. The in-band part is |m| ≤ M_e. The interior band edge is M_e<|m|≤2M_e (the Hardy split
  in `hardy(npe)` per element). New key **`'zgap'`**: on inner elements, the residual content in modes M_in<|m|≤M_out. It is an
  out-of-space term, already in the band-edge sum (with M_e = M_in it is part of M_in<|m|≤2M_in), and is reported separately.
  The exterior band edge (E) at R uses M_out. `'zclamp'` = the §2 cut estimate (H³ norm of the cut seed part).
- **resid340 / trace232 / gal_core.diagnostics:** per-element M_e. Bands `m=a..b` are clipped to M_e per element. New key `'zone'`
  = {in: …, out: …}.
- **defect_dd:** dd evaluation per element at band M_e (grid 3/2·M_e). `load_xbar` handles the Z token (dense c, zeros).
  **dd_bounds:** per-element tail/Hardy bounds with M_e. The r_d interface needs no jump term (C² conforming), but assert
  |c[·,m,j]| = 0 exactly for inactive j. `b8_orbit.py` reads sizes only through `gal_core` and must accept Z (P10 checks).
  `gal_checks.dof_keys` tags `'zo'` for outer-only modes.

## 9. API (provide → consume)
| P | provides |
|---|---|
| P1 | NEW `gal_zone.py`: `ZoneLayout(basis, K, r_d, M_in, M_out)` → `.i_d` (node index), `.elem_M` (E,), `.act` (2M_out+1, n) bool, `.out_idx` (n_out,), `.n_out`, `.n_m(m)`, `.idx(m)`, `.pack(c)→(L,)`, `.unpack(v)→c`, `.x_len`, `.zone_of_point(r)→0/1`; `zone_bounds(basis,r_d)` |
| P2 | gal_core: `_env_zone()`, `_zone_tok(r_d,M_in,elems)`, `zone_args(tok)→(r_d,M_in)`, `zone_env(tok)`, `parse_size/size_str/size_meta/_core_for/check_meta` carry `zone`; gal_pc_par `cache_key`, `_ENV_IGNORE` |
| P3 | gal_core: `Core.zone` (ZoneLayout or None), `Core.momentum/residual` per zone (`zone=None` arg), `pack_x/unpack_x/x_len/residual` |
| P4 | gal_fourier: `fixS_mrows(K,M)`; gal_basis: `RadialBasis.node_index(r, tol)`, `.support(j)→(a,b)`, `.nodes` |
| P5 | gal_jac: compact `block(..., compact=True)`, zone apply; jcheck.py zone sizes |
| P6 | gal_pc/gal_pc_par/gal_pcmf: compact OseenPC, slab assembly, f32 LU+Woodbury, `pc_memory_gb` zone branch + `memory` CLI |
| P7 | gal_bc, gal_bc_k1patch, gal_dtn_k1, a313/dtnk0_313.py, a326/dtnk_326.py: M_out coverage, `tables` CLI estimate, assert trace dofs active |
| P8 | gal_newton (prolong_gal, radial_transfer, checkpoint IO), gal_seed_*.py, gal_dns (refusal), final300.sh, run_gal.sh |
| P9 | ../a350/def350.py, ../a339/resid340.py, ../a232/trace232.py, gal_core.diagnostics |
| P10 | defect_dd.py, dd_bounds.py, dd_tables.py, gal_checks.py, ../b8_orbit.py |

## 10. Ownership rules
Edit only your rows in §9; everything else is read-only. P2 and P3 share gal_core.py **by function** (P2: the size/env functions
listed; P3: `Core`, `pack_x`, `unpack_x`, `x_len`, `residual`; P9: `diagnostics`). P4 edits only the two new helpers. Work in
`gal/zone_work/P<i>/` staging copies of the whole file. Integration merges function bodies. Each piece owns `tests/test_zone_P<i>.py`
and appends one API.md section "ZONE P<i>". Pieces start from stubs of §9 signatures (P1 publishes `gal_zone.py` stub first; others mock it).

## 11. Acceptance tests (owner)
1. (P2) GAL_ZONE unset: size_str, x_len, PC cache_key, residual of a stored x, all existing tests **bit-identical**. Token round-trip;
   `~70` resolves to 72.5 on the production mesh; non-node r_d, M_out ≠ M, doc80, X+Z ⇒ ValueError.
2. (P1) act/n_out counts (production n_out = 252); the r_d vertex functions are inactive for M_in<|m|; pack∘unpack = id;
   x_len formula; reality and Fix(S) preserved by unpack.
3. (P3) Zone residual == single-zone M_out residual restricted to act (≤ 1e-13 rel) for a c with zeros on inactive entries; P_S
   equivariance 3e-16; product grids per zone match `dealias_sizes`.
4. (P5) **jcheck ≤ 1e-8** (Jacobian vs FD, zone on, k = 0, 1, K, incl. columns in the band crossing M_in).
5. (P6) GMRES its ≤ 1.2× single-zone at equal M_out on the tiny size. **Memory: `pc_memory_gb('8,14,400,8,L0,G8:4.5:40:11,Z72.5:192',
   mode='oseen', bm=1, dtype='f32')` + Krylov(restart 60) + 2 GB ≤ 55 GB**. Mocked 66 GB / 15 cores ⇒ guard holds, P·T ≤ 15.
6. (P7) Tables at M_out cover all trace rows (assert). Drag unchanged with zone on/off for a seed with zero content above M_in.
7. (P8) **Tiny two-zone orbit** (GAL_R=300, `6,10,24,2,G40:15,Z~60:12`, Re 65, seeded from the single-zone M=12 orbit) converges
   **quadratically** (|R| ratios ≥ squares over the last 3 steps) to ≤ 1e-10. single→zone→single round trip is exact. DNS with a zone exits 6.
8. (P9, **v2 Fix B**) def350 on the zone orbit runs; `'zgap'`, `'zclamp'` present; per-region numbers match P3 norms. def350 exports
   per element `M_e` and `B_edge` (‖·‖ over M_e<|m|≤2M_e). Band edge is judged **per element** by `a350/zone8_def350.py ZONE.json
   S_Min.json S_Mout.json` (three def350 jsons, same mesh/R/DtN convention): **(A, gated)** inner elements: zone/single(M_in) ≤ 3/2 (final test: one-sided — the zone is legitimately *better* inside r_d because the single-M_in orbit is globally less accurate; R=100: 0.53–0.80);
   outer elements: zone ≤ 1.5 × single(M_out). **(B, gated when non-empty)** on outer elements where M_out *resolves* (single-zone
   M_out edge/B_sm ≤ 0.1): single(M_in)/zone ≥ 10×. Empty set ⇒ N/A. The aggregate outer drop is reported only.
   *Why changed:* the old aggregate "≥10× at M_out = 2M_in" is unattainable whenever M_out itself does not resolve the far wake
   (tiny R=300: single-zone M=24 has edge/B_sm ≈ 1 on every outer element), so it measured M_out, not the zone code.
   Tiny result (2026-10-02, DtN off, s12/s24/z of ZONE_VERIFY): A PASS (inner 0.93–1.00, outer ≤ 1.19), B N/A, aggregate 1.6×.
   Production must show B non-empty and PASS.
   **Final test (2026-10-02):** demonstrated locally at R=100, `8,6,24,2,Z~10.04:12` vs converged single M=12 / M=24 (same env):
   A PASS, **B PASS on 2 resolved outer elements, gains 15.6× / 10.6×**, aggregate 2.1×. Production: single M_out=400 (96 GB) and
   even single M_in=192 (≈57 GB with Krylov) exceed 55 GB, so final300 step 8 judges `ZONE.json S_Min.json ZONE.json --res=0.05`
   (zone orbit = M_out reference on outer elements; at R=100 this selects exactly the same elements/gains). `ZONE8=proxy`
   (production default): S_Min = truncation of the zone orbit, reported only (conservative: 11.0×/7.2× vs 15.6×/10.6× at R=100);
   `ZONE8=full`: converged child M_in run, gated, needs ZONE8_CAP≈66 GB on the 71 GB cgroup.
9. (P10) dd residual agrees with float (1e-15 rel). dd_bounds with per-element M_e dominate sampled values. Inactive coefficients are
   exactly 0. b8_orbit runs on a zone x̄.
