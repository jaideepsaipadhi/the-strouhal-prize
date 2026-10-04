# ENRICH_SPEC — radial wave enrichment (binding contract, v90, 2026-10-02)

Origin: 02_LEAF_LEDGER v88 RESERVE IDEA. Use only if GAL_GRADE (e.g. 40,11) misses the per-region targets (351).
**Supersedes the v89 stub** in gal_basis/gal_core (real Re/Im functions, k-independent, `W` size token). The v89 code path stays
readable for old caches (`W…` tokens) but is frozen. New work uses the `X` token below. Nothing changes when GAL_ENRICH is unset:
every existing size string, x_len, cache key and test must be bit-identical.

## 0. Justification (phase error)
Street harmonic k behaves like e^{ik(Ωt − κ_1 x)}, x = r cosθ. Wake thin: |θ| ≲ 0.02 at r = 300, so
e^{iκ r cosθ} = e^{iκ r} e^{−iκ r θ²/2 + O(θ⁴)}, phase error κ r θ²/2 ≈ 0.44·300·(0.02)²/2 ≈ 0.03 rad. The residual slow
envelope is carried by the polynomial factor ⇒ the ansatz stays m-diagonal; per-m solver/PC/bc/defect_dd structure is unchanged.
Precedent: 323's slow+wave split, street k=1 error 1.5e-3 → 1e-12.

## 1. GAL_ENRICH format, defaults, enriched elements
`GAL_ENRICH="r_e,kappa1[,k:kappa_k ...][,w=minw]"`; unset/"0" = off. Each kappa is a Python complex literal (`0.42`, `0.42+0.01j`).
- κ_1 = kappa1; κ_k for k ≥ 2 = the listed `k:kappa_k`, else default **κ_k = k·κ_1**. κ_0: none. κ_{−k}: see §2.
- minw default 1.0 (wavelengths). Canonical size token: `Xr_e:k1[:k@kappa...][:wminw]` (repr floats; `@` separates k), produced
  only by `gal_core._enrich_tok`. String specs take the env default exactly like `G`; `X0` = explicitly off.
- Element e is enriched iff **a_e ≥ r_e AND h_e·Re κ_1/(2π) ≥ minw AND e ≠ lift element AND e ≠ last (edge) element AND p_e ≥ 6**.
  The set depends on κ_1 only (higher k have shorter wavelengths), so it is the same for all k. doc80 layouts: ValueError.

## 2. Enriched basis and dof ordering
Per harmonic k ≥ 1, element e enriched, bubble B_n (n = 0..p_e−6, the element's existing C² bubbles in ξ):
  `W_{k,e,n}(r) = exp(i κ_k (r − a_e)) · B_n(ξ(r))` — vanishes with 2 derivatives at both nodes (vertex/trace dofs untouched).
Harmonic −k uses `W_{−k,e,n} = conj(W_{k,e,n})`. Harmonic 0: the slots exist but are **inactive** (see below).
- **Radial index space is uniform in k:** `n = n_poly + n_enr`, n_enr = Σ_{e enriched}(p_e − 5). Indices 0..n_poly−1 are the
  existing polynomial dofs in their existing order. Enrichment slots are appended: for e ascending, n ascending:
  `j = n_poly + off_e + n`, recorded in `basis.enrich_idx[(e, n)]` and `basis.enr_slice` (contiguous). Slot j means W_{k,e,n} in
  harmonic k: the *function* is k-dependent, the *index* is not.
- k = 0 inactive slots: c[0, :, enr] ≡ 0; residual row R[0,:,enr] := c[0,:,enr] (identity); Jacobian/PC identity block.
  Costs (2M+1)·n_enr trivial dofs; keeps gf.pack/unpack, fixS_dim, x_len formula (`fixS_dim·n + 1`) unchanged.
- Reality: ψ real ⟺ c[−k,−m,j] = conj c[k,m,j] for ALL j (holds because φ_{−k,j} = conj φ_{k,j}). Fix(S)/make_real/P_S act on
  (k, m) only and never mix k ⇒ unchanged; gf.pack(c, −1) is used as is. Test functions: Hermitian pairing, row (k,m,i) is tested
  with conj(φ_{k,i}) ⇒ the e^{iκ_k r} of a mode-k residual cancels in its own row.
- `_pi_coef`: enrichment slots have φ, φ′, φ″ = 0 at r = 1, R ⇒ pa = pb = 0 there (assert, do not compute).

## 3. API (provide → consume). Shapes: nr radii, n radial dofs, K harmonics.
| piece | provides | contract |
|---|---|---|
| P1 basis | `RadialBasis(..., enrich=(r_e, kap_dict, minw))`, `kap_dict={k: complex}` k=1..K filled by caller; `b.n_poly, b.n_enr, b.enr_slice, b.enrich_idx, b.enr_elems` | v89 tuple-list form still accepted (legacy) |
| P1 | `b.eval(r, d=0, k=None)` → (nr, n) complex if k≠None; d = 0..4; k=None or 0 → enrichment columns 0 | d-th r-derivative incl. chain rule of e^{iκ(r−a)}; k<0 = conj(eval(r,d,−k)) |
| P1 | `b.eval_all(r, d)` → (K+1, nr, n) for k = 0..K (k=0 cols zero) | used by Core; one call per quad chunk |
| P2 quad | `gal_oscquad.nodes(e, a, b, p, kmax_eff)` → (ξ, w); `b.quad(npts)` uses it | exact for poly(2p+6)·e^{iωξ}, ω = 1.5·max|κ_k|·h_e (cubic term, 3κ_max/2·h); `qerr_bound(e)` → float, rigorous remainder for P10 |
| P3 spec | `_env_enrich()`, `_enrich_tok(parts)`, `enrich_args(tok)` → (r_e, kap_dict, minw); parse_size/size_str/size_meta/make_basis/_core_for carry `enrich` | `X` token; cache key changes iff enrichment on; `gal_pc_par.cache_key` hashes tok; GAL_PC_THREADS, GAL_PC_CORES added to `_ENV_IGNORE` |
| P4 residual | `Core.test_fields(r, k)`, `Core.fields(c, r)` (per-k eval), `Core.momentum`, `Core.residual` (k=0 identity rows), `Core.enr_mask` (K+1, n) bool | pack_x/unpack_x/x_len unchanged in form |
| P5 Jacobian | `gal_jac` apply / k-blocks use `Core.eval_all`; block (k,m) is n×n with k-dependent entries; k=0 enr = I | bordering, Lemma B unchanged |
| P6 PC | per-k Oseen blocks with k-dependent basis; **multithreaded workers** (below) | `pc_memory_gb` uses `Core.n` (incl. n_enr) |
| P7 bc | gal_bc rows unchanged (trace dofs untouched); assert enrichment columns of border rows are 0 | forces/drag: enr contributes via fields only |
| P8 seed | `prolong_gal(x, from, to)`: poly→enriched = exact embedding (enr coeffs 0); `radial_transfer` enriched→any: per-k L² projection with `b.eval(·,·,k)`; checkpoints store size_meta with `X` token | check_meta refuses mismatched tok |
| P9 diag | def350, resid340, trace232, `gal_core.diagnostics` evaluate with `eval(r,d,k)`; add key `'enr'` (sub-norm on enrichment rows) | per-element keys unchanged |
| P10 cert | defect_dd/dd_bounds: dd evaluation of exp(iκ(r−a)) (dd exp/sincos, complex κ), quad remainder via `qerr_bound`; dd_bounds per-element sup bounds for W and derivatives | hook `cert_enrich_bounds(basis)` → dict e → (sup|W^{(d)}|, d=0..4) |

**PC threads (P6):** `GAL_PC_THREADS=T` per worker (alias of GAL_PC_PROCS_THREADS; new name wins), `GAL_PC_CORES` default
`len(os.sched_getaffinity(0))`. Guard: choose P, T maximising P·T ≤ cores, P ≤ K+1, s.t.
`RSS_parent + lu + wood + work + P·(asm + lu/(K+1) + ovh + T·thr_gb) ≤ 0.85·memcap`, thr_gb = env GAL_PC_THR_GB (default 0.25,
BLAS/SuperLU workspace per thread). Prefer larger P first; leftover cores go to T = ⌊cores/P⌋. Target: 15 cores used within 66 GB
(e.g. P=5,T=3 at the production size). Log the table line as now. P, T change speed only; cache keys never include them.

## 4. File ownership (edit only your rows; others read-only)
| P | files / functions |
|---|---|
| P1 | gal_basis.py: RadialBasis.__init__ enrich block, eval, eval_all, eval_coeffs, project |
| P2 | NEW gal_oscquad.py; gal_basis.RadialBasis.quad body only |
| P3 | gal_core.py: _env_enrich, _enrich_tok, enrich_args, parse_size, size_str, size_meta, make_basis, _core_for, check_meta; gal_pc_par.py: _ENV_IGNORE, cache_key; API.md SIZE SPEC row |
| P4 | gal_core.py: Core (all methods), residual, pack_x/unpack_x, x_len |
| P5 | gal_jac.py, jcheck.py |
| P6 | gal_pc.py, gal_pc_par.py (all except P3's two items), gal_pcmf.py |
| P7 | gal_bc.py, gal_bc_k1patch.py, gal_dtn_k1.py |
| P8 | gal_newton.py (prolong_gal, radial_transfer, checkpoint IO), gal_seed_*.py |
| P9 | ../a350/def350.py, ../a339/resid340.py, ../a232/trace232.py, gal_core.diagnostics (function only) |
| P10 | defect_dd.py, dd_bounds.py, dd_tables.py, gal_checks.py |
Each piece owns `tests/test_enrich_P<i>.py`. Shared docs: append one section to API.md under your piece; nobody else edits it.

## 5. Acceptance tests (all must pass; listed owner)
1. (P3) GAL_ENRICH unset: size_str, x_len, PC cache_key, all existing tests bit-identical. Token round-trip incl. complex κ, `k@` list, w=.
2. (P1) Enriched elements = rule of §1 on GAL_GRADE=40,11, R=300, κ_1=0.42; lift/edge never enriched; W C² at nodes (|W^{(d)}| < 1e-13, d≤2).
3. (P1) eval derivs vs complex-step/FD (rel 1e-9); eval(r,d,−k) == conj(eval(r,d,k)); k=0 enr cols zero.
4. (P2) quadrature of e^{iωξ}ξ^q vs closed form, rel ≤ 1e-14 up to ω = 1.5κ_max h; qerr_bound ≥ observed error.
5. (P1/P4) projection of e^{iκ_1 r}·smooth envelope on far elements: error ≤ 1e-10 with enrichment vs ≥ 1e-4 without (same p).
6. (P4) reality: residual of a real-ψ state satisfies R[−k,−m] = conj R[k,m]; P_S invariance preserved; k=0 enr rows = c.
7. (P4) zero enrichment coefficients ⇒ residual equals the non-enriched residual on the poly rows (≤ 1e-13 rel).
8. (P5) Jacobian vs FD of residual (rel 1e-7) incl. enr columns, k = 0,1,K.
9. (P6) PC on enriched size: GMRES iteration count ≤ 1.2× non-enriched; P·T ≤ cores; guard never exceeds 0.85·memcap (mocked memcap 66 GB, 15 cores ⇒ P·T = 15).
10. (P7) border rows: enr columns exactly 0; drag unchanged for zero enr coeffs.
11. (P8) prolong poly→enriched then residual identical; enriched→enriched different r_e: projection error reported, ≤ 1e-8 on smooth seed.
12. (P9) diagnostics run on enriched x; `'enr'` key present; per-region numbers match P4 residual norms.
13. (P10) dd evaluation of W agrees with float to 1e-15 rel; dd_bounds sup bounds dominate sampled values (10⁴ pts/element).
14. (integration, P8 owner) GAL_GRADE=40,11 + GAL_ENRICH=r_e,κ_1 smoke Newton on small M,K converges; street k=1 far-region residual drops vs graded-only.

## v91 changes (integration, 2026-10-02) — SUPERSEDE §§1–2 where they conflict
(a) **Partition-of-unity enrichment, global phase.** Enrichment functions are `g_k(r)·N(r)`, `g_k = exp(iκ_k (r − r0))`,
    `r0 = r_e` (one constant anchor for the whole region — a global phase; NOT e^{iκ(r−a_e)} per element), N = every local
    shape function of an enriched element:
    - bubbles B_n of element e (per element), capped by nb (see (b));
    - vertex functions N_{i,q}, q=0..2, at vertices i INTERIOR to the enriched region (elements i−1 and i both enriched):
      ONE shared slot per (i,q), C² across the node (`basis.enrich_vidx[(i,q)]`);
    - region-boundary vertices (inner vertex at/after r_e, the vertex to the unenriched edge/lift element): **ramp**
      `(g_k − T2_{r_i}[g_k])·N_{i,q}|_e`, T2 = 2nd-order Taylor polynomial of g_k at r_i ⇒ vanishes with 2 derivatives at r_i,
      supported on the enriched side only (`basis.enrich_ridx[(i,q)]`). Vertex/trace dofs, the inner continuity and the
      unenriched neighbours are untouched; trace rows' enrichment columns are exactly 0 (P7 asserts; trace node never enriched).
    Slot order (contiguous `enr_slice` after n_poly): for enriched e ascending: [shared left vertex (3) | left ramp (3)],
    bubbles n < nb, [right ramp (3) if e+1 unenriched]. Per-element description `basis.enr_local[e] = [(j, spec)]`,
    spec ∈ {('B', n), ('H', xi-coeffs), ('R', xi-coeffs, r_i)}; `basis.enr_r0`. Index space still uniform in k; k=0 inactive;
    k<0 = conj. P2 quadrature unchanged (the phase anchor does not change frequencies). P10 sup bounds / dd evaluation take
    `spec` and `r0` (ramp bound: Taylor remainder |G^{(m)}| ≤ sup|g| |κ|³ h^{3−m}/(3−m)!).
    Measured (h=25, p=10, lift, e^{iκr}·smooth envelope): poly 2e-3 → PU all bubbles ~1e-12, PU nb=0 ~4e-9 (P1 test 5 now
    passes in its original generic form).
(b) **Conditioning / stable option.** Gram of poly + g·N is near singular (cond 1e14–1e16, column-scaled): the high bubbles
    times g lie almost in the polynomial span; Newton on such a size stalls (GMRES/LU lose the near-null directions).
    - `nb` = max enrichment bubbles per element: env `b=N|all`, token `:bN|:ball`, **default nb = 0** (omitted from the
      token). nb=0 measured cond ~1e9–1e11 and enriched Newton smoke converges quadratically; nb=all stalls.
      Accuracy at production geometry (h=30, p=12, κ=0.42): poly 2.6e-4; nb=0 3.9e-8; nb=1 2.8e-9; nb=2 2.7e-10; all 9e-13.
      **Fix B (2026-10-02) correction — re-measured (ENRICH_VERIFY check 3), h=30, p=12: poly 1.3e-3, nb=0 2.3e-7, nb=1
      2.1e-8, nb=2 2.4e-9, all 5.9e-12; h=30, p=10: poly 1.6e-2, nb=0 1.9e-6, nb=1 2.2e-7, nb=2 2.7e-8, all 2.5e-10.** The
      3.9e-8 above is not reproduced; ~1e-8 needs nb ≥ 1. The "nb=0 Newton converges quadratically" claim holds only for
      the Re=10 manufactured smoke, NOT for the R=300 tiny orbit (ENRICH_VERIFY check 4, Fix B).
    - `minw` (w=) still removes elements narrower than minw wavelengths (e.g. w=0.7); it does NOT cure (b) on wide elements.
    - `RadialBasis.project(f, k=k)` is weighted least squares (lstsq); `stable=True` = column-scaled truncated-SVD lstsq
      (rcond default 1e-13, minimum-norm coefficients).
    `enrich_args(tok)` keeps its 3-tuple; `gal_core.enrich_nb(tok)`; make_basis passes `(r_e, kap, minw, nb)`;
    `gal_core.enrich_env(tok)` gives the GAL_ENRICH string reproducing tok (def350 uses it to adopt checkpoint meta).
(c) **Sign.** Width rule uses |Re κ_1| (basis, P10 kappa.py); `_enrich_tok` accepts Re κ_1 < 0 (only ≠ 0 required).
    Harmonic k needs Re κ_k < 0 in the e^{ikτ} convention.
(d) **κ_k list (rigid street).** [Fix B WARNING: a rigidly translating street f(x − ct) has κ_k = k·κ_1, not a k-independent
    rate. On the resolved tiny orbit (6,10,24,2,G40:15, Re 65) the measured downstream phase rates are κ_1 ≈ −0.50, κ_2 ≈ −0.975
    ≈ 2κ_1 (r = 60–140). Check whether phase358's θ_k is already divided by k before trusting the list below.] R300 phase358: θ_k = −0.396 (k=1), −0.446, −0.441, −0.435, −0.441, −0.465, −0.442,
    −0.445 (k=2..8): same downstream phase rate for all k ⇒ give the k-list, NOT the k·κ_1 default. Production:
    `GAL_ENRICH="40,-0.396,2:-0.446,3:-0.441,4:-0.435,5:-0.441,6:-0.465,7:-0.442,8:-0.445"` with `GAL_GRADE=40,30`
    (far elements ≈30 wide ≈ 2 wavelengths; enrichment does the work). `kappa.MEASURED_R300`, `kappa.PROD_GAL_ENRICH`.
(e) PC guard picks P=3, T=5 at production (kept). GAL_PC_THR_GB, GAL_PC_THREADS, GAL_PC_CORES are in `_ENV_IGNORE`.
Also fixed: P2 quadrature rule record is per basis (`basis.qrec[e]`); P10 `enrich_qerr(basis, e)` uses it (the
module-global `_REC[e]` could belong to another basis). gal_checks.dof_keys tags enrichment slots ('xb'/'xv'/'xr').
