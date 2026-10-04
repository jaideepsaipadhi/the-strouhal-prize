# scripts/gal — shared contract

## Unknown
ψ(t,r,θ) = Σ_{k=-K..K} Σ_{m=-M..M} Σ_{j<n} c[k,m,j] e^{ikτ} e^{imθ} φ_j(r),  τ = Ωt, ω = −Δψ.
F(ψ,Ω) = Ω∂_τΔψ + J(ψ,Δψ) − νΔ²ψ = 0, ν = 2/65 (Re = 65, unit cylinder), r ∈ [1,100].
Uniform flow at infinity / r=100 data: gal_bc.py (lift + far field). Galerkin test = Stokes pairing ⟨F, Δ(e^{ikτ}e^{imθ}φ_i)⟩ (see 72_PAIRING.md); each module documents its exact weak form.

## SIZE SPEC (canonical; owner gal_core, 2026-09-28 — ALL modules must use it; fixes REVIEW2 B1)
One string names the radial layout, the lift flag and (M, K). `gal_core.parse_size / size_str / size_meta / make_basis(size) /
_core_for / x_len / check_meta` are the only implementation; do not re-parse with `int()` of every token.
| form | basis | n_radial (/(k,m)) |
|---|---|---|
| `E,p,M,K` | `uniform_geometric(E)`, degree p; lift = env `GAL_LIFT` (legacy, default 0) | e.g. 16,10 → 129 |
| `E,p,M,K,L0` / `E,p,M,K,L1` | same, explicit lift flag (L1 = thin [100−1/128,100] quintic) | 16,10,…,L1 → 132 |
| `doc80,M,K,L0` / `doc80,M,K,L1` | `RadialBasis.from_layout('doc80', delta=None / 1/128)` (production nodes, p 5..64) | 1449 / 1452 |
| `doc80_small,M,K,Lx` | same nodes, p 5..8 (tests) | 142 / 145 |
- Bare `doc80,M,K` (no L) = **L1** (the layout definition incl. lift; what gal_pc `doc80,M,K` meant). A 5th plain integer
  (gal_newton `nf`) is accepted and ignored. Dicts `{elems,p,M,K[,nf,layout,lift,spec]}` and their JSON are accepted.
- `size_str` canonical: uniform with lift == env → `E,p,M,K` (unchanged legacy key); uniform otherwise → `E,p,M,K,Lx`;
  doc80 layouts → **always** `doc80[_small],M,K,Lx`. `parse_size(...)` → dict(layout, elems, p, M, K, lift, nf); for doc80
  layouts `elems = -1`, `p = 64 / 8` (max degree) so an old reader doing `make_basis(meta.size.elems, meta.size.p)` fails
  loudly instead of building the uniform mesh.
- `unpack_x(x, size)` now **raises ValueError** unless `len(x) == fixS_dim(K,M)·n + 1` (no silent reshape).
  `x_len(size)`; `reset_state()` clears `_CACHE`/`PHASE_REF` (set_re also drops Cores of other Re); `check_meta(meta, size)` raises on spec or `n_radial` mismatch. `set_re(Re)` (Core built with `nu=NU` at
  call time; gal_newton.set_re delegates to it, so no monkeypatched `_core_for` any more).
- **Output meta (gal_dns, and what gal_seed_* should write):** `meta['size'] = gal_core.size_meta(spec)` (dict incl.
  `spec`), `meta['size_spec'] = spec` (string), `meta['n_radial']`, `meta['lift']`, `meta['Re']`.
- **ACTION for gal_newton / gal_pc / gal_checks / run_gal.sh (other agent):** (1) `gal_newton.parse_size` does
  `int()` on every token → replace by `gal_core.parse_size` (or accept `layout` keys); compare seed vs `--size` with
  `gal_core.size_str(meta['size']) == gal_core.size_str(a.size)` (not dict equality — meta dicts carry extra keys) and call
  `gal_core.check_meta(meta, size)` before Newton (B1: refuse `n_radial != Core.n`). `prolong_gal` already works (it goes
  through `gc.size_str/_core_for/unpack_x`). (2) gal_pc `_parse/_nj` treat any `doc80…` as lift + full doc80:
  use `gal_core.make_basis(size).n` (L0 = 1449, doc80_small = 142/145). (3) run_gal.sh: a doc80 x̄ is addressed as
  `doc80,M,K,L0` (default DNS output, see gal_dns) — never `28,64,M,K`. (4) gal_dns exit codes: 2 not saturated,
  6 input/resume mismatch, **7 signal (was 3)**, **9 DNS worker died/hung** — 7 and 9 have a valid checkpoint: rerun resumes.
  (5) The DNS verify line now also prints `scaled |R_j/||Ay_j|||` (basis-independent) and, on a lift basis, `lift
  element rows` vs `other rows`; the `|R| total` line format is unchanged.

## gal_basis.py — `RadialBasis(elems, p)`  (owner: basis agent)
- `elems`: contiguous list of (a,b) covering [1,100]; `p`: int or per-element list, **p ≥ 5**. Helper `uniform_geometric(n_elems, R=100, ratio=None)` gives a mesh graded toward r=1.
- Space: global C² piecewise polynomials of degree p_e on element e.
  - vertex dofs: quintic Hermite shapes, 3 per node (q=0,1,2 ↔ ψ, ψ_r, ψ_rr), scaled so the coefficient of dof (node i, q) equals `hnode[i]**q · ψ^{(q)}(x_i)` (hnode = min adjacent element length). Dict `vertex_idx[(i,q)] -> j`.
  - bubbles: (1−ξ²)³·P̂_n^{(3,3)}(ξ), n=0..p_e−6, P̂ normalised in L²((1−ξ²)³). Evaluated via Jacobi derivative formula (stable to high p).
  - **r=1: ψ=ψ_r=0 built in** (dofs (0,0),(0,1) absent; ψ_rr(1) dof present).
  - **r=100 traces**: `trace_idx` = [j_ψ, j_ψr, j_ψrr] (only those three dofs are nonzero at r=100, in value/d1/d2 resp.). Physical trace ψ^{(q)}(100) = c[trace_idx[q]] / `trace_scale[q]`. `interior_idx` = the rest. gal_bc.py owns the trace dofs.
- `.n` total dofs (incl. traces); `.nodes`, `.h`, `.hnode`, `.deg` (=max p).
- `.eval(r, d)` → dense (len(r), n) of d-th r-derivative, d=0..4 (piecewise; at a node the right element is used, last element at r=100; d≤2 continuous).
- `.eval_coeffs(c, r, d)` = eval(r,d) @ c (c may be (n,) or (n,…)).
- `.quad(npts=None)` → (r_q, w_q), Gauss–Legendre per element, exact for polynomials in r of degree ≤ 2·npts−1; default npts = max p + 3.
- `.stiff(ops, npts=None)` → dict {(a,d1,d2): scipy csr (n×n)} with M_ij = ∫₁^100 r^a φ_i^{(d1)} φ_j^{(d2)} dr. Exact for integer a ≥ 0 with a ≤ 5 at default npts (pass larger npts for bigger a); negative a is a (spectrally converging) quadrature approximation — pass larger npts or do interval rigour separately.
- **Lift element (66 §4.2):** `RadialBasis(elems, p, lift_delta=None, lift_p=5, node_scale='auto')`. With `lift_delta=δ` the last element is split at 100−δ; [100−δ,100] gets degree `lift_p` (5 ⇒ no bubbles) and owns the trace dofs. Attributes `.lift_elem`, `.delta`, `.lift_idx` (= trace_idx; empty without lift), `.bubble_idx[(e,n)] -> j`. `node_scale`: 'min' (old), 'max', 'auto' (= min unless adjacent h differ >4×, then max; unchanged for existing meshes).
- **`RadialBasis.from_layout('doc80', delta=1/128, lift_p=5, scale=1.0, dyadic=10)`**: 80 §3.4 28-element layout (p per table, nodes rounded to 2^-10) + lift ⇒ 29 elements, n = 1452 dofs/(k,m). `'doc80_small'` = same nodes, p scaled ×1/8 (p 5–8, n = 145) for tests. `gal_basis.DOC80_M = 603` (global M, all elements).
- `uniform_geometric` now sets endpoints exactly to 1 and R.
- `.mass(a=1)` = stiff[(a,0,0)].  `.elem_of(j)` owning element (vertex dof → element to its right; last node → last element).  `.project(f)` L²(r dr) projection (all dofs).

## Tests (scripts/gal/tests/test_basis.py, ~40 s incl. lift/doc80 tests; `python3 scripts/gal/tests/test_basis.py`)
C² continuity (jumps < 1e-8 rel), BCs/traces, quadrature exactness to degree 2npts−1, symmetry, conditioning, approximation, FD derivative check.
Jacobi-scaled condition numbers (10 geometric elems): H²-stiffness(r dr, interior) ≈ 1.5e3 flat in p=5..20; mass(r dr) 1.3e3 (p=5) → 8.6e8 (p=20) (p^~6 growth, inherent to C² bubbles in L²).
Approximation, H²-LSQ fit, rel. max errors of d0..d4 at p=18: (r−1)²e^{−r/8}/r → 5e-14…6e-9; boundary layer 400(r−1)²e^{−20(r−1)} (mesh ratio 2.4) → 3e-12…2e-8.

## gal_fourier.py — (other agent) padded 3/2-rule (τ,θ) products, Fix(S) symmetry maps. Document here.

## gal_newton (Newton–Krylov driver + Re continuation; owner: newton; v25)  [tests: `python3 tests/test_newton.py` (~15–70 s, 15 tests)]

**v26 (2026-09-28, REVIEW2 fixes)** — (1) **DtN Ω-anchor frozen for the final-Re solve** (`--dtn-anchor auto|grid|<Ω_a>`,
default auto = `gal_bc.dtn_anchor(Ω_seed)`, lazily at the first final-Re iterate under continuation, the checkpoint's
value on resume; mismatch → exit 6). Recorded as `meta.dtn_anchor`; gal_checks re-freezes it from meta. New gal_bc API:
`set_dtn_anchor(Oa|None)`, `get_dtn_anchor()`, env `GAL_DTN_ANCHOR`; `_ExactBasis` memo key now includes the anchor.
With it the residual is smooth in Ω (no cell-edge jumps; Ω-column FD valid). Certificate/defect_dd must call
`gal_bc.set_dtn_anchor(meta['dtn_anchor'])` before evaluating. (2) `set_re` no longer patches `Core.__init__.__defaults__`:
delegates to `gal_core.set_re` if present; else sets RE/NU, prunes `_CACHE`, and (legacy gal_core only) replaces
`_core_for` with one passing `nu=NU` explicitly. (3) `krylov_bytes(n, restart, defl_k) = 8n(restart+13+4k)`; CLI
pre-flight exits 3 if Krylov alone > guard headroom; PC budget uses the real `defl_k` and raises MemoryCapExceeded
(exit 3, not 4) when ≤ 0; `mg.check` before every PC refresh. (4) threadpoolctl missing → logged; env vars set before
numpy import suffice. (5) checkpoint tmp name has the pid; directory fsync after rename. Tests: `_isolated(Re)`
context (explicit set_re, clears `_CACHE`/`PHASE_REF`, pops GAL_PC_MODE/BM/PC/MMS, unfreezes anchor) around the real
Galerkin test; `test_krylov_budget_and_anchor`; test_set_re asserts Core defaults untouched.
**SIZE SPEC adoption (v26):** `gal_newton.parse_size` = `gal_core.parse_size` (+ legacy `nf`); seed/checkpoint sizes are
compared by `same_size` (= `gal_core.size_str` equality); `gal_core.check_meta` is run on the seed (B1: n_radial ≠ Core.n →
exit 6) and `len(x) == gal_core.x_len(size)` is enforced; output meta carries `size` (= `gal_core.size_meta`), `size_spec`,
`n_radial`. `set_re` = `gal_core.set_re` (required). gal_pc `_parse/_nj` go through `gal_core.parse_size/size_str/make_basis`
(doc80 L1 1452, L0 1449). gal_checks `size_of` = `gal_core.size_str`; the probe refines doc80* in (M, K) only.

**v25 (2026-09-28) — DNS-seed polishing works (16,10,48,K=8 and K=16 to |R| ≈ 5e-11).**
- **GMRES stall diagnosed:** not loss of orthogonality and not the closure rows — `restart=60`. With the oseen (time-mean) PC,
  J P has ~100–150 outlying eigenvalues (the dropped harmonic coupling); unrestarted GMRES plateaus (rel 0.97 → 0.44 over
  the first 60–120 its) and then converges superlinearly (×0.4 per 10 its: 1e-2 @140, 1e-4 @185, 4e-6 @220 at K=8).
  Restarting at 60 throws the plateau away every cycle ⇒ the old 477-its stall.
- **Fix:** own right-preconditioned GMRES `gmres_defl(Aop, b, rtol, restart, maxiter, defl, callback)` (CGS2
  re-orthogonalisation, Givens, lstsq fallback if singular) + **recycled right deflation** `Deflation(kmax)`:
  D = I + Z(T⁻¹−I)Zᵀ from harmonic Ritz vectors (score |θ−1|+|1/θ−1|) of every Arnoldi cycle, merged with the stored
  (Z, Y≈JPZ) (stale Y allowed: D is a PC); persists across Newton steps, reset on PC refresh. Synthetic test (60 outliers,
  GMRES(40)): 1986 its → 73, recycled solves 13. On the real problem the gain is modest (restart 300 does the main work):
  119→126 its while η tightens 8e-3→6e-4. Defaults now **restart 300, maxiter 1200, `--defl-k 60`** (memory
  8n(restart+13+4k)). GMRES progress line every 50 its; status line adds `defl=`.
- PC refresh on "over budget" only when GMRES misses η (budget = maxiter); a FRESH PC (age 0) with rel < 0.5 is not
  rebuilt (the rebuild cannot help). MemGuard cap also ≤ MemTotal when no cgroup limit (the box has 7.7 GB, the CLI
  default 71 GB was meaningless). On resume the EW η is restored from the checkpoint.
- **Measured (2-core box, shared with DNS runs ⇒ times ×1.5–3):**
  - K=8 from DNS `s2k8.npz` (`/root/cyl/dnsval/pol_k8.{npz,log}`): |R| 7.8e-2 → 4.4e-2 (λ=½, 109 its) → 3.2e-2 (λ=½, 57)
    → 1.5e-2 (47) → 4.4e-3 (89) → 3.0e-4 (83) → 1.2e-6 (148) → **5.0e-11** (207); PC build 60 s idle / 626 s contended,
    ~2 s/GMRES it idle; RSS 2.1 GB. Ω = 0.4414354323 (St 0.14051326), C_d 1.390854.
  - K=16 (`pol_k16.{npz,log}`): seed = K=8 root prolonged (gal_newton prolongs automatically when seed meta.size differs):
    |R| 2.2e-1 → 1.9e-2 (9 its) → 1.1e-4 (42) → 1.1e-5 (38) → 8.3e-8 (119) → **4.8e-11** (126); ≈19 min incl. two PC
    builds (114–122 s); ~2.6 s/GMRES it; RSS 3.9 GB. Ω = 0.4414354656, St 0.14051327, C_d 1.390854.
  - **K=16 directly from the DNS seed does NOT work** (`dns_seed_k16_direction.log`): |R| = 2.5e-3 is all |k|=1 trace,
    but the root is 0.23 away in coefficient norm (far-wake k=1 correction, growing element by element to r = 100 —
    the same correction the K=8 Newton made, |Δc_1| = 0.31); Newton direction d (163 its to η=0.1) has quadratic
    remainder |R(x+d)−R−Jd| = 0.13 ≫ |R| (in the near wake, el 5–9) ⇒ Armijo λ = 1/16 per step. Not a PC defect.
    **Recipe: DNS → Newton at K=8 → `--seed pol_k8.npz --size …,16`.** (A DNS with the k-dependent row-B closure
    would remove the far-wake mismatch at its source.)

`newton_krylov(prob, x0, tol, maxit, checkpoint=path, meta=dict, ck_arrays=dict, memguard=MemGuard(cap_gb), start_it=0,
deadline=None, pc_max_age=8, max_step_rel=None, ls_max=12, status_file=None) -> (x, info)`
- **Layout = gal_core's:** x = [gf.pack(c, −1).ravel(), Ω] (Fix(S)-packed real, Ω LAST). Sizes 'E,p,M,K' or `parse_size` dicts.
- `load_galerkin_problem(size, memguard=None)` → `Problem(residual, jac, make_pc, diagnostics, drag)` at the CURRENT
  `gal_core.RE`. Env `GAL_MMS=x*.npz`: residual shift R(x) − R(x*).
- **Preconditioner (REFEREE v22 blocker fixed):** `make_pc_hook` calls `gal_pc.make_pc(x, size, memcap_gb=… | memcap=bytes)`
  (whichever the signature has) with budget min(GAL_PC_CAP_GB [40], guard headroom − GMRES workspace 8n(restart+12)).
  **Identity is OPT-IN ONLY (`GAL_PC=none`, announced in the log).** make_pc missing or raising (e.g. MemoryError "no plan
  under cap") → `PCUnavailable` → CLI exit 4. No silent fallback.
- Right-preconditioned GMRES (v25: own `gmres_defl`, restart 300, ≤1200 its, recycled deflation); Eisenstat–Walker choice 2 (γ=0.9, α=2, η∈[1e-10, 0.5], no oversolve
  past tol); Armijo backtracking (≤`ls_max` halvings, optional trust cap |λd| ≤ `max_step_rel`·max(|x|,1)).
  **PC refresh policy:** (i) GMRES fails / >200 its / misses η → refresh + 1 retry; (ii) every `pc_max_age` accepted steps;
  (iii) after a damped step (λ<¼); (iv) failed line search → refresh, η/10, one retry, then `NewtonStall`.
- **One status line per iteration** (also written atomically to `<out>.status`):
  `[Re=65 it 3] |R|=… k0=… k1=… k2=… k3-5=… k6-10=… k11-20=… k21-K=… ph=… Om=… St=… Cd=… lam=… gmres=… eta=… pc=<event>:<age> dt=…s rss=…G mem=…G`
  (k-bands = quadrature sums of `gal_core.diagnostics` k=|k|, computed on the unpacked Hermitian R, so ≠ packed |R|;
  rss = own VmRSS, mem = cgroup working set). `--verbose-diag` adds every diagnostics entry.
- **Memory guard** `MemGuard(cap_gb, frac=0.9)`: cap = min(--memcap, `/sys/fs/cgroup/memory.max` [v1 limit_in_bytes]);
  usage = memory.current − inactive_file (page cache not counted), ≥ own RSS. Checked before each step, every 20 GMRES
  its and after each GMRES → `MemoryCapExceeded` (last accepted iterate already checkpointed) → exit 3.
- **Checkpoint** after every ACCEPTED step: `save_checkpoint` writes `.tmp.npz`, fsync, `os.replace` (atomic). npz =
  {x, meta(json: size, Re, Re_start, Re_target, it, res, hist, eta, cont), xref (phase reference), xs_x_conv/xs_x_prev
  (continuation)}. `load_checkpoint(path, arrays=False)`. Stall → also `<out>.stall.npz`.
- **Continuation** `continuation(solve, x0, re0, re1, h0, hmin, grow=1.5, state, on_state)`: natural parameter, secant
  predictor from the last two converged states, **step halving on failure** (stall or maxit), regrowth ×1.5 (≤h0) after
  successes, `ContinuationFailed` when h < hmin or the START Re fails. Intermediate Re solved to `--cont-tol` (1e3·tol),
  the final Re to `--tol`. Each converged Re saved to `<out stem>.Re<Re>.npz`. Phase ref reset to the predictor at each
  new Re. `set_re(Re)`: in-process Re switch (gal_core.RE/NU, Core default ν, drops stale Cores; gal_jac/gal_bc read core.ν;
  tested equal to a Core built with ν = 2/Re).
- **Prolongation** `prolong_gal(x, src, dst)`: unpack → `gf.resize` (k, m pad/truncate) → `radial_transfer(b1,b2)` → P_S →
  pack; Ω kept. Same nodes (p changes, incl. per-element p): exact hierarchical embedding. **Measured (test, smooth clamped
  wake-like profile):** doc80_small → doc80 (n 145 → 1452) exact to 2e-16 / 9e-16 / 5e-15 in ψ, ψ′, ψ″; E change
  (C² weighted LSQ on dst Gauss points): 16,10 → 28,14 transfer error 1.6e-10, 16,10 → doc80 nodes 2.4e-11, both below
  the source's own approximation error 7.2e-10 (transfer adds nothing visible). NOTE: gal_core size strings always use
  `uniform_geometric(E)`; the doc80 layout (`RadialBasis.from_layout`) is NOT reachable through 'E,p,M,K' — SIZE3
  "28,64,603,25" in run_gal.sh is 28 uniform-geometric elements at p = 64, not doc80's nodes/per-element p.
- **CLI:** `GAL_RE=65 python3 gal_newton.py --seed s.npz --size E,p,M,K --out o.npz [--maxit N (per Re)] [--tol]
  [--memcap GB] [--memfrac] [--re-start Re0 --re-step 5 --re-hmin 0.25 --cont-tol] [--threads N] [--max-hours H]
  [--pc-max-age 8] [--max-step-rel f] [--ls-max 12] [--gmres-restart 300 --gmres-maxiter 1200 --defl-k 60] [--verbose-diag]`.
  Target Re = GAL_RE; start Re = --re-start, else seed meta.Re, else GAL_RE (then no continuation).
  Threads: `--threads`/`GAL_THREADS` set OMP/OpenBLAS/MKL vars before numpy import (+ threadpoolctl).
  Resume: rerun the SAME command; refuses (exit 6) on size or target-Re mismatch; an already `converged_final` out is a no-op.
  SIGTERM/SIGINT/SIGHUP → exit 7 with checkpoint intact (tested).
  **Exit codes: 0 converged, 1 maxit, 2 stall, 3 memory guard, 4 preconditioner unavailable, 5 continuation failed,
  6 bad input/refuse to resume, 7 signal, 8 wall-time.** (run_gal.sh v2 maps every code r to its own exit 20+r.)
- Tests: stand-in (quadratic, status line + age refresh, checkpoint/resume, memguard incl. cgroup min, walltime, stall,
  continuation halving 55→52.5→51.25 + resume from saved state + fatal start failure, CLI refusal exit 6); real layout
  (`prolong_gal` round trip + pointwise equality; radial layouts above; `set_re`); **real run** E=3,p=6,M=6,K=1, Re=10,
  real gal_pc, residual-shift MMS: 9.4 → 8.7e-2 → 1.5e-2 → 2.9e-4 → 3.8e-8 → 1.3e-11 (rates on the tail excluding steps
  landing below 1e-9, per REFEREE v22); opt-in identity / PCUnavailable; CLI end-to-end (MMS, SIGTERM → exit 7 → resume → 0 → no-op).
- **Unshifted (true-residual) runs, Re=65, real gal_pc (2026-09-28, NOT converged):** (a) run_gal seed 6,8,8,2
  (|R|₀ = 7.4e3) and prolonged to 4,8,6,2 (5.4e2): full steps rejected, λ ~ 1e-2…1e-3, |R| −1%/it; (b) orbit65_N24
  projected by gal_seed_spec at 4,8,6,2: |R|₀ = 1.0e4, C_d = 18.7 (nonphysical), GMRES solves to 4e-4 but |d| = 4|x| and
  no descent even with trust cap 0.5 and 16 halvings. The linear algebra is fine; the seeds are not in a Newton basin at
  these sizes (seed/residual consistency is upstream: gal_seed_*). No converged true-residual orbit exists yet to
  start a continuation from.

## gal_fourier.py — (τ,θ) Fourier layer  [tests: `python3 tests/test_fourier.py` (~15 s; `--no-big` skips timing)]
Arrays `c` shaped `(2K+1, 2M+1, *rest)`, index `[k+K, m+M, ...]`; `rest` = any radial dim (coeffs or quadrature nodes). Real field ⇔ `c[-k,-m]=conj c[k,m]`.
- `dims(c)->(K,M)`, `kvec(K)`, `mvec(M)`, `resize(c,K2,M2)` (pad/truncate), `make_real(c)`, `realness_defect(c)`.
- `d_tau(c, Omega=1)` (×ikΩ), `d_theta(c)` (×im).
- `to_grid(c, Nt, Nth, real=True)` → values on τ_a=2πa/Nt, θ_b=2πb/Nth, shape `(Nt,Nth,*rest)` (padding = pass larger Nt,Nth). `from_grid(f, K, M)` inverse (exact for band-limited f).
- `dealias_sizes(K1,M1,K2,M2,Kout,Mout)`: N ≥ K1+K2+Kout+1 (3/2 rule).
- `product(a, b, Kout=None, Mout=None, real=True, chunk=None)`: exact alias-free coefficients of a·b (pointwise in trailing dims), truncated to (Kout,Mout) (default band of a; pass K1+K2,M1+M2 for the full product). `chunk` = trailing columns per FFT batch (memory bound). K=25,M=600,nr=200: 3.0 s, ~1.2 GB peak (2 cores). `product_direct` = O(N²) reference.
- Symmetry S (26_FIXS §1): `(S f)(τ,θ) = s·f(τ+π, −θ)`, coefficients `(Sc)[k,m] = s(−1)^k c[k,−m]`; parity s=−1 for ψ, ω (default), s=+1 for even fields (e.g. ∂_θψ). Parities multiply under products; ∂_θ flips, ∂_τ, ∂_r keep.
  `S_apply(c, parity)`, `P_S(c, parity)` = (I+S)/2, `S_defect(c, parity)`.
- Reduced real parametrisation of real ∩ Fix(S): `fixS_layout(K,M,parity)` / `fixS_dim` (n = M + 2·#{k∈1..K: s(−1)^k=1} + 2KM [+1 if s=+1]; ψ at K=25,M=600: 30626 per radial dof, vs 61251 real); `pack(c, parity)` → `(n,*rest)` real; `unpack(x,K,M,parity)` → Hermitian S-invariant c. Order: [k=0,m=0 (s=+1 only)], k=0,m=1..M (Im for s=−1 / Re for s=+1), k>0 allowed m=0 (Re block, Im block), k=1..K × m=1..M (Re block, Im block; row-major k,m). Minimality verified by rank test.
- `jacobian_polar(psi, omega, Dr, rinv, Kout, Mout)`: (1/r)(ψ_r ω_θ − ψ_θ ω_r) at radial nodes (Dr = nodal diff matrix). Verified: Fix(S) inputs ⇒ Fix(S) output to 1e-16.

## gal_pc.py — preconditioner (owner: pc; v24, 2026-09-28)  [tests: `python3 tests/test_pc.py` (~65 s, 8 tests); GMRES table `python3 tests/test_pc.py --demo E,p,M,K [--state seed|random|wake|X.npz] [--bm 4,8,full] [--timemean] [--oseen 0,1,2]`]
- **v24 mode `oseen` (`OseenPC`, polishing PC; `make_pc(..., mode='oseen', bm=1)` / `GAL_PC_MODE=oseen`):** per harmonic k = 0..K the complex linearisation about the TIME-MEAN flow (c₀ + base; = gal_jac.block(k,k,bm)), Galerkin couplings |m−m′| ≤ bm (default **bm = 1**), harmonic couplings dropped; r = 100 closure rows EXACT: m-local part in the factor, rest by a per-k Woodbury (exact DtN: the −R·X·ω part, rank 86 (+1 drag at k = 0) at M = 603 — `GAL_PC_OSEEN_SPLIT=local`, default; symbol DtN (M < 350): SVD of the off-band remainder, rank 2M+1). Equilibrated complex LU per k (m-major NATURAL for bm ≥ 1, COLAMD for bm = 0), k < 0 by conjugation, P_S + pack, 1×1 Ω/phase Schur. bm = 0 = candidate (a). Checked: per-k solve = time-mean band-bm operator + full closure to 1e-10.
  - **Findings (right-PC GMRES to 1e-8, true residual; synthetic Kármán state `tests/test_pc.py::wake_state`: Oseen wake deficit + k=1..3 shedding convected at 0.85U, Oseen width, |u′| ≈ 0.25 at k=1):** candidate (a) (per-(k,m) radial blocks + exact closure) **stalls at rel 0.95** (P⁻¹J has 237 of 3035 eigenvalues with |λ| > 10, max 465 ⇒ (d) deflation of a few modes cannot help); (c) exact coarse |m| ≤ 12 of 16, all k + (a) on the rest: **stalls at 0.95**; m±1 coupling only for r ≥ 20 or only on vertex dofs + q ≤ 4 bubbles (43 of 61 radial dofs): **stall 0.95–0.97**; m±1 coupling only for |m| ≥ 4: 1e-2 after 285 its. (b) block ILU (spilu, drop 1e-2…1e-4) of the bm = 1/2 operator: unstable (true rel 1e6) or 191–195 its. ⇒ **the free-stream m ↔ m±1 advection must be kept at every radius, every radial dof and every m** (cell Péclet ≫ 1 everywhere outside r ≈ 2). With it: `oseen` bm=1: 6,8,16,2: 31 its (15/21/27 to 1e-2/1e-4/1e-6); 6,8,32,2: 37 (18/24/31); 8,8,24,3: 42 (20/28/35); 6,8,48,2: 39 (19/27/33) — mild growth with M (31→39 for M 16→48) and K; stage-1 16,10,48,8 build did not finish in 10 min on the 2-core box (gal_jac.block Python assembly), not measured; bm=2: 27 (6,8,16,2). Legacy `timemean` bm=1 (closure band-truncated): 49. On the N40 spec seed (unresolved projection, |R| = 3.8e3, flat m-spectrum at r = 99) nothing but the exact coupled PC converges (bm ≤ 2 stall 0.94) — not representative of a converged orbit.
  - **Exact DtN (M ≥ 350)** tested at 4,6,352,1 (N = 18k): 33 its to 1e-2, 39 to 1e-4 (local and band splits identical), true-residual floor ~1e-3 there (J cond with the rank-starved radial basis) — enough for inexact-Newton polishing (forcing 1e-2…1e-4).
  - **Memory** `pc_memory_gb(size, bm, mode='oseen', dtype)` (sizes may be `doc80,M,K` = RadialBasis.from_layout('doc80'), nj = 1452): LU nnz/N_k = nj(1.5 + 2.0 bm) (bm ≥ 1; measured 3.37–3.70 bm=1, 5.29–5.50 bm=2, upper bound), min(nj, 3(p+3)) (bm = 0; measured 0.89–0.98 nj), 20 B/nnz (c128) / 12 (c64), + Woodbury Z (N_k × rank) + gal_jac.block dense transient (2bm+1)·nm·nj²·16 B. **Stage 1 16,10,48,8: bm=1 1.4 GB; stage 2 16,14,160,16: bm=1 22 GB (fits; coupled needed 400 GB). PRODUCTION doc80,603,25: bm=1 5.3e3 GB, bm=0 ((a), non-convergent) 332 GB (f32 251).** `make_pc` refuses (GalPCMemoryError) above the cap as before.
  - **VERDICT (production ≤ 30 GB): not met by any factorization of candidates (a)–(d).** The minimal convergent operator (time-mean, m-tridiagonal, all r) is per k a 2-D (r × m) problem of N_k = 1.75e6 with p ≤ 64 radial element cliques: m-major band LU 5.3 TB; a nested-dissection model with the doc80 element structure is ~1.1e10 nnz per k (≈2.3 TB for 26 k in c64); even a p=5 low-order radial surrogate (484 elements) models ≥ 0.9 TB. Production needs a matrix-free multilevel inner solver for the per-k Oseen problems (e.g. p/h-multigrid in r with m-coupled line smoothers, or a low-order FD/FEM surrogate + AMG), with `oseen` as the outer structure; or a smaller production size (stage-2-like M ≲ 200 fits).
- **v25 status (stage 1 measured, see gal_newton v25):** `oseen` bm=1 polishes the DNS orbit at 16,10,48,8/16 to 5e-11 with
  unrestarted GMRES (40–210 its per Newton step; superlinear after a ~100-its plateau = the dropped harmonic coupling).
  **Stage 2 16,14,160,16:** PC 22.2 GB (LU 15.7 + Woodbury 5.5 + assembly 0.9), Krylov 8n(301+13+4·60) with n = 1.02e6
  ⇒ 4.5 GB, total ≈ 30 GB (fits 50 GB); build est. ~11× stage 1 (band LU ∝ nm·nj³) ≈ 20–25 min/1 core; expect
  ≈ 1.2–1.5× the stage-1 its (M 16→48 gave 31→39), i.e. ~60–250 per Newton step, 4–6 steps from the prolonged stage-1
  root. **Reduced production doc80, M≈270, K≈28:** n = 2.24e7; PC model 2.8 TB (LU 2.5e3 GB), and the Krylov basis
  alone is 180 MB/vector (restart 300 ⇒ 54 GB) ⇒ **NOT feasible in 50 GB** with any factorised PC here; doc80,200,20 is
  still 1.5 TB. Needs the matrix-free per-k inner solver named in the VERDICT below (then restart ≲ 100, ~18 GB Krylov).
- **Hook:** `make_pc(x, size, memcap_gb=None, memcap=None, bm=None, trace=None, dtype=None, mode=None)` → object with `.apply(v)` (= `.solve`) ≈ J(x)⁻¹v and `.refresh(x)` on gal_newton's packed vectors [gf.pack(c,−1).ravel(), Ω]; `.report` (options, L, LU nnz, model GB, timings). Cap: `memcap_gb` (gal_newton passes it) else `memcap` bytes else env `GAL_PC_MEMCAP_GB`/`GAL_PC_CAP_GB` else 35. Options else env `GAL_PC_BM` / `GAL_PC_TRACE` / `GAL_PC_DTYPE` / `GAL_PC_MODE`, else defaults **bm='full'** (= 2M: P = J⁻¹ exactly; smaller bands only on explicit request — on seed states bm must be ≈ M), trace=full, dtype=f64, mode=coupled.
- **Never degrades:** `pc_memory_gb(size, ...)` is evaluated first; if > cap, `GalPCMemoryError` (a MemoryError) is raised **before any assembly**, listing the modelled GB for bm = 1,2,4,8,16,full. No automatic lowering of bm, no identity fallback (gal_newton → PCUnavailable). bm < 1 raises ValueError.
- **Default = mode `coupled` (`PackedBandedPC`):** the REAL Fix(S)-packed Jacobian itself, A_pk = Pr·Re(J_C U) + Pi·Im(J_C U) with J_C = [gal_jac.block(k,k′,bm)], k = 0..K, k′ = −K..K (all harmonics coupled incl. the conjugate couplings; U = gf.unpack, Pr/Pi = gf.pack as sparse maps). Only modification: Galerkin couplings |m−m′| > bm dropped. The r = 100 closure rows (Oseen DtN, dense in m) are kept exactly (trace=full) by a Woodbury capacitance (rank ≈ 2·fixS_dim). Row/column equilibration, banded real LU (m-major, SuperLU NATURAL ⇒ fill confined to the band), exact 1×1 Schur for the Ω column / phase row (gal_jac.border). Checks (test_pc): time-mean block = jac_array about c₀+ψ_base **incl. base vorticity** (BASE_VORTICITY=True) to 6e-16; bm=full ⇒ |PJv−v|/|v| = 7e-13, GMRES 1 it; Woodbury = direct LU to 2e-12.
- **Why not the time-mean (k-block-diagonal) PC (v22 default):** at the Re = 65 N40 spec seed (6,8,8,2), exact time-mean blocks with the FULL m band need 174 GMRES its; coupling |k| ≤ 1 still 94 (stalls at 1.5e-4); all k coupled: 1. The k = 1 fluctuation is ~70 % of the free-stream coefficient ⇒ O(1) harmonic coupling. That was the v22 "divergence with the real Jacobian" (together with the m-band truncation of the closure rows, now kept exactly). Legacy PC still available: `mode='timemean'` (+ `kc=`).
- **Why not per-m / cheap m-coupling:** bm = 0 (per-(k,m) radial blocks, closure rows exact) stalls at rel.res 0.86 after 400 its; block Gauss–Seidel/SGS sweeps in m DIVERGE (amplification 1e5); a p-two-level PC (exact m-coupled coarse radial space + per-m bubble blocks) stalls at 0.96. The free stream couples m↔m±1 at O(U r/(ν m)) ≫ 1 far out, so the m-coupled far-field operator has to be factorized.
- **Measured GMRES (right PC, to 1e-8, true residual):** random smooth Fix(S) state: bm=full 1 it. Re=65 N40 seed (not an orbit, |R| ~ 2e3): 6,8,8,2: bm=2 191, bm=4 122, bm=8(≥M) 2; 6,8,16,2: bm=4 >300, bm=8 95, bm=16 2. ⇒ on seed states the band must be ≈ M (effectively exact). Seed states, bm=full / bm=M/2 (its to 1e-8; its to 1e-2): Re=65 M=8: 1 / 122 (95); M=16: 2 / 95 (67); M=24: 2 / 94 (46). Re=50: 1 / 112 (84); 2 / 88 (61); 2 / 133, true rel 0.36 (44). True-residual floor of the exact PC 1e-8…4e-7 (cond ~1e9).
- **Newton:** gal_newton with this PC (bm=full) converges quadratically at 6,8,16,2, Re=50, from Hopf seeds (gal_seed_hopf, eps×30…200): |R| 1e-1 → 3e-11 in 5 its, 1–5 GMRES its per step — but to the STEADY state (|c₁| → 1e-10): the phase row does not exclude the trivial branch (seed/newton issue, not PC). From the N40 spec seed at 6,8,8,2 (Re=65) Newton with EXACT linear solves stalls at |R| ≈ 255 (|d| > |x|, λ ≤ 1/16; J checked by FD to 3e-12) — seed not in the basin.
- **Memory model** `pc_memory_gb(size, bm, trace, dtype, mode, detail)` (also `python3 gal_pc.py memory E,p,M,K [bm] [--cap GB] [--dtype f32]`: first line = GB, exit 4 if > cap — for run_gal.sh). LU nnz ≤ L·w·(1.4 + 2.1·min(bm,M)), capped by L(3bw+1) and L²; L = fixS_dim(K,M)·nj, w = (2K+1)·nj; measured/model 0.79–0.99; 11 B/nnz f64, 7 B f32 (measured VmRSS 10.1/6.2); + assembled matrix, Woodbury, gal_jac.block transients.
- **Stage sizes (f64, trace=full):** s1 16,10,48,8: bm=1 13 GB, 4: 35, 8: 64, full 220 (f32: 10/26/47/175). s2 16,14,160,16: bm=1 ≈ 400 GB. **Production 28,64,603,25 (nj = 1737 without lift, L = 5.3e7): bm=1 ≈ 2.3e5 GB, full 3.9e7 GB; legacy time-mean 7.2e3 GB (bm=1).** No factorization-based PC fits production (or stage 2) under 35 GB — by 4 orders of magnitude — and the cheap non-factorized variants above do not converge. **OPEN / BLOCKER:** stage 3 needs a different solver class (multigrid / domain decomposition in r with an exact far-field (Oseen) solve, or a smaller production problem). With GAL_PC_CAP_GB ≤ 35 make_pc refuses at s2 and s3, so gal_newton stops with PCUnavailable instead of running unpreconditioned.

## gal_core.py — Galerkin residual, Stokes pairing (owner: core agent)
- `Core(basis, K, M, nu=2/65, npts=None, chunk=None, base=True, use_bc_rows=True)`; `c` shape (2K+1, 2M+1, basis.n), Hermitian.
- `Core.residual(c, Omega, f=None, fgrid=None, bc_rows=None)` → R (2K+1, 2M+1, n):
  R[k,m,j] = ⟨F(ψ), A y_{kmj}⟩, A = −PΔ (72 §1.1), ⟨F,G⟩ = 2π∫(F_r Ḡ_r + F_θ Ḡ_θ) r dr per Fourier coefficient.
  F = Ω∂_τu + ζ_tot ẑ×u_tot + ν curl(ζẑ) − f (velocity form; all gradients drop exactly since Ay ∈ H).
  u = (ψ_y, −ψ_x): u_r = ψ_θ/r, u_θ = −ψ_r, ζ = −Δψ. ζ_tot = ζ + ζ_base, u_tot = u + U_base: ψ_base = (r−2+1/r) sinθ (gal_bc) has Δψ_base = 2 sinθ/r² exactly ⇒ ζ_base = −2 sinθ/r², ν curl(ζ_base ẑ) ≠ 0 kept (tested to 6e-17).
  Ay per mode m: (Ay)_r = (im/r)ζ_j + π′, (Ay)_θ = −ζ_j′ + (im/r)π, π = a(r/R)^|m| + b r^−|m| from 72 P0 (π₀ = 0).
  No integration by parts ⇒ no boundary terms at r=1 or R from the pairing; needs ψ ∈ H³ elementwise (C² basis). Viscous block = ν⟨Ax,Ay⟩ (Hermitian ≥ 0).
  Rows j ∈ basis.trace_idx are overwritten by `gal_bc.boundary_rows(core, c, R, Omega=Ω)` (current Ω passed explicitly AND set as `core.Omega_current`); **STAND-IN** (no gal_bc yet): pin ψ,ψ′,ψ″(R)=0 except m=0 ψ(R) (flux, 72 P3) keeps its Galerkin row.
- Forcing `f(tau, theta, r) -> (f_r, f_θ)` physical (broadcast), sampled on (4K+4, 4M+4) grid (override `fgrid`).
- Quadrature: `basis.quad(npts)`, default npts = 2p+6 per element (exact for the polynomial part, 1/r over-integrated); radial points processed in chunks of `chunk`. Products: `gal_fourier.product` (exact, truncated to K, M).
- Hooks: `base_modes(r)` (gal_bc.base_modes, ψ_base = (r − 2 + 1/r) sinθ; stand-in (r − 1/r) sinθ only if gal_bc absent; returns {m: (4, nr) derivatives}); `drag(x,size)` → gal_bc.drag or NaN.
- Border: `phase_row(c, ref, K)` = Im⟨ref, c⟩ on k = 1; `phase_ref(c_ref, K)` = ∂_τc_ref/|∂_τc_ref|² (70 §2.3 Riesz dual, ℓ² stand-in).
- **Sizes: see SIZE SPEC** (doc80 layouts, explicit lift flag, `unpack_x` length check, `set_re`).
- gal_newton wrapper: `residual(x, size)`, `diagnostics(r, size)` (r = residual vector → dict: `k=|k|` (±k combined), `m=a..b` bands, `el=i` radial element (non-trace dofs by owning element), `trace`, `total`, `phase`; each family sums in quadrature to `total`), `set_phase_ref(size, c_ref)`, `pack_x/unpack_x`. **x = [gf.pack(c, parity −1).ravel(), Ω]** (Fix(S)-reduced, n = fixS_dim·basis.n + 1), mesh `uniform_geometric(E)`. NOTE: this is NOT gal_newton's `coef_shape` layout; its `prolong` does not apply to gal_core vectors.
- Tests `python3 tests/test_core.py` (~21 s): polynomial manufactured ψ* (independent sympy forcing with full (u·∇)u and vector Laplacian) R≈1.5e-12 rel; spectral convergence p=6→18: 2.6e-2 → 4e-7; Fix(S) equivariance 3e-16; ⟨∇q, Ay⟩ = 0 (1e-12); viscous block Hermitian PSD and the 72 U1 Leray identity to 1e-16 (m=0..3); base vorticity exact; trace rows depend on Ω; diagnostics partitions.

## gal_seed_spec.py — spec_core orbit -> packed Galerkin seed (+ shared seed layer)  (owner: seed agent, 2026-09-28)  [tests: `python3 tests/test_seed_spec.py` (~20 s)]
**Output (both seeders):** npz `{x, meta}` = gal_newton checkpoint; **x = [gf.pack(c, −1).ravel(), Ω]** exactly (Fourier pad/truncate to the target (K, M), P_S + make_real, then pack), len = fixS_dim(K,M)·n_radial + 1. meta: size (gal_newton.parse_size), layout, K, M, n_radial, elems, p_list, lift, Re (= GAL_RE), Ω, St, source info. `gal_bc.py seed2x` passes {x, meta} through unchanged, so run_gal.sh stage 0 works as before.
- **Target** (`add_target_args`/`resolve_target`/`target_basis`): `--size E,p,M,K` (layout `core` = exactly `gal_core.make_basis(E,p)`, honours GAL_LIFT; an explicit `--lift` that disagrees with GAL_LIFT is refused) | `--layout doc80|doc80_small [--M --K] [--lift|--no-lift]` (`RadialBasis.from_layout`; doc80 + lift = 29 elems, n = 1452; defaults M = 603, K = 25) | `--layout geom --E --p --M --K [--lift]` | `--elems FILE` (rows "a b p"). Legacy run_gal form `--M --E --p [--K]` = `--size E,p,M,K` (K defaults to the orbit's K).
- **gal_core cannot consume doc80 x**: `gal_core.make_basis(28,64)` is uniform_geometric (n = 1737), not doc80 (n = 1452) — run_gal SIZE3 "28,64,603,25" is the uniform mesh. The seeders print this (`check_core_compat`).
- **`--verify [KV,MV]`** (`verify(x, B, K, M, KV, MV)`): length check, finiteness, then `gal_core.Core(B, KV, MV).residual` of the (Fourier-truncated) seed, printed as |R| total / by |k| / by m-band / by radial element (el0 = wall) / interior vs r = 100 trace rows, next to R(c = 0) (base flow alone, same Ω). Full production residual is not affordable (doc80, K = 25, M = 603: ~3.7 GB/chunk of test fields and ~1e12 flops ≈ hours); use e.g. `--verify 4,24` (77 s on doc80). `verify_cost` gives the model; `--verify-gb` caps it.
- **Built from ψ only.** Stored ω is never used (test: randomising ω leaves x bit-identical); it appears only in `--diag`.
- **The "28×" wall ω vs −Δψ discrepancy — determined:** `spec_core.resid` REPLACES the wall rows: `G[:,0,:] = psi` (Poisson row dropped) and `F[:,0,:] = psi_xi`. Nothing ties the collocated ψ's wall curvature to ω, so on an under-resolved orbit ψ's Chebyshev truncation (tau) error lands in ψ_ξξ(0): |−Δψ(wall)| / |ω_stored(wall)| = **27.6× on orbit65_N24** (θ-harmonics |m| ≤ 8, all k), 15.4× on N40. At every interior node −Δψ = ω to 1e-10 (G rows hold) and the sign is the same ⇒ **not** a units, base-flow (ψ is TOTAL in both) or sign mismatch. (Both local "orbit65" files actually carry Re = 50 and are far from converged: |F| ≈ 27–79, ψ Chebyshev tail O(0.1–1).)
- **Wall handling (`--wall interior`, default):** ψ_rr(1) dof is constrained to −(−Δψ)_wall computed from ψ alone: −Δψ at interior nodes 1..nw (`--nw`, 4) extrapolated to ξ = 0 at fixed φ. Agrees with the stored wall ω to 1.3e-3 (N40) / 8.8e-2 (N24). `--wall psi`: plain projection. `--blend j`: optional ψ-only wall-layer repair below CGL node j (orbit-dependent; compare with --verify). Which of interior/psi gives the smaller seed residual is orbit-dependent on these unconverged orbits (N40: 8.0e5 vs 1.7e6; N24: 4.8e6 vs 1.0e6).
- **Method:** time FFT, Chebyshev(ξ) × Fourier(φ) interpolant evaluated at (basis Gauss points, uniform θ) with the warp inverted by Newton (exp(ikφ) by powers); θ-FFT; ψ_base = gal_bc.psi_base_radial·sinθ removed exactly on m = ±1 (k = 0); per (k, m) weighted LSQ at the Gauss points (`Projector`, QR, L²(r dr)); `sym_real` (= make_real∘P_S, k-pair-wise, no full-size temporaries).
- **Thin lift element:** its 6 vertex dofs are Hermite-fixed from ψ, ψ_r, ψ_rr at 100−δ and 100 (`lift_nodes`, `hermite_fix`). An L2 fit there gave |R| = 3.7e14 (vs 5.2e7 Hermite, 2.1e4 without lift, geom 10×8 N40): the lift test functions (derivatives ~ (hnode/δ)^q) amplify any momentum defect near r = 100 — the known LIFT conditioning.
- `--pfit P`: fit only bubbles of degree < P per element (higher set to 0; hierarchical ⇒ the degree-P fit embedded). Default: all (spectral data is exact).
- **Production timing (2-core box, shared):** N72 Np73 K8 orbit (spec_core.prolong of N40) → doc80, M = 603, K = 25: **100–175 s, peak RSS 3.3 GB**, x = 44 691 109 doubles (341 MB). With `--verify 4,24`: +77 s.
- **Pod:** `cd scripts/gal && GAL_RE=65 python3 gal_seed_spec.py /workspace/rdeal/orbit_rdeal_w0.2.npy 72 73 8 --size 16,10,48,8 --verify --diag --out seed_spec.npz` (run_gal SIZE1; NOTE rdeal is a w = 0.2 RDEAL homotopy blend, not a clean Re = 65 orbit); doc80: `... --layout doc80 --verify 4,24 --out seed_doc80.npz`. SPEC_CORE_DIR overrides /root/cyl/prod.

## gal_bc.py — base flow, r=100 closure, border rows, forces  [tests: `python3 tests/test_bc.py` (~80 s cold / ~6 s warm cache, 53 checks)]
Conventions as gal_core: u=(ψ_y,−ψ_x), ω=−Δψ, ν=2/Re, St=Ω/π, C_d=D (00_THEOREM).
- **Base** `psi_base(r,θ)=f(r) sinθ`, **f = r−2+1/r** (no-slip: f(1)=f′(1)=0; = potential flow r−1/r minus 2(1−1/r), ω_base=−2sinθ/r²). NOT pure potential flow: the basis clamps ψ=ψ_r=0 at r=1. `psi_base_radial(r,d)`, `base_modes(r)` (gal_core hook, {±1: (4,nr)}). The far field is imposed on the TOTAL trace, so the base choice only shifts what c carries.
- **Closure** `Closure(M,R=100,Re=65)`; hook `boundary_rows(core,c,R,Omega=None)` replaces, for every (k,m), the row of trace dof q=0 by row A and q=1 by row B (q=2 stays a PDE row = 66 §4.2 c-row). **Ω = explicit arg, else `core.Omega_current`; neither → ValueError (no silent default; gal_jac._trace_rows_c raises likewise, v22).**
  - row A (Laplace DtN, exact for decaying harmonic exteriors): Rψ_r,m+|m|ψ_m = δ_{k0}[2R ŝin_m + R ssrc_m D]; ssrc = omann.border Oseen-wake source.
  - row B (Oseen ω-row of spec_core/omann 'fix', a=0 ring, λ_e=ikΩ, resummed Rm=j2(z−√(z²+m²))): collocated at θ_b=2πb/(2M+1), DFT'd to m.
  - **row B exact (v22)** `Closure(M,R,Re,dtn='exact')` (or env `GAL_DTN=exact`; `closure_for(...,dtn=)`): row = R(ω_r − Xω), `exact_dtn(k,Ω,rcond=1e-15)` → X = Φ′Φ⁺, Φ_mn = Î_{m−n}(λR)K̂_n(μR), Φ′_mn = λ/2(Î_{m−n−1}+Î_{m−n+1})K̂_n + Î_{m−n}μK̂′_n (Jacobi–Anger; Î,K̂ exp-scaled, mpmath dps 40 Miller/forward recurrence, cached; scipy ive is off by 1e-14 at order ~100). Pseudo-inverse on the numerical range (Φ has condition ~e^{2λR}; rank 58 of 769 at M=384), ‖X‖_max ≈ 2.3. **Measured on exact exteriors (K_m modes m=0,1,−4,30 and shifted sources e^{λx}K_0(μ|x−x0|), x0 inside the cylinder): ≤4.5e-13 at k=0, ≤6e-15 at k=1,2 (M=384, R=100).** Needs M ≳ 350 at R=100 (Gaussian wake width of the trace, √(λR)); below that the exact X is rank-starved (hence the auto threshold, v23). `dense_blocks` works in exact mode (gal_jac consumes it). [v22 numbers; v23 factored form below.]
  - **DtN MODE (v23, `resolve_dtn(M, dtn=None)`):** explicit `dtn=` > env `GAL_DTN` ∈ {symbol, exact, auto} > **auto: `exact` iff M ≥ `DTN_EXACT_MIN` = 350** (production M = 603 → exact; test/pipeline sizes → symbol). One stderr line per (M, mode): `[gal_bc] row-B DtN = exact (auto; M=603, threshold 350)` (+ WARNING if exact below 350 / symbol at ≥ 350). The env/auto choice is **frozen per M per process**; changing `GAL_DTN` afterwards raises RuntimeError. gal_core's hook (`boundary_rows`), gal_jac (`closure_for(...).dense_blocks`) and defect_dd all resolve via `closure_for`/`resolve_dtn` with dtn=None → residual, Jacobian and dd defect always use the same row B. `Closure.dtn`, `.dtn_source` record it.
  - **Exact DtN, factored (v23):** Φ = A·diag(K̂_n/|K̂_n|) with A_mn = Î_{|m−n|}(λR) real and Ω-free ⇒ Φ⁺ = P*A⁺ exactly, X(k,Ω) = (B_m + A G)A⁺, G = diag(μK′_n/K_n(μR)). A⁺ = V_r S_r⁻¹U_rᵀ (full real SVD, rcond 1e-15; r = 57 at M=384, **86 at M=603**). `exact_factor(k,Ω,deriv)` → L (N×r) [, dL/dΩ], X = L U_rᵀ; `exact_dtn` returns dense X (compat); rows apply L(U_rᵀω) (O(N r)). k<0 = exact conjugate of −k. Accuracy on exact exteriors (M=384): 1.6e-12 (k=0), ≤4e-14 (k≠0) at grid anchors, ≤3.1e-10 off-anchor.
  - **Ω handling (v23):** float noise finding — V_r/S_r reaches 1/S_min ≈ 3e14, so any float evaluation of X carries ≈5e-3 absolute noise along the near-null (upstream) trace directions, re-rolled at every Ω (X(Ω+1e-12)−X(Ω) ≈ 5e-3; raw FD in Ω is noise; the v22 unfactored X has the same noise, it differs from v23's X by 0.11 there). Therefore X(k,Ω) = L₀(k,Ω_a) + A((g(Ω)−g(Ω_a))·V_r/S_r·[S ≥ τS₀]) with grid anchor Ω_a = `dtn_anchor(Ω)` (`GAL_DTN_OMEGA_GRID`, default 1e-3) and τ = `GAL_DTN_TAU` (1e-6): deterministic and history-free (same map in every process), smooth inside a grid cell, = full X at grid points; jumps only at cell edges (±5e-4) on the weak directions. **Ω column:** `Closure.rows_from_omega_dOmega(k,Ω,ω)` and `boundary_rows_dOmega(core,c,Ω)` (trace rows of ∂R/∂Ω, analytic, FD-consistent to ~3e-5 on row B); gal_jac's current central FD (h=1e-6) of the hook agrees to 1.8e-5 (test). For the final certified solve, prefer Ω* on/near a grid point or set `GAL_DTN_OMEGA_GRID` so that |Ω*−Ω_a| is small (off-anchor exterior error ≈ 3e-8 per 0.04 of |Ω−Ω_a|).
  - **Cost at M=603 (2 cores, measured):** cold: ssrc 23 s + SVD basis 18 s + anchors k=0..25 8 s; warm (disk cache): <0.1 s + 2.6 s; each new Ω (all k, with dΩ): 3–5 s; rows k=−25..25: 0.8 s; `dense_blocks` one k: 0.6 s; RSS 0.4 GB. Disk cache `scripts/gal/_dtncache/` (env `GAL_DTN_CACHE`; atomic writes, 44 MB for M=603 at one anchor): `ssrc_*` (M,R,Re), `dtnX_*` (M,R,Re,rcond: Î, U_r, S_r, V_r, B_mV_r/S_r), `dtnL0_*` (M,R,Re,rcond,k,Ω_a). `dense_blocks` is now one batched call per d (both modes).
  - D is eliminated by the drag row (C-pivot 1: k=0 bordered by drag). `bordered_k0(core)`→(U_D,V_D); `drag_loop_gain(L0_solve,U_D,V_D)`→s_D (70 §3 risk: report it).
  - `dense_blocks(k,Ω)` → per-derivative (2M+1)² blocks for the Jacobian; `rows(k,Ω,T,D)`; `trace_coeffs(basis,c,r0)`.
  - **Accuracy (measured, test_bc):** row A exact (2.7e-20). Row B on the exact exterior ω=e^{λx}K_m(μr)e^{imθ}: rel. **3.8e-4 at k=0 (O(1/R), wake centre)**, 5e-6 at k=1,2 (O(1/R²)); **M/R study (`python3 gal_bc.py mrstudy`, v22):** flat in M for M ≥ 256 (R=100: 3.86e-4 at M=256…2048; M=128 unresolved 3.8e-2), ∝1/R at k=0 (1.60e-3, 7.81e-4, 3.86e-4, 1.92e-4 for R=25,50,100,200) and ∝1/R² at k=1 (8.95e-5, 2.17e-5, 5.33e-6, 1.32e-6). So the 3.9e-4 is the asymptotic-symbol remainder (effective m²~z at the wake centre ⇒ O(1/z)), NOT M-truncation (referee's diagnosis refuted); the referee's remedy (exact Jacobi–Anger DtN) is right and is the `dtn='exact'` row above.
- **Forces** `drag_functional(basis,c)`→(F_x,F_y) per k, (F_x,F_y)=ν∮(ω_r−ω)(sinθ,−cosθ)dθ at r=1 with ω_r−ω=−ψ_rrr (ω_r part = pressure via the wall momentum identity; −ω part = shear); `drag_parts`→(pressure, shear) of C_d; `drag(x,size)` (gal_newton hook), `strouhal(Ω)`. Base-flow alone: C_d=6πν.
- **Border / Lemma B (70, REFEREE 68–70):** `phase_row(c,ref,K)`, `phase_ref(c_ref)` (Riesz dual of ∂_τc_ref); `sm_fill(P_apply,u,φ)` exact Sherman–Morrison kernel fill (P̂=(A+uφᵀ)⁻¹ from P≈A⁻¹, returns scalar 1+φᵀPu); `lemma_B_inverse(P̂,U,V,C,iOm,iphi)`→(apply M⁻¹, Ŝ); asserts Ce_Ω=0, e_φᵀC=0; tested Ŝ[φ,Ω]=−1 at an exact kernel and 𝒜=M⁻¹ to 6e-15.
- CLI `python3 gal_bc.py seed2x SEED.npz SIZE OUT.npz`: seed {c,Omega} → gal_newton checkpoint {x, meta.size=parse_size(SIZE)} (radial dim must match E,p).

## run_gal.sh — pod driver (2026-09-28 v2, DNS-first; runbook POD_RUNBOOK.md)
`[GAL_S3=1] [STAGES="0 1 2 3"] [S2_DNS=1] WORK=... nohup bash scripts/gal/run_gal.sh > gal_run.out 2>&1 &`
- S0 gal_dns 16,10 M=48 (dt 5e-3, sat 1e-6, --rowb-dt, 8 workers) → K=8 projection; S1 gal_newton (GAL_PC_MODE=oseen,
  bm=1) K=8, then K=16 seeded by the K=8 root; S2 DNS re-equilibration 16,14 M=160 `--init s0_dns_ck.npz` (400 units)
  → Newton 16,14,160,8 → 16,14,160,16 (`S2_DNS=0`: seed from the S1 K=8 root); S3 (opt.) DNS on the **doc80 layout**
  (M=603, or `S3_M=270`), K=25, `--init` from S2, `--verify 4,24` — **no Newton at S3** (PC TB-scale). The old
  uniform SIZE3 "28,64,603,25" is gone.
- Before every Newton: `gal_pc.py memory SIZE 1 --mode oseen --cap PC_CAP_GB(45)` + Krylov 8n(300+13+240) + 2 GB;
  abort (exit 12) if > MEMCAP_GB (55). gal_checks (informational, St/C_d windows around the 16,10 orbit) after every Newton.
- Stamps `$WORK/stamps/*.done` (skip finished sub-stages), per-stage logs `$WORK/logs/`, one SUMMARY block.
  Exit: 0 ok, 1 setup, 10 DNS crash, 11 DNS not saturated, 12 memory pre-check, 20+r gal_newton exit r, 30 signal.
- v3 (REVIEW2 B3): threads per stage — Newton/gal_checks `--threads NEWTON_THREADS` (default min(nproc,64)); DNS
  threads = NCORES/workers (explicit DNS_THREADS/S3_THREADS clamped so workers×threads ≤ NCORES); global env BLAS=1 is the
  driver/fork fallback. `GMRES_RESTART`(300)/`DEFL_K`(60) passed to gal_newton and used by the memory model.
  gal_newton exits mapped individually (23 memory, 24 PC, 25 continuation, 26 input, 27 signal / 28 walltime = RESUMABLE).
- `GAL_SMOKE=1` tiny sizes (8,6 M8 → 8,7 M10 → doc80_small M10, K 2/3), ~7 min on the 2-core box; passes end-to-end.

## bundle.sh
`bash scripts/gal/bundle.sh > heredoc.txt` → cert/gal_bundle.b64 (deterministic tar.gz of scripts/gal, excluding __pycache__/npz/npy/log/gal_run). Verifies the round-trip before printing: decoded sha256 equals the original, and the extracted tree diffs clean against the source. The heredoc checks sha256 on the pod before it extracts. **Re-run after every module change.** The bundle is a snapshot.

## gal_seed_ff.py — packed Galerkin seed from FreeFEM snapshots (ψ or velocity)  (owner: seed agent, 2026-09-28)  [tests: `python3 tests/test_seed_ff.py` (~1 min)]
`c, rep = build_seed(data, K, M, B, taper_frac=0.8, ref=None, field='auto', pfit=None)`; `data = read_series(src, tag, Tend, W, dts, nodes, cols)`. Output / target / `--verify`: as gal_seed_spec (shared layer).
- **Inputs:** dir with `nodal_<tag>_<n>.txt` (columns from `--cols`, else a header line of names, else psi[,omega] for 1–2 columns; ≥3 columns without names → error asking for --cols; comma or whitespace), `nodes.txt` (not needed if x,y are columns), `times_<tag>.txt` or t = Tend − W + dts·n, optional `cdcl_<tag>.csv` (t,cd,cl); or `.npz` with x, y, t and psi and/or u, v [, p] (+ tcl, cd, cl). Names: x y psi omega u v p (aliases ux uy w vort pres; `-` skips). ω and p are never used.
- **Velocity → ψ** (`--field vel`, auto when no psi): per θ-harmonic ψ_m = r·u_r,m/(im) (m ≠ 0), ψ_0(r) = −∫₁^r u_θ,0 dr (spline antiderivative on a dense radial grid; ψ = 0 at the wall). u_base of ψ_base removed at the nodes.
- **Ω:** lift zero crossings (cdcl), else proxy (Σψ·sign y, or wake-box mean of v), FFT fallback, golden-section on the time-fit residual. Time fit: LSQ k = −K..K (non-uniform t ok); errors for < 1 period or < 2K+2 snapshots, warning on aliasing (dt vs harmonic K).
- **Space:** rings (per-ring trig LSQ + cubic spline in log r) or Clough–Tocher + θ-FFT (chunked). Taper to 0 on [0.8R_ff, R_ff] if R_ff < 100. Lift element Hermite-fixed (0 when tapered; else quartic LSQ derivatives).
- **`--pfit` (default 16):** bubbles of degree ≥ 16 set to 0. Interpolated data carry ~1e-5 noise that a p = 64 L2 fit turns into O(1) high-bubble coefficients: measured (doc80, K = 3, M = 24, 1e5 scattered nodes) field error 3e-5 for every cap, but gal_core |R| = 3.9e9 (all) → 6.1e7 (24) → 1.3e7 (16) → 1.2e7 (10), vs 2.9e3 for the exact projection. `--pfit 0` = all.
- **Phase:** τ0 with a1 = ∫c_{1,1} r dr real > 0; `--ref` ({x,meta} or c npz, same layout) maximises overlap instead.
- **`--probe`:** lists tags, file counts/index gaps, column names and their source (header / --cols / default / AMBIGUOUS), field ranges, which field the seed would use, times (times file or Tend/W/dts formula, count mismatch), cdcl stats, nodes (count, r-range, ring vs scattered, row mismatch), missing tag; npz keys/shapes. Robust errors (`FFInputError`, all end with "run with --probe"): missing source/tag/nodes, column-count/name mismatch, unknown column, time/file count mismatch, differing snapshot shapes (lists examples), moving x,y, non-finite values (snapshot ids), duplicate times, nodes inside the cylinder, no psi/(u,v).
- Tests (synthetic Fix(S) field, K ≤ 4): ψ input field error 3e-7, Ω error 6e-14; velocity (header u v p) 4.6e-7; x,y,u,v,p via --cols ± lift 2.5e-6; scattered npz ψ 8e-5 / velocity 1e-4; probe + 12 error cases; packed output = gal_core.pack_x, residual finite (core and doc80_small).
- **Production timing (2-core shared box):** 1.01e5 scattered nodes × 200 snapshots → doc80, M = 603, K = 25: ψ input **148 s, 3.95 GB**; velocity input **245 s, 5.2 GB** (+71 s for `--verify 4,24`). Clough–Tocher transfer 67–150 s dominates.
- **Pod:** `cd scripts/gal && python3 gal_seed_ff.py FFDIR --probe --tag D` then `python3 gal_seed_ff.py FFDIR --tag D --Tend 300 --W 30 --dts 0.25 --size 16,10,48,8 --verify --out seed_ff.npz` (velocity files without header: add `--cols u,v,p` or `--cols x,y,u,v,p`).

## gal_checks.py — go/no-go checks on a converged x̄ (agent: checks)
`python3 gal_checks.py XBAR.npz [--size E,p,M,K] [--only hist,probe,decay,wall,stdrag,fixS,bands,mem] [thresholds]`; (g) bands / (h) mem are INFO rows (residual by |k| band + trace/phase via gal_core.diagnostics; peak RSS + cgroup), never FAIL; `--selftest` (MMS backend, ~1–2 min).
Backends: `--backend core` (default; gal_core `unpack_x/pack_x/_core_for`, gal_bc drag/strouhal/_base_trace) or `mms` (gal_mms stand-in). Checkpoint = gal_newton npz {x, meta{size,hist}}. Each check prints PASS/FAIL/SKIP, then one summary block (GO/NO-GO); exit 1 iff any FAIL.
- (a) `hist`: meta.hist monotone (`--hist-slack` 1.0) and a FRESH ‖R(x)‖ ≤ `--res-tol` (1e-10).
- (b) `probe` (Galerkin resprobe, 02 v12–v13): prolong to (p+`--dp`, M+`--dM`, K+`--dK`) (defaults 2, 8, 2; radial prolongation by dof identity — vertex dofs + Jacobi bubbles are hierarchical, same mesh), full residual there; tables by |k| (retained-m / added-m / added-radial), m-band, radial region (`--regions` 2,20: wall/near/far element midpoints; retained vs added dofs). FAIL if ‖R_f[added]‖ > `--probe-fac`(10)·max(‖R_c‖, res_tol); FAIL if ‖R_f[retained] − R_c‖ exceeds the same (coarse evaluation not exact — the v13 aliasing signature); implied correction P⁻¹R_f on added modes / ‖c‖ ≤ `--probe-tol` (1e-8) when `gal_pc.make_pc(x,size)` works (else SKIP). Selftest: implied correction matches the true fine-minus-coarse solution change to ratio 1.00.
- (c) `decay`: ‖c‖ profiles over |k|, |m| and bubble degree per element; geometric fit on trailing half, tail = a_last·ρ/(1−ρ) relative (per element: relative to ‖c‖); ≤ `--decay-tol` (1e-10).
- (d) `wall`: |ω_k| = max_θ|one-sided harmonic| of ω = −Δψ_total = −ψ_rr(1) (ff_wall_harm.py convention; base via gal_bc._base_trace) vs `--wall-ref` 0.330,1.2e-2,5.9e-4,2e-5, `--wall-rtol` 0.02,0.1,0.3,0.5.
- (e) `stdrag`: St = Ω/π in `--st-win` 0.135,0.150 ± `--st-tol` 0; C_d (gal_core.drag) in `--drag-win` 1.30,1.50 ± `--drag-tol` 0 (branch sanity window, 252; failure = wrong branch, not wrong digits). Plus a non-failing INFO row `(e) St/Cd ref` against the reference range St [0.1390, deg-14], C_d [1.39, deg-14].
- (f) `fixS`: ‖x−Sx‖/‖x‖ ≤ `--fixs-tol`; ‖(I−P_S)R_full‖ (anti-symmetric residual, which the Fix(S)-packed solve silently drops) ≤ max(`--fixs-res-fac`·‖R_full‖, fixs-tol·‖R_full(0)‖).
- Layout guard (core): x must be real 1-D, len = fixS_dim(K,M)·n_radial+1 (GAL_LIFT-aware), Ω ∈ (0.05, 5). Otherwise it exits with a message naming the expected length. `--size` must match meta.size (dict or string accepted), meta.Re must match GAL_RE, and a raw seed (key c) is refused with a pointer to seed2x.
Verified: selftest OK; core backend runs end-to-end on a random 4,7,4,2 state (0.1 s probe) and on gal_newton checkpoints (2026-09-28 dry run).

## gal_mms.py + tests/test_manufactured.py — manufactured-solution convergence (agent: checks)
`gal_mms.MMSProblem(elems, p, K, M)`: independent conforming Bubnov–Galerkin solver of the SAME strong operator F = Ω∂_τΔψ + J(ψ,Δψ) − νΔ²ψ − f (ν=2/65, Ω=0.1395π, r∈[1,100], mesh 4 elems on [1,12] + [12,100]); test = trial basis (gal_basis interior dofs; r=100 traces removed), viscous term ⟨Δ_mψ,Δ_mφ⟩_{r dr}; J via gal_fourier.product (exact truncation). Newton–GMRES with exact Jacobian and per-(k,m) LU of the linear Stokes/time block. NOT gal_core's Stokes-pairing weak form (that has its own polynomial MMS in test_core.py); this is the full nonlinear time-periodic MMS.
ψ* = A g(r)u(θ)w(τ), A=0.3, g=(r−1)²e^{−(r−1)²/2}(1+(r−1)/3), u,w rational-trig with Fourier decay ρ=0.15; f closed-form separable (cross-checked vs full sympy to 1e-17).
`python3 tests/test_manufactured.py` (325 s on the shared 2-core box; `--quick` 27 s). Results (max rel error on ψ):
- p 6→16 (K=M=9): 1.1e-2 → 4.8e-8, spectral (×0.06 per +2 in p) to the K/M floor;
- M 1→8: 1.3e-1 → 2.6e-7, fitted ρ = 0.149 (ψ* spectrum 0.15);
- K 0→8: 4.5e-1 → 2.1e-7, fitted ρ = 0.150.
All Newton solves reach |R|/|f| ≤ 5e-12; Jacobian vs FD 9e-13. ALL PASS.

## gal_jac.py — exact Jacobian action, bordering, Lemma B, k-blocks  [tests: `python3 tests/test_jac.py` (~70 s)]
Linearisation of `gal_core.Core.momentum` through the SAME `gf.product`, `Core.fields/base_fields/test_fields`, quadrature and einsum as `Core.residual`: dF = ikΩ du + ν-terms − (ζ*dU_θ + dζ*U_θ) (+ r-component analogue) + ik δΩ u. R is quadratic in c, so central FD equals Jv to rounding for any h (this replaces a complex step, which `pack`/`product(real=True)` do not admit).
Trace rows: `hook(dc, dR) − hook(0,0)` with the hook gal_core uses (exact for any hook affine in (c,R)). If `Core.residual` ever passes Ω to the hook (`Omega_current`), a δΩ row term is added (central FD in Ω, h=1e-6) — auto-detected; it now does. `BASE_VORTICITY = True` mirrors gal_core. FD: full v 4e-12, pure δΩ column 8e-13.
- **Packed (gal_newton):** `jac_action(x, v, size)` → J v (field rows + phase row), real. `border(x,size)` → (u = ∂R/∂Ω packed, φ = phase-row gradient). `field_action(x, v_f, size)` = A v; `filled_action(x, v_f, size, u, φ)` = Â v = A v + u(φ·v) (Lemma B fill); `bordered_action` = jac_action. `pack_adjoint(a)`: g with Re⟨a, unpack(y)⟩ = g·y.
- **Lemma B (70 §2, one border, C = 0):** `lemmaB_parts(Psolve, u, φ)` → (W = P u, Ŝ = −φ·W); `lemmaB_apply(Psolve, u, φ, rhs, parts)` applies 𝒜(P) = [[P + WŜ⁻¹φᵀP, −WŜ⁻¹], [−Ŝ⁻¹φᵀP, Ŝ⁻¹ + 1]]; = M⁻¹ exactly when P = Â⁻¹ (tested 2e-11 at cond 3e8). At an exact orbit (At = 0, φ·t = 1) Ŝ = −1 (tested). Multi-border (drag) version: `gal_bc.lemma_B_inverse`.
- **Arrays:** `jac_array(core, c, Ω, dc, dΩ, real=True)`; `real=False` = complex-linear extension (for gal_bc's Re(D) the extension uses D = F(c) exactly). `dR_dOmega(core, c, real, Om)`.
- **Checks:** `fd_check(x, v, size, h)` (rel. err, ~1e-14 at h=1e-2), `quad_check` (Taylor remainder t-independent).
- **Time-mean blocks (preconditioner):** `time_mean_blocks(core, c, Ω, ks=None, bm=None)` → {k: csc ((2M+1)n)²}, index (m+M)·n + j, = J about the time average (c₀ + base) restricted to harmonic k (complex-linear; checked vs `jac_array(time_mean_c(c), real=False)` to 1e-15). `block(core, c, Ω, k, kp, bm)` general dR_k/dc_kp (mean harmonic k−kp). `bm` drops |m−m′| > bm. Trace rows: gal_bc → structured (`Closure.dense_blocks` at the hook's Ω + k=0 drag border from `bordered_k0`); other hooks → column probing (small sizes only).
- **gal_pc adapter:** `State(K, M, nj)` (synthetic) / `State.from_x(x, size)`; attrs nk=K+1, nm=2M+1, nj=n, c (k=0..K). `time_mean_block(st,k,bm)`, `coupling_block(st,k,kp,bm)`, `border(st)` → (b, p) with phase ≈ Im(p·dc) (p·dc is the complex surrogate), `jac_action(st, v)` = Σ_{kp≥0} block(k,kp) v_kp + b v_Ω (δc at k<0 set to 0: a PC-side model, not the Newton J).
- FLAGS (1) base vorticity and (2) Ω to boundary_rows: both FIXED in gal_core; drag hook → gal_bc.drag.

## gal_bc.py — base flow, r = 100 closure, border, forces  (owner: bc agent; 2026-09-27)
- `boundary_rows(core, c, R, Omega=None)`: q = 0 trace row ← row A (Laplace DtN) for **m ≠ 0 only**; the m = 0 q = 0 row is the free flux dof ψ₀(100) and keeps its Stokes-pairing row (BASIS_SPEC §3, 72 P3), row A is never imposed at m = 0. q = 1 row ← row B (Oseen ω ring symbol) for every m (m = 0: the one swirl closure row). Ω = `Omega` arg, else `core.Omega_current`; **raises ValueError if neither** (no 0.44 default). `seed2x` likewise requires Omega in the seed.
- Row A: exact (2.7e-20 on harmonic exterior + uniform flow).
- Row B (symbol mode; superseded for M ≥ 350 by the exact DtN, v23 above): asymptotic, NOT exact. Measured on exact exterior ω = e^{λx}K_m(μr)e^{imθ}: rel 3.9e-4 (k = 0), 5.3e-6 (k ≠ 0), error concentrated at the FRONT θ = 0 and O(1/R). Replacing the resummed Rm by the exact Bessel ratio zK_m′/K_m (scipy kve) changes it by < 1%: the error is from the conjugation e^{λRcosθ}(·)e^{−λRcosθ}, which is not diagonal in m. An exact ω-variable DtN = that conjugate of the exact W-DtN; its entries span e^{±2λR} = e^{±3250} (non-coercive, MACHINERY c.20), so no float/cached-mpmath form reaches 1e-12. Open; needs a higher-order conjugation expansion or a different exterior variable.
- Tests `python3 tests/test_bc.py` (~1 s, 26 checks incl. flux-row and Ω checks).

## defect_dd.py + dd_tables.py — dd defect evaluation (owner: B12; 2026-09-28, round v22)  [tests: `python3 tests/test_defect_dd.py` (~15 s, 26 checks)]
- **What:** gal_core's full residual (all rows) in double-double: Galerkin rows with TOTAL vorticity Z = ζ + ζ_base (ζ_base = −2 sinθ/r²) in both the ζ×u and the ν curl terms; gal_bc closure rows A (m ≠ 0, q = 0 trace dof) and B (all m, q = 1), with D eliminated through the drag functional; phase row Im⟨ref₁, c₁⟩. kΩ = dd_mul(k, Ω_h, Ω_l) (Ω_lo is used).
- **Inputs:** c (dd `CD`, (2K+1, 2M+1, n) Hermitian), Ω = (Ω_h, Ω_l), ref (float64, exact). Everything else comes from arb → dd tables with stored bounds (`dd_tables.py`): exact Gauss nodes/weights per element, the exact C² basis (rational Hermite coefficients, exactly normalised bubbles), test fields (Stokes part + arb-solved pressure harmonics a_j, b_j, Q1 = (r/R)^|m|/r, Q2 = r^−|m|/r), base flow, endpoint traces, ν, 1/R^s; closure ring matrices and the gal_bc symbol pieces (q2, tsin, rs, Rm) in arb from the exact Ω. gal_bc's ssrc (float64) is a declared exact input.
- **Row-B DtN sync (v23):** `DDDefect(core, ..., dtn=None)` and `arb_reference(..., dtn=None)` resolve the mode with `gal_bc.resolve_dtn(M, dtn)` (same as gal_core/gal_jac; M=603 → exact). Exact mode: closure tables `UrT` (r×N) and `L` ((2K+1)×N×r) = gal_bc's factored DtN at Ω_h (`exact_closure_float`), DECLARED exact float inputs (rel = abs = 0, like ssrc; Ω_lo does not enter X), row B = R(ω_r − L_k(U_rᵀω)) in dd/arb/ABS. Symbol mode unchanged (arb `closure_tables_arb`). Tested (GAL_DTN=exact subprocess, M=6): float gal_core vs arb sync 29 u·T_R, exact ≠ symbol (4.7e-4), dd vs arb 2e-31 inside the run-time bound (ratio 1.4e-3). The exact-row depth (2 contractions) is below `depth_count`'s closure chain.
- `DDDefect(core, conv="fft"|"direct")` → `.residual(c, Om, ref=None, bc_rows=True)` → (R: CD, phase: CD | None); `.residual_vec(c, Om, ref)` → (hi, lo) in gal_core.residual's layout ([pack(R, −1), phase]); `.abs_residual(c, Om, ref, eps, replace, mchunk)` → the |·|-evaluation T (float, not yet inflated).
- `arb_reference(core, ch, cl, Om, ref, rule="gauss"|"float", prec=200)` → exact residual as acb (same graph, ARB backend). rule="float" takes gal_core's float nodes/weights as exact: it is for the float-sync check only.
- `dd_tables.load_or_build(core, prec=200)` → dd tables + per-table error bounds (max rel rounding in u², max flushed |v|). Cached to `scripts/gal/_ddcache/ddtab_<hash>.npz` (override with `GAL_DD_CACHE`). `dd_tables.arb_tables(core, rule)` gives the arb tables; `closure_tables_arb(M, K, Om_h, Om_l)` gives the Ω-dependent closure tables.
- **Bound:** `dd_bounds.runtime_bound(DDDefect, c, Om, ref, mchunk)` → per-row rigorous |R_dd − R_exact| (dict: R, ph, T, Tconv, Tflush, gammaL, depth, infl). See 92 §6.4. Pod: `python3 scripts/gal/dd_bounds.py runtime-prod CKPT.npz E p M K`.
- **Preconditions (asserted):** every nonzero dd product has |hi| ∈ [2^−900, 2^900] (`RangeError`); table rounding ≤ 1.5u²; flushed entries (|v| < 2^−500) only in tables that enter every monomial at most once (Q1, Q2, pa, pb and the closure tables).
- **Scale:** the dd backend is a correctness prototype. The contraction/pairing broadcasts are O((2K+1)(2M+1)·n_q·n) memory, so it is small-size only. Production needs the chunked Ozaki path (92 §6.1, not built). The ABS (T_R) path is production-capable: BLAS contractions, m-chunked pairing and q-chunked float FFT, ≈ 20–25 GB at K = 25, M = 603.

## gal_dns.py — IMEX DNS on the gal_core discretisation → periodic seed x̄  (owner: dns; 2026-09-28, v3)  [tests: `python3 tests/test_dns.py` (~45 s, 16 tests)]
- **v3 (REVIEW2 B1/M1/M2/M3/M5, 2026-09-28):**
  - **Output size spec** (see SIZE SPEC): `meta.size_spec` = `doc80,M,K,L0` / `doc80_small,M,K,Lx` / `E,p,M,K[,Lx]`; the old
    `'28,64,603,25'` label is gone. `package(c, Ω, layout, M, K, lift)` builds (x, meta, spec) and asserts
    `len(x) == gal_core.x_len(spec)` and `gal_core.make_basis(spec).n == output basis n`. `--prolong` uses the spec.
  - **Output lift default = `GAL_LIFT` env (0): the output basis IS the DNS basis (L0)**; `--lift` gives L1. **S3 finding
    explained (3.5e3 on the lift basis vs 1.4 on the DNS basis):** not the B1 label (verify_core builds its own Core on the
    right basis) and not a projection error. Hermite transfer to the lift basis is exact (same function): the non-lift
    rows equal the DNS-basis rows to 1e-6 and the interior is unchanged. The whole excess is in the lift-element test
    functions (trace ψ_rr row): ‖A y‖ ≈ 1e7–1e8 at δ = 1/128 vs O(1). This is the same conditioning that gal_core
    GAL_LIFT=0 avoids (even R(c=0) is 2.0e3 vs 45). Normalised per test function, |R_j/‖Ay_j‖| agrees (saturated
    doc80_small M=10 K=3 orbit: 0.1282 DNS basis vs 0.1277 lift basis; lift trace rows 3.4e-4, which is smaller).
    verify_core prints raw + scaled + lift/non-lift rows. A projection cannot remove the raw lift rows. Only a Newton
    solve on the lift basis can (unconditioned). For S3 use the default L0.
  - **Pool robustness:** barrier `wait(GAL_DNS_BARRIER_TIMEOUT=600 s)`. The master waits on pipes + worker sentinels
    (`GAL_DNS_CMD_TIMEOUT=7200 s` without any reply = hang). A dead or hung worker or a broken barrier → `PoolDead` →
    all workers SIGKILLed and reaped (the master never calls `bar.abort()`: a worker killed inside `Barrier.wait` can
    leave the shared lock held, which hung the master in testing). The checkpoint holds the last complete step (state ring and
    the 2 newest NL slots; the 3rd is re-padded on resume) → **exit 9**. Workers ignore SIGTERM/SIGINT/SIGHUP and have
    `PR_SET_PDEATHSIG=SIGKILL`. The master turns any of those signals into: finish step → checkpoint → stop pool →
    **exit 7** (was 3). The pool is closed on every exit path (not saturated, NaN, signal, abort, normal end before
    verify). No /dev/shm files exist (anonymous MAP_SHARED), so nothing needs cleaning after SIGKILL.
    `--workers>1` without `--threads` forces OMP/OPENBLAS/MKL threads = 1.
  - **Re / resume:** `GAL_RE` is forced to `--Re` (a note is logged if the env differed), so `meta.Re` = the DNS Re. The
    checkpoint meta records `Re, rowb_dt, dtn` (resolved symbol|exact). `--resume` **refuses (exit 6)** a checkpoint with
    a different Re, `--rowb-dt`, DtN mode, M or radial layout (changing size must use `--init`); dt/order changes still
    re-prime SBDF. The checkpoint tmp name carries the pid.
- Same Galerkin space/rows as `gal_core.Core` (K=0 slice, ∂_t for iΩk; tests check rows vs `Core.residual` to 1e-12 and the mass vs the Ω-derivative of Core's k=1 rows). SBDF1/2/3; implicit = mass+viscous+all gal_bc rows (m-block-diagonal banded LU, rank-2 pressure Woodbury per m, (2M+1)² capacitance for row B which couples m); explicit = advection via alias-free θ products. Drag in row A lagged (running mean). DNS always runs WITHOUT the lift element (lift DAE is spuriously unstable) and transfers to the output basis.
- **Parallel (`--workers P`, class `DNSPool`, v2):** P forked processes sharing state through MAP_SHARED buffers. Worker w owns (i) a contiguous radial slab of quadrature chunks (≤ ~96 points each; the advection term is r-local: fields → θ-FFT products (scipy.fft, 1 thread per worker) → projection; only the slab's radial dofs are read) and (ii) a contiguous m-range: mass product, its OWN SuperLU per m + rank-2 pressure Woodbury (factorised in the workers; the master never holds an LU). One step = 2 pipe round trips: `p1` (SBDF rhs, per-m solves, r=100 traces) → master: row-B capacitance as ONE dense gemv (Ginv·[B_eff, −I] precomputed, BLAS-threaded by `--threads`) → `p2` (row-B correction, barrier, NL chunks, barrier, NL gather straight into the history ring). Master work is O(M²) on traces only (measured 1.7 ms at M=150, 3.8 ms at M=300, 11.8 ms at M=603 single-threaded). Pool ≡ serial to 1e-12 (test). Workers set a fixed glibc mmap threshold (SuperLU work arrays otherwise fragment the heap: ~10 MB/m retained, OOM at M=300 before the fix).
- **Timings (2-core sandbox shared with other jobs ⇒ CPU-time accounting, not wall):** pooled total CPU per step ≈ 1.2 × serial (chunking/copies). Serial CPU/step: doc80_small M=48 19–22 ms, 16,14 M=160 42–47 ms, doc80 M=60 147 ms, M=150 383 ms, M=300 758 ms (⇒ ≈ 2.5 ms·M; old code 1.9 s at M=603). doc80 M=603 ran pooled here (2 workers, RSS master 0.9 GB + workers 1.9/2.4 GB incl. shared pages; setup 63 s incl. exact DtN, factor 46 s). **Model on 128 cores** (T ≈ master + 1.2·serial/P·1.15 + ~3 ms dispatch): doc80 M=603 ≈ 30–45 ms/step (vs 1.9 s: ~50×); doc80 M=270 ≈ 12–20 ms/step; 16,14 M=160 ≈ 3 ms; doc80_small M=48 ≈ 2 ms (small sizes are dispatch-bound: use P ≤ 16 there). Not measured: memory-bandwidth saturation at 128 workers (each step streams ~(3 order + 3) × nm·n·16 B ≈ 80 MB at M=603).
- **CFL (unchanged, by design):** explicit advection limits dt·1.5·M ≲ 0.7 (M=603: dt ≲ 8e-4; M=270: 1.7e-3). Implicit angular-MEAN advection (m-diagonal) was evaluated and not implemented: on the saturated orbit the m=0 swirl is |u_θ| ≤ 0.024 (zero time-mean, odd k only) vs O(0.4–1.5) from the m=±1 free stream, so it would relax the CFL by < 3 %. The limiting term is the free-stream m↔m±1 coupling, whose implicit treatment is the m-coupled Oseen factorisation shown infeasible at production in gal_pc (bm=1). Use the prolongation path below instead of long large-size transients.
- **Seed quality — `--rowb-dt` (recommended):** row B to first order in λ_e = ∂_t (B(0) + λ_e·dB/dλ_e, symbol FD; the SBDF formula discretises ∂_t of the traces, new level in the capacitance, history on the rhs; tested). Measured at 16,10, M=48, dt=0.005, K=16 (init from the saturated k=0-closure state, 400 time units, sat_tol 1e-5): gal_core |R| 5.0e-3 → **1.48e-4** (trace 5.0e-3 → 9.9e-5; |k|=1 5.0e-3 → 7.9e-5; interior 3.1e-5 → 1.1e-4, the looser sat_tol); St 0.1405026 → 0.1405130. Stable. At M ≥ 350 (exact DtN) dB/dλ_e is FD-consistent to 1e-10 (h = 2e-5…3e-4) but a pooled run with it is untested. `closure_project()` (exact per-k closure by re-solving only the trace dofs after the fit) was tried and is NOT used: the trace dofs move by 0.29 and the interior residual rises to 3.3 — the mismatch is global, not a trace fix.
- **Prolongation / restart:** `--init CK` starts from ANY gal_dns checkpoint (other M: m zero-padded/truncated; other radial layout: gal_newton.radial_transfer; keeps t and the drag mean D; resets the period measurement, so `--t_end` is absolute time and `--t_min` should skip ~50 time units). Tested (M 8→12 exact copy; pooled continuation ≡ serial). Recipe: saturate small, `--init` at the large size, relax briefly, sample.
- CLI: `python3 gal_dns.py --size E,p|doc80|doc80_small --M M --Re 65 --dt DT --tend T [--perturb 1e-2] --K K --out x.npz --resume ck.npz [--init other_ck.npz] [--workers P --threads 8] [--rowb-dt] [--sat_tol 1e-6 --nper 4 --t_min T0] [--verify full] [--lift|--no-lift] [--prolong SPEC]`. Resumes if `--resume` file exists (pooled runs resume serial checkpoints and vice versa; physics/size mismatch → exit 6). Exit 2 = not saturated by --tend, 7 = signal, 9 = worker died (all three resume). Output = gal_seed_spec packed format (gal_newton `--seed`). `GAL_DNS_MEMDEBUG=1`: per-worker RSS during factor.
- Sandbox validation (16,10, M=48, Re=65, 1 core, 0.014 s/step at dt=0.01): shedding saturates by t≈420 (sat_tol 2e-3) / 1290 (1e-6). St=0.14050, Cd mean 1.3908, CL amp 0.1516 (Williamson St(65)=0.1408). gal_core residual of x̄ (|R(0)|=11.1): K=8 loose-sat 0.26; K=16 tight-sat interior 2.31e-4 (dt 0.01) → 3.06e-5 (dt 0.005): ratio 7.5 ≈ 2³ (SBDF3). Truncating to K=8 costs k6–8 ≈0.16: use K≥16 at this size.
- Cost model (old serial, doc80, 1 thread): RSS ≈ 0.12+0.0074·M GB; the serial path still factorises the whole block-diagonal at once — for M ≳ 150 use `--workers` (also for memory).
- **Pod recipe (v2):** (1) `python3 gal_dns.py --size 16,10 --M 48 --dt 0.01 --tend 2500 --K 16 --sat_tol 1e-6 --rowb-dt --resume dns1_ck.npz --out dns1.npz --verify full --workers 8` (~20 min serial, less pooled); (2) production seed: `python3 gal_dns.py --size doc80 --M 603 --dt 7e-4 --tend <t1+150> --t_min <t1+60> --K 25 --sat_tol 1e-5 --nper 3 --rowb-dt --init dns1_ck.npz --resume dnsP_ck.npz --out dnsP.npz --workers 120 --threads 8` (t1 = t of dns1_ck; raise tend to t1+400 per the relaxation note). **Relaxation after a size change is SLOW (measured):** 16,10,M48 (saturated, St 0.14050, amp 0.1517) `--init` → 16,12,M64 (dt 0.005): after 190 time units still drifting monotonically (amp 0.1465, St 0.13929, Cd 1.369, rates ~1e-3 per 10 units) — the small-size orbit is not close to the larger-size one (row-B symbol / M dependence), so budget 300–400 time units after prolongation: M=603 ≈ 4–5e5 steps ≈ 4–6 h modelled on 128 cores; M=270 ≈ 2.4e5 steps ≈ 1–1.5 h. Prefer an intermediate stage. (3) `GAL_PC_MODE=oseen python3 gal_newton.py --seed dns1.npz --size 16,10,48,16 --out n1.npz --tol 1e-10` etc. as before.

**v27 (2026-09-28, overnight):** `gal_core.set_re` prunes `_CACHE` of other-Re Cores; `gal_core.reset_state()`.
`defect_dd.apply_meta_anchor(meta)` and `defect_dd.load_xbar(path, size=None)` (freezes `meta.dtn_anchor`, checks meta,
unpacks); `DDDefect` closure cache keyed on the anchor; `dd_bounds runtime-prod` uses `load_xbar`. `gal_bc.closure_for`
rounds Re to 12 significant digits. tests: `conftest.py` resets gal state per module; test_newton sets Re=10 via
`set_re` (no import-time `GAL_RE` env mutation, which leaked into later modules/subprocesses);
`test_defect_dd::test_apply_meta_anchor`, `test_exact_dtn_anchor_subprocess` (checkpoint anchor → float/arb sync).

## ENRICH (v90 pieces + v91 integration, 2026-10-02) — see ENRICH_SPEC.md (incl. "v91 changes")
## P1 — gal_basis.RadialBasis enrichment (ENRICH_SPEC v90)
- `RadialBasis(elems, p, ..., enrich=(r_e, {k: kappa_k}, minw))` (dict ⇒ v90; list ⇒ frozen v89 path, bit-identical).
  Enriched e: a_e ≥ r_e (−1e-12 tol), h_e·Re κ_1/(2π) ≥ minw, e ≠ lift_elem, e ≠ E−1, p_e ≥ 6. Attributes:
  `n_poly, n_enr, enr_slice, enrich_idx[(e,n)], enr_elems, kap`, `kappa(k)` (missing k ⇒ k·κ_1), `dof_elem`;
  `_pieces[e]` gets `(j, ('X', n))`. `qextra` set as interim hint for the current quad body (P2 owns quad).
- `eval(r, d=0, k=None)`: k=None ⇒ real, enr cols 0 (legacy, bit-identical); k given ⇒ complex; k=0 enr cols 0; k<0 = conj.
- `eval_all(r, d=0, K=None)` → (K+1, nr, n) complex, K default max(kap_dict). `eval_coeffs(c, r, d=0, k=None)`.
- `project(f, dfs=None, npts=None, k=None)`: k≠0 enriched ⇒ weighted least squares (Gram cond ~1e17 at κh≈10, p=12);
  k None/0 ⇒ enr coeffs 0, poly-only normal equations (unchanged when no enrichment).
- SPEC ISSUES: (1) §5.2 GAL_GRADE=40,11 with κ_1=0.42, minw=1: h=11 < 2π/0.42=14.96 ⇒ NO element enriched by default.
  (2) §5.5 unattainable for generic e^{iκr}·envelope: vertex functions stay polynomial, so nodal C² gluing limits
  accuracy; measured enriched vs plain errors equal within 2–5× (h=15,25; p=9..40). Only targets in the W class
  (wave × C²-bubble envelope) reach 1e-10 (tested). Real gain needs vertex (PU) enrichment, which §2 forbids.
  (3) poly bubbles of degree ≳κh nearly span W ⇒ severe ill-conditioning; P5/P6 should expect it.

## P2 — oscillatory quadrature (gal_oscquad.py, RadialBasis.quad)
- `gal_oscquad.nodes(e, a, b, p, kmax_eff, D=None, nmin=0)` -> (xi, w) on [-1,1]. omega = 1.5*kmax_eff*(b-a), D = 2p+6 default.
  n = smallest n >= (D+2)//2 with B(n,D,omega) <= TOL = 2^-56; max with nmin. Records `_REC[e] = (n, D, omega)`.
  Nodes/weights: Newton-refined in 40-digit mpmath, cached per n (`gl(n)`); numpy leggauss weights were ~1e-14 rel off.
- `qerr_bound(e)` (or `qerr_bound(n=, D=, w=)`): rigorous bound, |int_{-1}^1 P_D e^{i w xi} - GL_n| <= qerr_bound * ||P_D||_inf[-1,1],
  B = (64/15) rho^{D-2n} e^{w(rho-1/rho)/2}/(rho^2-1) (Trefethen Thm 4.5 + Bernstein), rho dyadic near-optimal, evaluated in
  arb (python-flint) upper(). r-integral: multiply by h_e/2. For |omega| <= w (any harmonic sum up to the cubic term).
  Caveat for P10: valid for float-rounded nodes only up to roundoff of the GL weights/nodes (~ulp); dd use should rebuild rule in dd.
- `RadialBasis.quad(npts)`: elements in `self.enr_elems` (P1 attr) with `self.enrich = (r_e, kap_dict, minw)` (dict) use
  `nodes(e, a, b, p_e, max|kap|, D=max(2p_e+6, 2n-1), nmin=n)`; all other elements / enrichment off: bit-identical to before.
  v89 tuple-list form keeps the legacy `qextra` path.

## SIZE SPEC — radial wave enrichment token (P3, ENRICH_SPEC v90, 2026-10-02)
| form | basis | n_radial |
|---|---|---|
| `E,p,M,K[,Lx][,Gr:h],Xr_e:k1[:k@kap_k...][:wminw]` | make_basis → `RadialBasis(..., enrich=enrich_args(tok, K))` | n_poly + n_enr |
- Env `GAL_ENRICH="r_e,kappa1[,k:kappa_k ...][,w=minw]"` (unset/"0" = off) is the default for string specs only (like
  `GAL_GRADE`); meta dicts / `spec` never take it. `X0` = explicitly off; `size_str` emits `,X0` only when the env is on.
- Canonical token from `_enrich_tok` only: repr floats, complex as `re±imj`, k entries ascending with `@`, entries equal
  to the default k·κ_1 dropped, `:w` omitted when minw = 1. Token order in the string is free; canonical order is
  `E,p,M,K[,Lx][,G..][,X..]`.
- `enrich_args(tok, K=None)` → `(r_e, {k: kappa_k}, minw)`; with K the dict is filled for k = 1..K. Legacy v89 `W…`
  tokens still parse (frozen) and return the old `(r_e, [kappa...], minw)` list form; W ≠ X specs.
- `_core_for` tags `Core.enrich_tok` (None if off). `gal_pc_par.cache_key` adds `meta['enrich']` only when on ⇒ with
  GAL_ENRICH unset size_str / x_len / cache meta are bit-identical. `GAL_PC_THREADS`, `GAL_PC_CORES`, `GAL_PC_THR_GB`
  are in `_ENV_IGNORE` (speed only).
- `check_meta` refuses any spec mismatch incl. enrichment token (also for spec-less meta dicts carrying `enrich`);
  doc80 + enrichment → ValueError.
- Tests: `python3 enrich_work/P3/tests/test_enrich_P3.py` (8 tests, ~2 s).

## v91 integration — PU enrichment API (supersedes the P1 SPEC ISSUES note above: PU enrichment adopted)
- `RadialBasis(..., enrich=(r_e, {k: kappa_k}, minw[, nb]))`, nb default `gal_basis.ENRICH_NB_DEFAULT = 0` (None = all).
  Attributes: `enr_r0, enr_nb, enr_local[e] = [(j, spec)]` (spec ('B', n) | ('H', cf) | ('R', cf, r_i)), `enrich_idx[(e,n)]`
  (bubbles), `enrich_vidx[(i,q)]` (shared interior vertices), `enrich_ridx[(i,q)]` (boundary ramps), `qrec[e]` (quad rule).
- `project(f, k=None, rcond=None, stable=False)`; `eval/eval_all/eval_coeffs` unchanged in signature.
- gal_core: `enrich_nb(tok)`, `enrich_env(tok)`; env `GAL_ENRICH=...,b=N|all`; token `:bN|:ball`.
- dd_bounds: `enrich_sup(a, b, spec, kappa, d, r0=None)`, `cert_enrich_bounds(basis)` over `enr_local`;
  defect_dd: `dd_enrich_W(r, a, b, spec, kappa, d, r0=None)`, `enrich_qerr(basis, e)`.
- kappa.py: `MEASURED_R300`, `PROD_GAL_ENRICH`, `PROD_GAL_GRADE`.

## ZONE P5 (gal_jac, jcheck; staged in zone_work/P5)
- `gal_jac.block(core, c, Om, k, kp, bm=None, compact=False)`: `compact=True` → `{(m, dm): ndarray (n_m, n_{m+dm})}` (rows act[m], cols act[m+dm]; streamed per output m, never forms (2M+1,n,n)); trace rows applied exactly. Works zone off too (n_m = n).
- `gal_jac.compact_to_csc(core, blocks)` → csc over active (m, j), m-major.
- Zone apply: `jac_array`/`_domega` mask inputs/outputs by `core.zone.act`; `jac_action` packs via `core.zone.pack/unpack`. `core.zone is None` ⇒ unchanged code path.
- jcheck.py: packing via Core.zone; extra "zone band k=0,1,K" directions across M_in.
## ZONE P1 — gal_zone.py
- `ZoneLayout(basis, K, r_d, M_in, M_out, parity=-1)`: `.i_d`, `.r_d` (node value), `.elem_M` (E,), `.act` (2M_out+1, n) bool,
  `.out_idx`, `.n_out`, `.n`, `.L` (field length), `.x_len` (= L+1, incl. Omega), `.n_m(m)`, `.idx(m)`, `.mask(c)`,
  `.pack(c)->(L,)` (field part only, no Omega), `.unpack(v)->dense c`, `.zone_of_point(r)` (r_d itself -> 0 = inner).
- `zone_bounds(basis, r_d) -> (i_d, r_node)`: ValueError unless interior non-lift node, >= 2 elems per zone. Uses basis.node_index if present (P4).
- `fixS_mrows(K, M)`: local fallback; defers to gf.fixS_mrows (P4) when present.
- Outer-active dofs are derived from element supports (basis._pieces), so they need no P4 `.support`. Enriched (X) bases raise ValueError.
- Production counts: n_out = 252 at r_d = 72.5 (x_len 2 464 905), 264 at r_d = 61.67.

## ZONE P2 (gal_core size/env, gal_pc_par key)
- `_env_zone()` -> raw `(r_d_str, M_in, M_out)` or None (GAL_ZONE unset/""/"0").
- `_zone_tok(r_d, M_in, elems, M_out=None, lift=False)` -> `'Z<repr(node)>:<M_in>'`; `'~r'` = nearest node; ValueError on non-node/boundary/lift node/<2 elems per zone/M_in>=M_out.
- `zone_args(tok)` -> `(r_d, M_in)` | None (`Z0`); `zone_env(tok_or_size, M_out=None)` -> GAL_ZONE string ("0" if off).
- `parse_size` dict key `zone=(r_d, M_in)` (absent when off); `size_meta` stores it as a list; `size_str` appends `,Z..` / `,Z0`.
- Refusals: doc80 + zone, X + Z, env M_out != M. `_core_for` sets `Core.zone_args` (P3 builds `Core.zone`). `check_meta` refuses zone mismatch.
- `gal_pc_par.cache_key` hashes `meta['zone']` token; GAL_ZONE stays keyed (not in `_ENV_IGNORE`).
- v93 integration: a size string may also carry `Z~r:M_in` (nearest node, as in GAL_ZONE); it canonicalises to `Z<repr(node)>:M_in`.
## ZONE P3 (gal_core Core / pack_x / unpack_x / x_len / residual)
- `Core(basis, K, M, ..., zone=ZoneLayout|None)`; `_core_for` builds it from the Z token. `Core.zone is None` ⇒ pre-v93 path, bitwise.
- Zone residual: inner chunks (r < r_d) at band M_in on the `gf.dealias_sizes(K,M_in,...)` grid, outer at M_out; `Core.zone_grid(z)`;
  `momentum(..., zone=0|1|2)` (2 = inner points, modes M_in<|m|≤min(2M_in,M) feeding the pressure-harmonic trace rows — the extra
  inner-point terms are kept: pressure harmonics make the trace test functions global). Inactive rows := 0.
- **Callers must pass the size:** `pack_x(c, Om, size)` (zone-packed only when size is given and zoned); `unpack_x`, `x_len`,
  `residual(x, size)` are zone-aware. Single-zone calls unchanged.
## ZONE P4 (gal_fourier / gal_basis helpers)
- `gf.fixS_mrows(K, M, parity=-1)` → |m| of each `gf.pack` row (gf order). `RadialBasis.node_index(r, tol)`, `.support(j)→(a,b)`, `.nodes`.
## ZONE P6 (gal_pc / gal_pc_par / gal_pcmf, v93)
- `OseenPC`: `C.zone` set => per k compact active (m,j) set (m-major, j asc), N_k = sum_m n_m; slab assembly (ZONE_SLAB=16 m;
  uses `J.block(..., compact=True)` {(m signed, dm): (n_m, n_{m+dm})}, else dense-row restriction fallback); closure kept/band
  restricted to active columns, Woodbury rows/Vc restricted; f32 => LU complex64 AND Woodbury Z complex64.
  `GAL_PC_REFINE=k` (default 0): k f64 refinement steps vs B_eq (complex64, +~1.7 GB production; modelled as refine_B).
  apply/_field take zone-packed vectors (ZoneLayout.pack/unpack); J.border vectors of single-zone length are restricted.
  `C.zone is None` => bitwise the v92 PC. Pool/threads paths unchanged (bitwise P,T-independent, tested).
- `pc_memory_gb(size)`: Z token => `_oseen_zone_memory` (mode oseen only, else ValueError); detail adds N_k, n_out, x_len,
  krylov = 8 x_len (restart+20), parent 2 GB, production. `zone_layout(size)`, `_zone_split(size)`.
- CLI `python3 gal_pc.py memory SIZE 1 --mode oseen --dtype f32 [--restart 60] [--cap 55]`: prints `production:` line; exit by production vs cap.
- gal_pc_par: cache_key meta "zone"; cache stores/loads B_eq. gal_pcmf: zone refused (NotImplementedError).
- v93 integration: `make_pc` selects mode `oseen` automatically for a Z size when neither `mode=` nor GAL_PC_MODE is given.
  Production memory 54.05 GB assumes Krylov restart 60 (P6 model 8·x_len·(restart+20)); see gal_newton zone defaults (P8 section).
  `GAL_PC_REFINE` (f32 refinement) is 0 = off by default.
## ZONE P7 (gal_bc tables / trace)
- `gal_bc.assert_trace_active(core)`: trace/lift dofs at R active for every |m| ≤ M_out (raises otherwise).
- `gal_bc.assert_tables_cover(closure, M_out, K)`: exact DtN tables (a313 k=0, a326 k≥1) have shape (2M_out+1)².
- `gal_bc.table_plan(M,K,R,Re,Os)`, `table_estimate(...)`; CLI `python3 gal_bc.py tables --M 400 --K 8 --Omega Os [--procs 14] [--dry]`
  (prints the wall estimate; P7: M_out=400 ≈ 3.2 h wall on 14 procs). a313/a326/gal_bc_k1patch/gal_dtn_k1 unchanged.
- seed writer (`gal_bc.py` seed path) packs with the size (zone-masked) — v93 integration fix.
## ZONE P8 (gal_newton / seeds / DNS / drivers)
- `gal_newton.prolong_gal(x, src, dst, log)`: single→zone (resize, radial transfer, `zone_cut`), zone→single (exact embedding),
  zone→zone via dense; output packed **for dst** (`pack_x(c, Om, dst)`, v93 integration fix). `zone_cut(c, zl, log, tol=1e-6)`,
  `LAST_ZCUT={abs,rel}` (WARN above 1e-6 rel), `zone_tok(size|meta)` (meta dicts read `zone` directly), `check_zone_meta(meta, size)`.
- Checkpoint meta: `size.zone=[r_d, M_in]`, `zone`, `gal_zone` (GAL_ZONE string). Resume with another zone ⇒ exit 6 (input).
- **Krylov defaults under a zone (v93 integration):** `--gmres-restart` 60, `--defl-k` 10 (`ZONE_GMRES_RESTART`, `ZONE_DEFL_K`);
  unset otherwise = 300 / 60 as before. krylov_bytes = 8n(restart+13+4k): production x_len 2 464 905 ⇒ 300/60 10.9 GB,
  150/30 5.6 GB (total ≈ 58 GB > 55 — does not fit), 60/10 2.07 GB (total ≈ 54.5 GB).
- gal_dns, gal_seed_{hopf,spec,ff}: refuse GAL_ZONE / Z (exit 6). final300.sh / run_gal.sh: `ZONE=` (newton/def350/defect_dd only);
  production default recommendation `ZONE=~61.67,192,400` (node 61.67; 72.5 misses 1.6e-5 at M_in=192).
## ZONE P9 (def350 / resid340 / trace232 / gal_core.diagnostics)
- def350 on a Z checkpoint: per-element band M_e; keys `zone` {r_d, M_in, M_out}, `zgap`, `zclamp`, `B_edge_int_inner`, `B_edge_int_outer`.
  `diagnostics(r, size)` unpacks zone residuals (key `zone`). Off ⇒ bit-identical outputs (tests/test_zone_P9.py vs tests/zone_ref).
## ZONE P10 (defect_dd / dd_bounds / dd_tables / gal_checks / b8_orbit)
- defect_dd: `zone_of`, `assert_inactive_zero` (exact 0, else ValueError), `zone_mask_rows`, `zone_pack`, `interface_consistency`
  ({abs, h3_bound}); dd residual of a zone core = single-zone dd residual restricted to act (exact).
- dd_bounds: `elem_bands(core)` (= zone.elem_M), `zone_tail_bounds`, `runtime_bound(...)['zone']`. dd_tables `_key` hashes the zone.
- gal_checks: `zone_dof_keys(basis, zone)` (`'zo'` for outer-only modes), `zone_check`; `Checks.pack` packs with the size (v93 fix).
- b8_orbit.py: accepts Z sizes via gal_core (`zone_keep`).
