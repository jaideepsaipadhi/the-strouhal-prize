# ZONE_RUNBOOK — pod run of the two-zone R=300 final orbit (final test, 2026-10-02)

Bundle: `zone94.tgz` (code only, no npz/caches), paths rooted `cyl/prod/final_proof/...`. Read with ZONE_SPEC.md (§11 #8 v2,
updated here) and ZONE_VERIFY.md (Fix A, Fix B, Final test).

## 0. Unpack
```
cd /workspace && md5sum zone94.tgz        # must match the md5 given at hand-off
tar xzf zone94.tgz                        # -> /workspace/cyl/prod/final_proof/scripts/{gal,a313,a326,a350,a339,a232}
cd /workspace/cyl/prod/final_proof/scripts/gal
python3 tests/test_bc.py && python3 -m pytest -q tests/test_zone_P1.py tests/test_zone_P2.py tests/test_zone_P6.py   # 1-2 min smoke
GAL_R=300 GAL_GRADE=8,4.5,40,11 python3 gal_pc.py memory '8,14,400,8,L0,G8:4.5:40:11,Z~61.67:192' 1 --mode oseen --dtype f32 --cap 58
#   expect: pc 53.40 + krylov(restart 40, defl 2) 1.22 + parent 2.0 = 56.62 GB, rc 0 (rc 4 at --cap 55)
```
**Memory — read this first.** The final test found that an all-f32 zone PC is useless at k=0 (solve error ~100% vs f64,
GMRES diverges with exact DtN; cause: near-null m=0 flux mode of the k=0 block without its closure part, capacitance
cond ~6e11). gal_pc now factorises **k=0 in complex128, k≥1 in complex64** (`GAL_PC_K0_F64=1`, default). Cost +3.6 GB:
production 61.67/192 = **56.62 GB modelled — over the 55 GB policy**, 14 GB under the 71 GB cgroup. Choose one:
- **A (recommended, accuracy):** keep `ZONE=~61.67,192,400` and run with `PC_CAP=58 MEMCAP=62` (nothing else on the pod).
- **B (policy-clean):** `ZONE=~61.67,176,400` = 54.27 GB at cap 55 (margin 0.7 GB; inner band edge weaker than 192 —
  def350 decides).
- `GAL_PC_K0_F64=0` gives the old 52.98 GB but does NOT converge (verified tiny) — do not use.
Production layout: `GAL_R=300 GAL_GRADE=8,4.5,40,11`, size `8,14,400,8` (E=8 P=14 M=400 K=8), `ZONE=~61.67,192,400`
→ token `Z61.66666666666667:192`, n_out 264, x_len 2 507 337, oseen PC bm=1 f32, implicit Woodbury, GMRES(40) defl 2.

## (i) Exact DtN tables k=0..8 at M_out=400 (~4–6 h wall, 14 procs)
k≠0 tables are built at the anchor Ω* = the seed's Ω (exact float; final300 picks the same hex). Pre-build them so final300
finds them (it builds anything missing itself, with the same names, in `gal/_dtncache`):
```
cd /workspace/cyl/prod/final_proof/scripts/gal
OS=$(python3 -c "import numpy as np;print(repr(float(np.load('/workspace/R300_g92.npz')['x'][-1])))")
GAL_R=300 python3 gal_bc.py tables --M 400 --K 8 --Omega $OS --R 300 --Re 65 --procs 14 --dry      # estimate only
GAL_R=300 OMP_NUM_THREADS=1 nohup python3 gal_bc.py tables --M 400 --K 8 --Omega $OS --R 300 --Re 65 --procs 14 \
      > /workspace/tables400.log 2>&1 &
grep wrote /workspace/tables400.log            # 9 lines when done: dtnK0arb_v1_M400_R300.0_Re65.0.npz + dtnKarb_..._k1..k8_Om<hex>.npz
```
Model: 44.7 core-h (from the measured M=128 k=0 build, ∝ M^1.4, ×1.6 for `--deriv`), builds sequential at 14 procs each,
eff 0.8–0.5 ⇒ 4.0–6.4 h. `--dry` measures a k=0 M=200 build first (>10 min) unless `_dtncache/tables_measure.json` has one;
`--t-meas 1184 --measure-M 128` skips it. If Newton later moves Ω by >1e-5 final300 rebuilds k=1..8 at the new Ω (step 4,
another ~3.5–5.5 h) — unavoidable, it is the Taylor-validity window of doc 326.

## (ii) Newton from /workspace/R300_g92.npz into the zone layout (final300.sh, exact tables)
```
cd /workspace/cyl/prod/final_proof/scripts/gal
export GAL_PC_CORES=15          # cores visible to the PC (see note below)
W=/workspace SEED=/workspace/R300_g92.npz GRADE=8,4.5,40,11 E=8 P=14 M=400 K=8 ZONE=~61.67,192,400 \
  PROCS=14 PCP=1 MEMCAP=62 PC_CAP=58 TOL=1e-11 JC_HOURS=3 ZONE8=proxy \
  nohup bash final300.sh > /workspace/final300_zone.out 2>&1 &
#  option B (≤55 GB): ZONE=~61.67,176,400 MEMCAP=60 PC_CAP=55
tail -40 /workspace/final300_zone.out
```
- final300 itself exports `GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_GRADE=$GRADE GAL_DTN_K0=arb GAL_DTN_KNZ=arb
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GAL_THREADS=1 GAL_ETA_MAX=1e-2 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_PC_CAP_GB=$PC_CAP`,
  `GAL_DTN_KNZ_OMEGA=<Om* hex>` after the anchor, and `GAL_ZONE` only to the post-Newton steps (from the checkpoint meta).
  Do not export GAL_ZONE yourself.
- `GAL_PC_CORES=15` is inherited (final300 does not touch it). With the zone path (`PCP=1`, no `GAL_PC_THREADS`, no
  `GAL_PC_CACHE`) it is **inert**: it only sizes the gal_pc_par worker/thread guard. Never pair it with `PCP>1`, `PCP=auto`
  or `GAL_PC_THREADS>1` under the zone, because that path stores the Woodbury Z and breaks the memory budget.
- With ZONE set final300 exports `GAL_PC_DTYPE=f32` and `GAL_PC_PROCS=1` itself (unless PCP/PC_DTYPE are given).
- `PCP=1`: the budget assumes the SEQUENTIAL PC path (gal_pc_par with GAL_PC_PROCS>1 still stores the Woodbury Z;
  it warns). Do not raise PCP under the zone.
- Seed is the single-zone graded orbit (G8:4.5:40:11, M ≤ 192 expected). gal_newton prolongs it: single→zone zero-pads to
  M_out and cuts the inactive dofs; the log line `zone cut removed rel …` is the seed content above M_in inside r_d
  (WARN above 1e-6 is informational; a seed with M ≤ 192 gives exactly 0).
- Steps: 0 regression · 1 seed · 2 tables (reused) · 3 Newton · 4 re-anchor if |Ω−Ω*|>1e-5 · 5 def350 · 6 resid340 ·
  7 jcheck · **8 spec #8** (new, automatic when ZONE is set; `ZONE8=0` skips it) → summary.
- Step 8 (`ZONE8=proxy`, production default) truncates the zone orbit to single-zone M_in (`a350/zone8_proxy.py`), runs
  def350 on it and judges `a350/zone8_def350.py ZONE.json TRUNC.json ZONE.json --res=0.05`. Single M_out=400 (96 GB) and even
  single M_in=192 exceed the budget (single-zone f32 has the same k=0 defect and no K0 fix; f64 PC ≈ 79 GB), so the zone
  orbit is the M_out reference on outer elements (res 0.1→0.05 for that self-reference; at R=100 it selects exactly the
  elements/gains of the full three-orbit judge). The truncation is a conservative LOWER bound on the gain (R=100: 11.0×/7.2×
  vs true 15.6×/10.6×), so the proxy is reported (`zone8 INFO(...)`), not gated. **If the proxy shows ≥10× on the resolved
  elements, #8 holds.** If it shows less, the gated `ZONE8=full` (child single-zone M_in run) is refused at production size;
  it needs a >80 GB node (`ZONE8_FORCE=1 ZONE8_CAP=…`) — otherwise report the proxy numbers as the #8 evidence.

## (iii) Acceptance — how to read the summary
```
==================== FINAL300 SUMMARY  (8,14,400,8, GAL_GRADE=8,4.5,40,11, ZONE=~61.67,192,400, DRY=0, Om*=…) ====
  regress   PASS
  newton    PASS(|R|=…)             ≤ TOL=1e-11, checkpoint size must carry Z61.66666666666667:192 (else 'FAIL(zone lost)')
  def350    PASS|FAIL               351 regional targets: [1,9] 4.5e-7, [9,45] 2.2e-6, [45,190] 1.6e-5, [190,300] 6.9e-6
  resid340  PASS                    'BOUNDARY-LAYER ARTEFACT in the last strip: no', zone lines seen
  jcheck    PASS(worst … rel err)   ≤ 1e-8 (spec #4) at the best h, over all directions incl. the M_in band
  zone8     INFO(proxy, lower bound, not gated: (B) n outer elements resolved …; min gain …x)   [ZONE8=full: PASS/FAIL, gated]
  OVERALL   PASS
```
- `$W/final300_G…/regions.txt`: per region B_sm/B_nd/total vs target, and per failing element `diag e.. M_e .. |m|>M_e share`.
  **ANGULAR** on an inner element (r < 61.67) ⇒ M_in too small (fallback b); ANGULAR on outer ⇒ M_out limited; RADIAL ⇒ h/p.
- `$W/final300_G…/def350.log`: `(zone)` lines — `zgap` (out-of-space content on inner elements, part of the band-edge sum)
  and `zclamp` (§2 cut estimate, rel should be ≲ 1e-5; larger ⇒ move r_d out, fallback c).
- `$W/final300_G…/zone8.txt`: table per element. (A) inner z/s(M_in) ≤ 1.5 (a ratio < 2/3 is reported as "zone better":
  the single-M_in orbit is globally less accurate); outer z/s(M_out) ≡ 1 here (self-reference). **(B) must be non-empty and
  PASS (min gain ≥ 10×)**; B N/A at production means M_out=400 resolves no outer element — report it, it is then not a zone
  defect but the far-wake band limit.
- Memory: newton log prints rss/mem per step; model 56.62 GB (A) / 54.27 GB (B), unmeasured — watch the first PC build.
- GMRES(40): the tiny case needed 71–114 its/step; if a step hits `--gmres-maxiter` repeatedly, see fallback (d).

## (iv) Fallbacks (each one a re-run of the (ii) command with the change; tables at M=400 are reused unless M changes)
a. **h1=5.5 grading**: `GRADE=8,5.5,40,11` (= `GAL_GRADE=8,5.5,40,11`, set by final300 from GRADE) (coarser near cylinder ⇒ fewer inner elements; re-check the node: list nodes with
   `GAL_R=300 GAL_GRADE=8,5.5,40,11 python3 -c "import gal_core as gc;print(gc._core_for('8,14,400,8').basis.nodes)"` and pick
   `ZONE=~<node near 60>,192,400`). Seed is prolonged radially (radial_transfer) automatically.
b0. **M_in 176** (= option B) if the pod must stay ≤ 55 GB.
b. **M_in 224**: `ZONE=~61.67,224,400` if def350 shows ANGULAR inner elements or zone8 (A) inner > 1.5.  Memory first:
   `GAL_R=300 GAL_GRADE=8,4.5,40,11 python3 gal_pc.py memory '8,14,400,8,L0,G8:4.5:40:11,Z~61.67:224' 1 --mode oseen --dtype f32 --cap 62`
   — measured model (v94): pc 58.03 + krylov 1.28 + parent 2.0 = **61.31 GB**: needs MEMCAP ~66 on the 71 GB cgroup; otherwise lower r_d instead (c).
c. **r_d**: `ZONE=~72.5,192,400` (55.44 GB: n_out 252; inner defect ≈4e-5 > 1.6e-5 target on [45,190] per the
   362 model) or a smaller node (`~50.8,192,400` etc.: more outer dofs → memory check as in b).
d. Krylov: `--gmres-restart`/`--defl-k` are gal_newton args; final300 uses the zone defaults 40/2. Raising restart costs
   8·x_len·(restart+13+4k) B (restart 60 defl 10 ⇒ 55.8 GB total: does NOT fit).
e. Out of memory at PC build (exit 12/GalPCMemoryError): check `PC_CAP`/`MEMCAP` (A needs 58/62), `PCP=1`, no other job;
   else option B.
f. Resume: rerun the same (ii) command; gal_newton resumes from the checkpoint (a different ZONE exits 6 by design).


## (v) Local evidence (v94 hand-off, 2026-10-02, 2 cores)
- `bash zone8_demo.sh` (R=100, `8,6,24,2`, `ZONE=~10.04,12,24`, about 2 min): it auto-reports spec #8 on one Ω branch.
  - Ω: sMout 0.4558031135, and sMoutB rebuilt from the zone orbit gives the same value (|ΔΩ| 6e-14).
  - Outer band-edge gain zone vs single M_in: e4 **15.6×**, e5 **10.6×**, e6 2.6×, e7 1.6×. The aggregate is 2.1×.
  - (A) PASS, (B) PASS: DEMO PASS.
  - With `SIZE=8,6,40,2` (M_out 40) the gains are 32.0× / 10.9× / 11.8× / 2.7× and the aggregate is 4.0×. (A) fails on e5 (z/s(M_out) 1.98), because the M_in=12 inner zone feeds into the first outer elements.
- `DRY=1 bash final300.sh` (ZONE `~60,12,24`, ZONE8=full, JCHECK on): **OVERALL PASS**.
  - newton |R| 1.05e-11; jcheck worst 6.1e-13 over 10 dirs.
  - zone8 (full, gated): (A) PASS, (B) 15.4×.
- Memory model (`gal_pc.py memory`, f32, k0 complex128, implicit Woodbury, GMRES 40/2, parent 2 GB):

  | r_d / M_in | GB |
  |---|---|
  | 61.67/192 | 56.62 |
  | 61.67/176 | 54.27 |
  | 72.5/192 | 55.44 |
  | 61.67/224 | 61.31 |
  | 61.67/192 all-f32 (diverges, do not use) | 52.98 |
