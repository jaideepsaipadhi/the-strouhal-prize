"""378 production: reduced (hybrid outer zone) Newton–Krylov at R0=300 from the M=128 orbit.
usage (pod, from scripts/a378):
  GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_GRADE=8,4.5,40,11 OMP_NUM_THREADS=14 \
  python3 prod_red.py SEED.npz SEED_SIZE SIZE R_D M_IN N_HERM S_HERM OUT.npz
e.g. SEED=/workspace/R300_orbit_23_14_128_8.npz SEED_SIZE=23,14,128,8  SIZE=8,14,1280,8,L0,G8:4.5:40:11,Z~61.67:256
     R_D=61.67 M_IN=256 N_HERM=70 S_HERM=0.7
Aborts if the frozen-column Fourier truncation at band M exceeds 1e-9 (raise M)."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from galred import *
import gal_newton as gn, scipy.sparse.linalg as spl
seed, ssz, S, rd, Min, nh, sh, out = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7]), sys.argv[8]
gn.set_re(float(os.environ.get('GAL_RE', '65')))
t00 = time.time(); say = lambda m: print(f"[prod_red {time.time()-t00:7.0f}s] {m}", flush=True)
x0 = gn.load_checkpoint(seed)[0]
xf = gn.prolong_gal(x0, ssz, S)                          # v101: straight into the zone layout (zone_cut); avoids building
say('seed prolonged OK')
os.environ.setdefault('TRUNC_MAX', '1e-9')
R = Reduced(S, r_d=rd, M_in=Min, n=nh, s=sh, log=say)
tr = max(R.trunc.values()); say(f"frozen-column truncation {tr:.2e}")
if tr > float(os.environ.get("TRUNC_MAX", "1e-9")): sys.exit(f"ABORT: truncation {tr:.1e} > 1e-9 at band M={R.M}; raise M")
                                                         # a second, non-zone Core at K=18, M=1280 (pure waste of memory/time)
y = R.red(xf); say(f"seed projection loss {np.linalg.norm(R.full(y) - xf)/np.linalg.norm(xf):.2e}, reduced N {R.N}")
if os.environ.get('RESUME') and os.path.exists(out):               # v101: restart from the last saved Newton iterate
    yr = np.load(out)['y']
    ob = str(np.load(out).get('orth_blocks', '0')) if hasattr(np.load(out), 'get') else '0'
    if len(yr) == R.N and ob == os.environ.get('RED_ORTH_BLOCKS', '0'): y = yr; say(f"RESUMED from {out}")
    elif len(yr) == R.N: say(f"RESUME skipped: checkpoint basis (RED_ORTH_BLOCKS={ob}) differs from this run")
    else: say(f"RESUME skipped: {out} has N {len(yr)} != {R.N}")
gc.set_phase_ref(S, gc.unpack_x(R.full(y), S)[0])
f = R.F(y); say(f"it 0 |F_red| {np.linalg.norm(f):.3e} Omega {y[-1]:.10f}")
tol = float(os.environ.get('TOL', '1e-11'))
rebuild, fresh = False, False
eta, nf_prev = float(os.environ.get('EW_ETA0', '0.1')), None    # v101: Eisenstat-Walker forcing terms (GMRES_EW=1)
for it in range(1, int(os.environ.get('MAXIT', '12')) + 1):
    for attempt in (0, 1):                                         # v109: one retry with a fresh PC if the stale one fails
      if it == 1 or rebuild: R.build_pc(y, use_cache=(it == 1 and attempt == 0)); say("  PC built"); fresh = True
      A = spl.LinearOperator((R.N, R.N), matvec=lambda v: R.Jv(y, v), dtype=float); Mr = spl.LinearOperator((R.N, R.N), matvec=R.pc_apply, dtype=float)   # v115: no dtype-probe matvec
      nl = [0]
      if os.environ.get('GMRES_RIGHT', '0') == '1':      # v119: right preconditioning -> GMRES monitors the TRUE residual
          AM = spl.LinearOperator((R.N, R.N), matvec=lambda u: R.Jv(y, R.pc_apply(u)), dtype=float); Mr_, A_ = None, AM
      else:
          Mr_, A_ = Mr, A
      du, info = spl.gmres(A_, -f, M=Mr_, rtol=(eta if os.environ.get('GMRES_EW') == '1' else float(os.environ.get('GMRES_RTOL', '1e-6'))), restart=200, maxiter=4,
                                     callback=lambda r: (nl.__setitem__(0, nl[0]+1), nl[0] % int(os.environ.get('GMRES_LOG', '10')) == 0 and say(f'    gmres {nl[0]} rel res {r:.2e}')), callback_type='pr_norm')
      dx = R.pc_apply(du) if os.environ.get('GMRES_RIGHT', '0') == '1' else du   # v119: progress line every 10 its
      lam, nf, ok = 1.0, np.linalg.norm(f), False      # v101: y and f now always correspond (old loop could desync)
      while lam > 1e-3:
          fn = R.F(y + lam*dx)
          if np.linalg.norm(fn) < nf: ok = True; break
          lam /= 2
      if ok or fresh: break
      say(f"  line search failed with reused PC (gmres info {info}, its {nl[0]}); rebuilding PC"); rebuild = True
    if not ok: say(f"LINE SEARCH FAILED (gmres info {info}, its {nl[0]}) |F| {nf:.3e}: at the floor, best iterate saved"); break
    y = y + lam*dx; f = fn
    say(f"it {it} |F_red| {np.linalg.norm(f):.3e} Omega {y[-1]:.10f} (gmres {nl[0]}, info {info}, lam {lam})")
    rebuild = nl[0] > int(os.environ.get('PC_REBUILD_ITS', '600')); fresh = False   # v109: damping alone no longer forces a 3h rebuild
    if os.environ.get('GMRES_EW') == '1':             # EW choice 2: eta = 0.9 (|F_new|/|F_old|)^2, safeguarded, floored for the final tol
        nfn = np.linalg.norm(f); e_new = 0.9*(nfn/nf)**2
        if 0.9*eta**2 > 0.1: e_new = max(e_new, 0.9*eta**2)
        eta = min(max(e_new, 0.5*tol/max(nfn, 1e-300), float(os.environ.get('EW_MIN', '1e-8'))), float(os.environ.get('EW_MAX', '0.1')))
        say(f"   next GMRES rtol (EW) {eta:.1e}")
    np.savez(out, y=y, x=R.full(y), orth_blocks=os.environ.get('RED_ORTH_BLOCKS', '0'), size=S, r_d=rd, M_in=Min, n_herm=nh, s_herm=sh)
    if np.linalg.norm(f) < tol: say("CONVERGED"); break
