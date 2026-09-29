"""gal_pc demo on the REAL Galerkin operators at Re=65 (gal_core R, gal_jac J, gal_pc.make_pc).
python3 tests/pc_newton_demo.py [E,p,M,K]   (~3-8 min on a loaded 2-core box)
 (1) GMRES its to 1e-8 (right PC, restart 300) at the seed state, kc = 0, 1, K (full m-band).
 Env: GAL_PC_KC (gal_newton hook), SKIP1=1 skips (1), NOPC=1 adds the unpreconditioned run.
 (2) gal_newton on the residual-shifted problem R~(x)=R(x)-R(x*) (x* = seed), start x*+1e-2 perturbation.
 (3) gal_newton on the TRUE residual from the seed, 4 steps (informational: seed is N=24 spec, unresolved)."""
import os, sys, time
os.environ.setdefault("GAL_RE", "65")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE)); sys.path.append('/root/cyl/prod')
import warnings; warnings.simplefilter('ignore')
import numpy as np, scipy.sparse.linalg as spla
import gal_core as gc, gal_jac as J, gal_pc, gal_newton as gn

size = sys.argv[1] if len(sys.argv) > 1 else "4,8,6,2"
E, p, M, K = map(int, size.split(','))
import gal_seed_spec as gs, spec_core as sc
S = sc.Spec(24, 25, 2)
out = gs.project(S, np.load('/root/cyl/prod/orbit65_N24_Np25_K2.npy'), M=M, elems=gc.make_elems(E), p=p, Kg=K)
gc.set_phase_ref(size, out['c']); xs = gc.pack_x(out['c'], out['Omega']); N = len(xs)
print(f"size {size} N={N} Omega={out['Omega']:.5f} |R(seed)|={np.linalg.norm(gc.residual(xs, size)):.3e}", flush=True)

A = spla.LinearOperator((N, N), matvec=lambda v: J.jac_action(xs, v, size), dtype=float)
rhs = np.random.default_rng(3).standard_normal(N)
def its(P):
    c = [0]; AP = A if P is None else spla.LinearOperator((N, N), matvec=lambda y: A @ P.apply(y), dtype=float)
    y, _ = spla.gmres(AP, rhs, rtol=1e-8, restart=300, maxiter=1, callback=lambda r: c.__setitem__(0, c[0]+1),
                      callback_type='pr_norm')
    x = y if P is None else P.apply(y)
    return c[0], np.linalg.norm(A @ x - rhs)/np.linalg.norm(rhs)
if os.environ.get("NOPC"): print("(1) no pc: its=%d rel=%.1e" % its(None), flush=True)
for kc, bm in ([] if os.environ.get("SKIP1") else [(0, None), (1, None), (K, None)]):
    t = time.time(); P = gal_pc.make_pc(xs, size, memcap=2e9, bm=bm, kc=kc)
    n, r = its(P); print(f"(1) kc={kc} bm={bm} (planned {P.report['bm'][:3]}...): its={n} rel={r:.1e} "
                         f"LU {P.report['lu_bytes']/1e6:.1f} MB build+solve {time.time()-t:.0f}s", flush=True)

prob = gn.load_galerkin_problem(size)
r0 = gc.residual(xs, size); base = prob.residual
prob.residual = lambda x: base(x) - r0
rng = np.random.default_rng(5); x0 = xs.copy(); x0[:-1] += 1e-3*np.abs(xs[:-1])*rng.standard_normal(N-1)   # 0.1% relative, Omega exact
t = time.time()
x, info = gn.newton_krylov(prob, x0, tol=1e-10, maxit=10, log=lambda s: print("   ", s, flush=True))
print(f"(2) shifted: converged={info['converged']} hist={['%.1e' % h for h in info['hist']]} {time.time()-t:.0f}s", flush=True)

prob = gn.load_galerkin_problem(size); t = time.time()
try:
    x, info = gn.newton_krylov(prob, xs, tol=1e-10, maxit=4, log=lambda s: print("   ", s, flush=True))
    print(f"(3) true R from seed: hist={['%.1e' % h for h in info['hist']]} Omega={x[-1]:.5f} {time.time()-t:.0f}s")
except Exception as e:
    print("(3) true R:", type(e).__name__, e)
