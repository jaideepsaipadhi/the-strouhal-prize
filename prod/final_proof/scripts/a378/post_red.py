"""v116 post-convergence step 1 for the reduced (galred) orbit: orbit-side numbers that need no new theory.
usage: python3 post_red.py RED.npz [OUT_PREFIX]
  1. converged state: |F_red| (reduced residual), Omega, full gal residual |F| (unreduced, all rows).
  2. harmonic tail: ||c_k|| for k = 0..K, ratios ||c_k||/||c_{k-1}||, geometric fit on the top half, predicted ||c_{K+1}||.
  3. strong (pointwise PDE) vorticity residual via a374/hres at sample radii across inner and outer zones, per k,
     absolute and relative to max|zeta_k| at that radius.
  4. writes OUT_PREFIX_gal.npz (gal checkpoint: x + meta) so a350/def350.py can run on it, and OUT_PREFIX_post.json.
Env must match the run: GAL_R, GAL_RE, GAL_BC_M0 (run_prod.sh exports them). Read-only on RED.npz."""
import os, sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(SC, 'a374'), os.path.join(SC, 'gal')]
from galred import Reduced
import gal_core as gc, gal_newton as gn, gal_bc as gb, hres

src = sys.argv[1]; pre = sys.argv[2] if len(sys.argv) > 2 else os.path.splitext(src)[0]
z = np.load(src, allow_pickle=False)
S = str(z['size']); y = z['y']; rd = float(z['r_d']); Min = int(z['M_in']); nh = int(z['n_herm']); sh = float(z['s_herm'])
os.environ.setdefault('RED_ORTH_BLOCKS', str(z['orth_blocks']) if 'orth_blocks' in z.files else '0')
Re = float(os.environ.get('GAL_RE', '65')); gn.set_re(Re); t0 = time.time()
say = lambda m: print(f"[post_red {time.time()-t0:6.0f}s] {m}", flush=True)
R = Reduced(S, r_d=rd, M_in=Min, n=nh, s=sh, log=lambda *a: None)
x = R.full(y); c, Om = gc.unpack_x(x, S); C = R.C; Cf = C._zfull if hasattr(C, '_zfull') else C
K, M, n = Cf.K, Cf.M, Cf.n; out = dict(src=src, size=S, Omega=float(Om))

# 1. residuals
fr = R.F(y); out['F_red'] = float(np.linalg.norm(fr))
ff = gc.residual(x, S); out['F_full'] = float(np.linalg.norm(ff))
say(f"Omega {Om:.12f}  |F_red| {out['F_red']:.3e}  |F_full| {out['F_full']:.3e}  (K={K}, M={M}, n={n})")

# 2. harmonic tail
cn = np.array([np.linalg.norm(c[K + k]) for k in range(K + 1)]); out['c_norm'] = cn.tolist()
rat = cn[1:] / np.maximum(cn[:-1], 1e-300); out['ratio'] = rat.tolist()
ks = np.arange(K // 2, K + 1); A = np.polyfit(ks, np.log(np.maximum(cn[ks], 1e-300)), 1)
rho = float(np.exp(A[0])); out['tail_rho_fit'] = rho; out['c_K+1_pred'] = float(cn[K] * rho)
say("||c_k||: " + " ".join(f"{v:.2e}" for v in cn))
say("ratios : " + " ".join(f"{v:.2f}" for v in rat))
say(f"tail fit k={ks[0]}..{K}: rho {rho:.3f} per harmonic -> predicted ||c_{K+1}|| {out['c_K+1_pred']:.2e} "
    f"(v99/380: ratio ~0.28-0.33 measured; 4||c_(K+1)|| must sit below the Y1 share)")

# 3. strong residual samples
b = Cf.basis; NT = 4*M + 8; th = 2*np.pi*np.arange(NT)/NT; E = np.exp(1j*np.outer(th, np.arange(-M, M + 1)))
mfr = np.fft.fftfreq(NT, 1/NT); d2 = lambda f: np.fft.ifft(-mfr**2*np.fft.fft(f))
Rmax = float(b.nodes[-1]); radii = sorted(set([round(v, 3) for v in np.geomspace(1.5, 0.97*Rmax, 14)] + [0.97*rd, 1.03*rd]))
rows = []
for r in radii:
    rr = np.array([r]); ps = [np.tensordot(c, b.eval(rr, d), axes=([2], [1]))[:, :, 0] @ E.T for d in range(5)]
    Rr = hres.residual(ps, r, K, Om, Cf.nu, NT, base=hres.base_psi_d(r, NT, gb))
    zk = [-(ps[2][K + k] + ps[1][K + k]/r + d2(ps[0][K + k])/r**2) for k in range(K + 1)]
    ab = [float(np.abs(Rr[K + k]).max()) for k in range(K + 1)]
    rel = [ab[k] / max(float(np.abs(zk[k]).max()), 1e-300) for k in range(K + 1)]
    rows.append(dict(r=r, zone='inner' if r < rd else 'outer', abs=ab, rel=rel))
    say(f"r={r:8.2f} {'inner' if r < rd else 'outer'}  max_k abs {max(ab):.2e} (k={int(np.argmax(ab))})  "
        f"k=0,1,2 rel {rel[0]:.1e} {rel[1]:.1e} {rel[2]:.1e}")
out['strong'] = rows

# 4. gal checkpoint for def350 + json
meta = dict(size=S, size_spec=S, Re=Re, R=float(os.environ.get('GAL_R', '300')), bc_m0=os.environ.get('GAL_BC_M0') or None,
            gal_grade=os.environ.get('GAL_GRADE') or None, res=out['F_full'], note=f"post_red from {src}: galred r_d={rd} M_in={Min} n={nh}")
gn.save_checkpoint(pre + '_gal.npz', x, meta)
json.dump(out, open(pre + '_post.json', 'w'), indent=1)
say(f"wrote {pre}_gal.npz and {pre}_post.json")
say(f"next: python3 {os.path.join(SC, 'a350', 'def350.py')} {pre}_gal.npz --edge --json={pre}_def350.json")
