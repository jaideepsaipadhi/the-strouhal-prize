"""846c: drive Gamma / Gamma^T through gstage processes; dot test."""
import os, sys, subprocess, numpy as np, time
here = os.path.dirname(os.path.abspath(__file__)); T = '/tmp/gam'; os.makedirs(T, exist_ok=True)
def run(side, op, a, b):
    t = time.time(); r = subprocess.run([sys.executable, '-u', os.path.join(here, 'gstage.py'), side, op, a, b], capture_output=True, text=True, env=dict(os.environ, PCK='6'))
    tail = [l for l in r.stdout.splitlines() if 'gmres' in l or 'done' in l]
    print(side, op, '%.0fs' % (time.time() - t), tail[-1:] if tail else '', (r.stderr[-1500:] if r.returncode else ''), flush=True)
    if r.returncode: sys.exit(1)
L = lambda f: dict(np.load(f))
def add(A, B, s=1.0): return {k: A[k] + s * B[k] for k in A}
def nrm(A): return np.sqrt(sum(float(np.sum(abs(v) ** 2)) for v in A.values()))
def ip(A, B): return sum(float(np.real(np.vdot(A[k], B[k]))) for k in A)
NIT = int(os.environ.get('NIT', 3))
def gamma(dcf, out):
    run('C', 'P', dcf, T + '/p.npz'); Pd = L(T + '/p.npz')
    np.savez(T + '/dd.npz', **{k[3:]: v for k, v in Pd.items() if k.startswith('dd/')})
    run('W', 'fwd', T + '/dd.npz', T + '/dy0.npz'); dy0 = L(T + '/dy0.npz'); dy = dict(dy0)
    for i in range(NIT):
        np.savez(T + '/dyi.npz', **dy); run('C', 'Y', T + '/dyi.npz', T + '/ddy.npz'); run('W', 'fwd', T + '/ddy.npz', T + '/e.npz')
        e = L(T + '/e.npz'); new = add(dy0, e); print('  self-coupling iter %d: |dy_new - dy| / |dy| = %.3e' % (i, nrm(add(new, dy, -1)) / nrm(new)), flush=True); dy = new
    np.savez(T + '/pg.npz', **{('P/' + k[2:]): v for k, v in Pd.items() if k.startswith('P/')}, **{'y/' + k: v for k, v in dy.items()})
    run('C', 'G', T + '/pg.npz', out)
def gammaT(wf, out):
    run('C', 'GT', wf, T + '/gt.npz'); g = L(T + '/gt.npz')
    Pb = {k: v for k, v in g.items() if k.startswith('Pb/')}; z = {k[3:]: v for k, v in g.items() if k.startswith('yb/')}
    acc = None
    for i in range(NIT + 1):
        np.savez(T + '/z.npz', **z); run('W', 'adj', T + '/z.npz', T + '/db.npz'); db = L(T + '/db.npz')
        acc = db if acc is None else add(acc, db)
        if i == NIT: break
        run('C', 'YT', T + '/db.npz', T + '/zz.npz'); z = L(T + '/zz.npz')
    np.savez(T + '/pt.npz', **Pb, **{'db/' + k: v for k, v in acc.items()}); run('C', 'PT', T + '/pt.npz', out)
def gammaOm(out):   # 847: d g / d Omega (all explicit Omega paths, frozen grids), with the same self-coupling Picard
    run('C', 'Om', T + '/none.npz', T + '/om.npz'); O = L(T + '/om.npz')
    np.savez(T + '/ddO.npz', **{k[3:]: v for k, v in O.items() if k.startswith('dd/')})
    run('W', 'fwdOm', T + '/ddO.npz', T + '/dy0.npz'); dy0 = L(T + '/dy0.npz'); dy = dict(dy0)
    for i in range(NIT):
        np.savez(T + '/dyi.npz', **dy); run('C', 'Y', T + '/dyi.npz', T + '/ddy.npz'); run('W', 'fwd', T + '/ddy.npz', T + '/e.npz')
        e = L(T + '/e.npz'); new = add(dy0, e); print('  self-coupling iter %d: %.3e' % (i, nrm(add(new, dy, -1)) / nrm(new)), flush=True); dy = new
    np.savez(T + '/pg.npz', **{'P/' + k: v for k, v in {}.items()}, **{'y/' + k: v for k, v in dy.items()})
    run('C', 'GY', T + '/pg.npz', T + '/gy.npz'); gO = O['gO'] + L(T + '/gy.npz')['g']
    print('|g_Om| = %.4e (explicit %.4e)' % (np.linalg.norm(gO), np.linalg.norm(O['gO'])), flush=True); np.save(out, gO)
if __name__ == '__main__' and os.environ.get('OMCOL'): gammaOm(T + '/gOm.npy'); sys.exit(0)
if __name__ == '__main__':
    rng = np.random.default_rng(0); sh = (21, 353, int(os.environ.get('NC', '0')) or np.load('/tmp/gam/nc.npy').item())
    dc = (rng.standard_normal(sh) + 1j * rng.standard_normal(sh)) * 1e-3; np.savez(T + '/dc.npz', dc=dc)
    gamma(T + '/dc.npz', T + '/g.npz'); gv = L(T + '/g.npz')['g']
    w = rng.standard_normal(gv.shape) + 1j * rng.standard_normal(gv.shape); np.savez(T + '/w.npz', g=w)
    gammaT(T + '/w.npz', T + '/gT.npz'); gt = L(T + '/gT.npz')['dc']
    print('DOT TEST <w, G dc> %.10e   <G^T w, dc> %.10e' % (np.real(np.vdot(w, gv)), np.real(np.vdot(gt, dc))), flush=True)
