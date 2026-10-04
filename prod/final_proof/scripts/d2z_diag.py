"""57 sec 2: where does the one-step mass of the hybrid E (coupled k<=kc + blocks above) sit?  And the WALL-CORE variant:
exact set = (k <= kc, all space) U (radial nodes with r <= r_w, ALL k); remainder per-harmonic block-diagonal.
usage: SPEC_CORE_DIR=.. R1=.. python3 d2z_diag.py N K kc nwall_list"""
import sys, os, numpy as np
sys.argv = sys.argv[:1] + sys.argv[1:3] + ['16', 'none'] + sys.argv[3:]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'd2z_test.py')).read().split("if 'a' in routes:")[0])
kc = int(sys.argv[5]); nw_list = [int(v) for v in sys.argv[6].split(',')]
# radial node index per unknown
rad = np.zeros(Nn, int); fl = np.zeros(Nn, int)
for k in range(K+1):
    sg = -(-1)**(k % 2); per = (1 if sg == 1 else 0) + M_; cm = pc.cm[k]
    for part in ((0,) if k == 0 else (0, 1)):
        base = off[k] + part*2*cm
        for f in range(2):
            for i in range(S.Nx):
                sl = slice(base + f*cm + i*per, base + f*cm + (i+1)*per); rad[sl] = i; fl[sl] = f
rad[n:] = -1
print("radial nodes r:", np.round(S.r, 3))
iw = np.argsort(S.r)                     # nodes ordered from the wall outwards
for nw in nw_list:
    wall = set(iw[:nw].tolist())
    ex = (kof <= kc) | np.isin(rad, list(wall)) | (np.arange(Nn) >= n)
    Pb = np.zeros_like(Jb); idx = np.where(ex)[0]; Pb[np.ix_(idx, idx)] = Jb[np.ix_(idx, idx)]
    for k in range(K+1):
        b = np.where((kof == k) & ~ex)[0]; Pb[np.ix_(b, b)] = Jb[np.ix_(b, b)]
        c = np.where(ex)[0]
    try: E = np.eye(Nn) - np.linalg.solve(Pb, Jb)
    except np.linalg.LinAlgError: print('nwall=%d singular split' % nw); continue
    B = np.abs(E)*Wv[:, None]/Wv[None, :]
    rs = B.sum(1); cs = B.sum(0)
    top = np.argsort(rs)[::-1][:5]; topc = np.argsort(cs)[::-1][:5]
    print("kc=%d nwall=%d  exact dofs %d/%d  rho=%.3f  ||E||_X=%.2e ||E^2||_X=%.2e ||E^4||_X=%.2e  Perron=%.2e" % (kc, nw, ex.sum(), Nn,
          np.abs(np.linalg.eigvals(E)).max(), Xnorm(E), Xnorm(E@E), Xnorm(np.linalg.matrix_power(E, 4)), perron(E)), flush=True)
    print("   top rows (k,field,radnode r,rowsum):", [(int(kof[i]), int(fl[i]), round(float(S.r[rad[i]]), 3) if rad[i] >= 0 else 'B', '%.1e' % rs[i]) for i in top])
    print("   top cols (k,field,radnode r,colsum):", [(int(kof[i]), int(fl[i]), round(float(S.r[rad[i]]), 3) if rad[i] >= 0 else 'B', '%.1e' % cs[i]) for i in topc], flush=True)
