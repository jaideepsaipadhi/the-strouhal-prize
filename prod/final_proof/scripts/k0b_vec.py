"""k0b_vec.py -- 130: structure of the top singular vector of K (div class). FLOAT.
python k0b_vec.py R1 Xin hx hy wake"""
import sys, os, numpy as np, scipy.sparse.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k0b_ops as O, k0b_mean as MF
R1, Xin, hx, hy = map(float, sys.argv[1:5]); wake = sys.argv[5]
b = O.Box(R1, Xin, max(1.2*R1, 5*np.sqrt(4*O.nu*Xin)), hx, hy, P=3)
if wake == 'gauss':
    xp = np.where(b.X > 1e-9, b.X, 1.0)
    w1 = np.where(b.X > 1e-9, -1.466/np.sqrt(4*np.pi*O.nu*xp)*np.exp(-b.Y**2/(4*O.nu*xp)), 0.0); w2 = 0*w1
else:
    w1, w2 = np.zeros(b.X.shape), np.zeros(b.X.shape); w1[b.win], w2[b.win] = MF.w_eval(b.X[b.win], b.Y[b.win], 1.466)
K = O.Kop(b, w1, w2, 'div')
op = sla.LinearOperator((K.n, K.n), matvec=lambda x: K.adj(*K.fwd(x)), dtype=float)
ev, V = sla.eigsh(op, k=1, which='LA', tol=1e-4, ncv=10, v0=np.random.default_rng(0).standard_normal(K.n))
u = K._u(V[:, 0]); s = np.sqrt(ev[0]); print(f"||K|| = {s:.4f}")
d = u[0]**2 + u[1]**2; d /= d.sum()
wm = np.hypot(w1, w2) > 1e-3
print(f"input: <x>={np.sum(d*b.X):.1f}  sd_x={np.sqrt(np.sum(d*(b.X-np.sum(d*b.X))**2)):.1f}  sd_y={np.sqrt(np.sum(d*b.Y**2)):.1f}"
      f"  |u2|^2 frac={np.sum(u[1]**2)/np.sum(u**2):.3f}  mass where |w|>1e-3: {d[wm].sum():.3f}")
dw = d*wm; dw /= dw.sum()
print(f"  on wake support: <x>={np.sum(dw*b.X):.1f} sd_y={np.sqrt(np.sum(dw*b.Y**2)):.2f}  u2 frac there={np.sum(u[1][wm]**2)/(np.sum(u[0][wm]**2)+np.sum(u[1][wm]**2)):.3f}")
Th = O.fft(K.T(u)); tot = 0
for c, nm in enumerate(('T11', 'T12', 'T22')):
    Z = np.zeros_like(Th); Z[c] = Th[c]; v, vb = b.outmap(Z); e = np.sqrt(np.sum(abs(v)**2) + np.sum(abs(vb)**2))
    print(f"  ||S div(T only {nm})|| = {e:.4f}")
# local ratio profile: x-slabs contribution of input
for xa, xb in ((R1, 1.5*R1), (1.5*R1, 2*R1), (2*R1, 3*R1), (3*R1, Xin)):
    m = (b.X >= xa) & (b.X < xb); print(f"  input mass x in [{xa:.0f},{xb:.0f}): {d[m].sum():.3f}")
