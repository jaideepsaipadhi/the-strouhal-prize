"""321 validation V2: the 312 single-harmonic LINEAR model (Q off, BS on), k = KV, solved on a UNIFORM fine mesh (step HS, out to
SMAXV) with street312's own product-integration BS rows (nl_rows, verbatim) and Crank-Nicolson rows -- resolves the e^{-i th s}
memory wave that the mapped Chebyshev grid cannot. Compares y - y_E with the 321 prediction e^{-i th s} h(s).
env: KV (1) HS (1.0) SMAXV (3500) NXI (80, street312 grid) A1 ...  (tail321 env)."""
import os, sys, math, time, numpy as np
os.environ.setdefault('XIGRID', 'code'); os.environ.setdefault('NXI', '80')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import tail321 as T
t0 = time.time(); KV = int(os.environ.get('KV', 1)); HS = float(os.environ.get('HS', 1.0)); SM = float(os.environ.get('SMAXV', 3500))
nu, R0 = T.nu, T.R0; xi, wxi = T._xg, T._wg
def phi1(u):
    o = np.empty_like(u); m = np.abs(u) < 1e-3; v = u[m]; o[m] = 1+v/2+v**2/6+v**3/24; v = u[~m]; o[~m] = np.expm1(v)/v; return o
def psi(u):
    o = np.empty_like(u); m = np.abs(u) < 1e-3; v = u[m]; o[m] = .5+v/3+v**2/8+v**3/30; v = u[~m]; o[~m] = (np.exp(v)*(v-1)+1)/v**2; return o
def nl_rows(k, xr, xf):   # street312.nl_rows verbatim (th = tail321.th)
    t = T.th(k); nr, nf = len(xr), len(xf); Sm = np.zeros((nr, nf), complex); ell = np.zeros(nr, complex)
    xa, xb = xf[:-1], xf[1:]; hh = np.diff(xf); right = xa[None, :] >= xr[:, None]-1e-9; left = xb[None, :] <= xr[:, None]+1e-9
    for q, wq in zip(xi, wxi):
        b2r, b2f = nu*xr, nu*xf
        Q = np.sqrt(2*np.pi*b2r)*np.exp(-b2r*q*q/2)*(.5+b2r*q*q/2); P = 2*np.sqrt(np.pi*b2f)*np.exp(-b2f*q*q)
        Pr = 2*np.sqrt(np.pi*b2r)*np.exp(-b2r*q*q)
        if k % 2 == 0: P = P*q*np.sqrt(b2f); Q = Q*q*np.sqrt(b2r); Pr = Pr*q*np.sqrt(b2r)
        al = -q+1j*t; u = al*hh; f1 = phi1(u); ps = psi(u); z = al*(xa[None, :]-xr[:, None])
        E = np.exp(np.minimum(z.real, 0)+1j*z.imag)
        Ib = np.where(right, .5*E*(hh*ps)[None, :], 0); Ia = np.where(right, .5*E*(hh*(f1-ps))[None, :], 0)
        al2 = q+1j*t; u2 = -al2*hh; f1b = phi1(u2); ps2 = psi(u2); z2 = al2*(xb[None, :]-xr[:, None])
        E2 = np.exp(np.minimum(z2.real, 0)+1j*z2.imag)
        Ja = np.where(left, -.5*E2*(hh*ps2)[None, :], 0); Jb = np.where(left, -.5*E2*(hh*(f1b-ps2))[None, :], 0)
        K = np.zeros((nr, nf), complex); K[:, :-1] += Ia+Ja; K[:, 1:] += Ib+Jb
        Sm += wq*(Q*xr)[:, None]*K*(P/xf)[None, :]; ell += wq*Q*Pr*(1j*t/(t*t+q*q))
    return Sm, ell
s = np.arange(0, SM+HS/2, HS); x = R0+s; n = len(s)
Sm, ell = nl_rows(KV, x, x); C = T.Mk(KV, x)/np.abs(ell); print(f"[{time.time()-t0:.0f}s] BS rows n={n}", flush=True)
Op = (T.gam(KV)-C*ell)[:, None]*np.eye(n)+C[:, None]*Sm          # y' + Op y = 0
A = np.zeros((n, n), complex); A[0, 0] = 1
A[1:] = (np.eye(n)[1:]-np.eye(n)[:-1])/HS+.5*(Op[1:]+Op[:-1]); rhs = np.zeros(n, complex); rhs[0] = T.aj(KV)
y = np.linalg.solve(A, rhs); del A, Op, Sm; print(f"[{time.time()-t0:.0f}s] solved", flush=True)
terms = [(T.aj(KV)+0j, -T.gam(KV)+0j, T.sig(KV))]
print(f"  code-grid ell(k,R0)={ell[0]:.6g}  vs tail321.ell={T.ell(KV, R0):.6g}")
print("     s     |y|         |yE|        |y-yE|      |h_pred|    rel.err(y-yE vs pred)   phase-err   |h_pred_cont|")
for sv in [100, 200, 400, 600, 748, 1000, 1500, 2000, 2500, 3000, 3300]:
    if sv > SM-50: continue
    i = int(round(sv/HS)); xv = R0+sv
    yE = T.aj(KV)*np.exp(-T.gam(KV)*sv-T.rho_int(KV, sv))
    h, _, _ = T.h_series(KV, xv, terms); yT = np.exp(-1j*T.th(KV)*sv)*h; d = y[i]-yE
    T.XIGRID = 'cont'; hc, _, _ = T.h_series(KV, xv, terms); T.XIGRID = 'code'
    print(f"  {sv:6.0f} {abs(y[i]):.4e}  {abs(yE):.4e}  {abs(d):.4e}  {abs(yT):.4e}  {abs(d-yT)/abs(yT):.3e}   {np.angle(d/yT):+.3f}   {abs(hc):.4e}", flush=True)
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'val321_k{KV}.npz'), s=s, y=y)   # ana321.py reads this name
