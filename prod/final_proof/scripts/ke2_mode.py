"""108 (task 3), INDICATIVE float: shape ratios of the leading (shedding) eigenmode of the steady Re=65 proxy base flow,
to convert the ledger's FreeFEM wall amplitude max_theta|om_1(wall)| = 0.330 (02 v11, one-sided) into sup|U_1|, sup|grad U_1|.
Uses the SAME FD psi-omega log-polar discretisation as ke_resolvent.base_flow (R=40 or 30, Thom walls).
Linearised: e^{2xi} om_t + (psi_th om_xi - psi_xi om_th)' - nu Lap om = 0, om = -e^{-2xi} Lap psi.
Output: eigenvalue lam (growth, frequency), and for the mode normalised to max_wall|om'| = 1:
  sup|u'| (Hermitian), sup|grad u'|_op (complex 2x2 largest singular value), sup|om'|, radius where attained.
usage: python3 ke2_mode.py [base.npz] [sig_re sig_im]
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ke_resolvent as KR
nu = 2/65
f = sys.argv[1] if len(sys.argv) > 1 else 'ke_base65_coarse.npz'
sig = complex(float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else complex(0.05, 0.45)
z = np.load(os.path.join(HERE, f)); xi, th, PS, OM = z['xi'], z['th'], z['PS'], z['OM']
n = len(xi)-1; Nth = len(th); hx = xi[1]-xi[0]; hth = th[1]-th[0]; m = n-1; N = m*Nth
O = KR.ops(n, Nth, hx, hth); Bx, Bxx = KR.thom(n, Nth, hx, xi, outer=False)
X = np.repeat(xi[1:n], Nth); E2 = np.exp(-2*X); Lap = O['Dxx'] + O['Dtt']
ps = PS[1:n].ravel(); om = OM[1:n].ravel()
liftx = np.zeros(N); liftx[(m-1)*Nth:] = PS[n]/(2*hx)
px = O['Dx']@ps + liftx; pt = O['Dt']@ps; Wx = O['Dx']@om + Bx@ps; Wt = O['Dt']@om
J11 = sp.diags(E2)@Lap; J12 = sp.identity(N)
J21 = sp.diags(Wx)@O['Dt'] - sp.diags(Wt)@O['Dx'] + sp.diags(pt)@Bx - nu*Bxx
J22 = sp.diags(pt)@O['Dx'] - sp.diags(px)@O['Dt'] - nu*Lap
J = sp.bmat([[J11, J12], [J21, J22]], format='csc')
B = sp.bmat([[sp.csr_matrix((N, N)), None], [None, sp.diags(np.exp(2*X))]], format='csc')
# J x + lam B x = 0  <=>  (-J) x = lam B x ; shift-invert
lu = sla.splu((-J - sig*B).astype(complex).tocsc())
op = sla.LinearOperator((2*N, 2*N), matvec=lambda v: lu.solve(B@v), dtype=complex)
mu, V = sla.eigs(op, k=4, which='LM')
lam = sig + 1/mu; i = np.argmax(np.abs(mu)); order = np.argsort(-np.abs(mu))
print("base %s (R=%.1f, hx=%.3f, Nth=%d); eigenvalues near sigma=%s:" % (f, np.exp(xi[-1]), hx, Nth, sig))
for j in order: print("   lam = %+.4f %+.4fi" % (lam[j].real, lam[j].imag))
x = V[:, i]; P1 = np.zeros((n+1, Nth), complex); P1[1:n] = x[:N].reshape(m, Nth)
W1 = np.zeros((n+1, Nth), complex); W1[1:n] = x[N:].reshape(m, Nth); W1[0] = -2*P1[1]/hx**2
r = np.exp(xi)[:, None]
dx = lambda A: np.gradient(A, hx, axis=0, edge_order=2)
dt = lambda A: (np.roll(A, -1, 1) - np.roll(A, 1, 1))/(2*hth)
ur = dt(P1)/r; ut = -dx(P1)/r
d_x = lambda A: dx(A)/r; d_t = lambda A: dt(A)/r
A = np.array([[d_x(ur), d_t(ur) - ut/r], [d_x(ut), d_t(ut) + ur/r]])     # 2x2 x grid, complex
Am = np.moveaxis(A, (0, 1), (-2, -1)); G = np.linalg.svd(Am, compute_uv=False)[..., 0]
u = np.sqrt(np.abs(ur)**2 + np.abs(ut)**2)
wall = np.abs(W1[0]).max(); s = 1/wall
print("mode normalised to max_theta|om'(wall)| = 1   (lam = %+.4f %+.4fi, St = Im/pi = %.4f):" % (lam[i].real, lam[i].imag, lam[i].imag/np.pi))
for Rm in (4, 10, 30):
    sel = (np.exp(xi) <= Rm)
    iu = np.unravel_index(np.argmax(u[sel]), u[sel].shape); ig = np.unravel_index(np.argmax(G[sel][1:]), G[sel][1:].shape)
    print("  r<=%2d: sup|u'|=%.3f (at r=%.2f)  sup|grad u'|=%.3f (interior r>1+h: %.3f at r=%.2f)  sup|om'|=%.3f" % (
        Rm, s*u[sel].max(), np.exp(xi[sel][iu[0]]), s*G[sel].max(), s*G[sel][1:].max(), np.exp(xi[sel][1:][ig[0]]), s*np.abs(W1[sel]).max()))
np.savez(os.path.join(HERE, 'ke2_mode_ratios.npz'), lam=lam[i], su=s*u.max(), sg=s*G.max(), sw=s*np.abs(W1).max())
