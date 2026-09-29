"""k0dtn_reconv: re-converge the old FD orbit on the CURRENT omann (exact Lam). NOT RUN. Not proposed.
Stage L (linear psi-lift, exact): for k=0 (with D) and k=1, solve ONLY the psi rows G_k with omega fixed.
  The psi rows are LINEAR in (psi_k, D); the Lam change enters only there, so this removes the whole 52.2
  mismatch at the cost of a new advection residual (delta u . grad omega), localized in the last radial rows.
Stage N: full Newton (ladjac J + GMRES, same as corb.realstep) at eps = 1.10046 fixed; Re is an UNKNOWN
  (the complex amp row fixes Om and Re). Then a 2-3 point secant in eps to put Re = 50.
Fallback H: if Stage N's first step has |dX|/|X| > 0.2 or |F| rises, homotopy Lam_t=(1-t)Lo+t Le, t=0.25 steps.
Usage: timeout 3000 python3 -u k0dtn_reconv.py
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, types
import omann, orbit, ladjac
Nr, Nt, Rn, K = 64, 32, 100.0, 3
X = np.load('orbit_Re50_64x32_R100_K3.npy'); phi = np.load('orbit_Re50_phi_64x32_R100.npy')
orbit.K = K
a = omann.Ann(Nr, Nt, Rn, 2.0/X[-1].real, 0.0, a=0.75); n = a.n; N = len(X)
eps = np.vdot(phi, X[3*n:4*n]).real
T = {'t': 1.0}
def sym_t(self, _o=omann.Ann.symbol):
    _o(self); ms = self._ms
    Ei = np.exp(-1j*np.outer(ms, self.th))*(self.gp*self.dphi/(2*np.pi))[None, :]
    Lo = np.real(self._E@np.diag(np.abs(ms).astype(float))@Ei)
    self.Lam = (1-T['t'])*Lo + T['t']*self.Lam; return self
a.symbol = types.MethodType(sym_t, a); a.symbol(); a.border()
F = lambda X: orbit.resid(a, X, eps, phi)
def J(X): return ladjac.analytic_J(a, X, eps, phi, K).tocsc()   # NB: ladjac must see the same a.Lam
print('eps', eps, 'start max|F|', abs(F(X)).max(), flush=True)
# Stage L
Jc = J(X); Fv = F(X)
for k in (0, 1):
    rows = np.arange(2*n*k, 2*n*k+n); cols = list(rows) + ([N-3] if k == 0 else [])
    A = Jc[rows][:, cols]
    if k == 0: A = A.real
    d = spla.spsolve(A.tocsc(), -Fv[rows])
    X[rows] += d[:n]
    if k == 0: X[N-3] += d[n].real
    Fv = F(X)
print('after lift max|F|', abs(Fv).max(), ' blocks psi0/om0:', abs(Fv[:n]).max(), abs(Fv[n:2*n]).max(), flush=True)
# Stage N: plain full Newton over real unknowns, as corb.realstep (direct LU on the realified J)
hc = np.arange(2*n, 2*n*(K+1))
for it in range(10):
    Jm = J(X); Jr, Ji = Jm.real.tocsc(), Jm.imag.tocsc()
    M = sp.vstack([sp.hstack([Jr, -Ji[:, hc]]), sp.hstack([Ji[hc, :], Jr[hc][:, hc]])]).tocsc()
    u = spla.splu(M).solve(-np.concatenate([Fv.real, Fv.imag[hc]]))
    dX = u[:N].astype(complex); dX[hc] += 1j*u[N:]
    X = X + dX; X[:2*n] = X[:2*n].real; X[-3:] = X[-3:].real; Fv = F(X)
    print('it %d |F| %.3e |dX|/|X| %.3e Re %.6f Om %.6f D %.6f' % (it, abs(Fv).max(), abs(dX).max()/abs(X).max(),
          X[-1].real, X[-2].real, X[-3].real), flush=True)
    if abs(Fv).max() < 1e-9: break
np.save('k0dtn_orbit_exactLam_eps.npy', X)
