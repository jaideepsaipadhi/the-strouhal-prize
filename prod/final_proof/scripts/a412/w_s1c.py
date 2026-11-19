"""412 S1b: k=0 W solver on x in [x0, inf): s = ln(x/x0) = L(1+t)/(1-t), t Chebyshev; eta Chebyshev on [-EM, EM].
Unknowns: phi = psi - y (perturbation stream fn, bounded) and Wv = x*omega (similarity-scaled vorticity).
Rows: inflow t=-1 Dirichlet from orbit; |eta|=EM: Wv=0, d_y phi = 0; t=+1 (x=inf): d_t Wv = 0, d_t phi = 0.
Forcing: orbit Reynolds term, tapered off beyond XC (orbit invalid near its outer boundary).
Rows equilibrated. Prints self-convergence probes and comparison with the orbit for x <= XCMP."""
import os, sys, numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'w_s1.py')).read().split('F = sample_chunked')[0]
g = {'__file__': os.path.abspath(__file__)}; exec(src, g)
cheb, sample_chunked, nu = g['cheb'], g['sample_chunked'], g['nu']; K = g['K']
X0 = float(os.environ.get('X0', 100)); NS, NE = int(os.environ.get('NS', 24)), int(os.environ.get('NE', 48))
EM, L = float(os.environ.get('EM', 10)), float(os.environ.get('LMAP', 2.0))
XC = float(os.environ.get('XC', 140)); XCMP = float(os.environ.get('XCMP', 130))

Dt, t = cheb(NS); t = -t; Dt = -Dt                     # t ascending: t[0] = -1 (inflow), t[-1] = +1 (infinity)
with np.errstate(divide='ignore'): s = L * (1 + t) / (1 - t)
dtds = (1 - t) ** 2 / (2 * L)                           # 0 at t = 1
De, te = cheb(NE); eta = te * EM; De = De / EM
n = (NS + 1) * (NE + 1)
TT, EE = np.meshgrid(t, eta, indexing='ij'); tf, ef = TT.ravel(), EE.ravel()
fin = tf < 1 - 1e-12
sf = np.where(fin, L * (1 + tf) / np.where(fin, 1 - tf, 1), np.inf)
xf = X0 * np.exp(np.minimum(sf, 700))
I_s, I_e = np.eye(NS + 1), np.eye(NE + 1)
DT = np.kron(Dt, I_e); DE = np.kron(I_s, De)
DS = np.diag(np.kron(dtds, np.ones(NE + 1))) @ DT
ix = np.where(fin, 1 / xf, 0.0)
eps = np.where(fin, 1 / np.sqrt(nu * np.where(fin, xf, 1)), 0.0)
A = DS - np.diag(ef / 2) @ DE; B = DE; Id = np.eye(n)
B2 = B @ B; AmI = A - Id
# orbit data: inflow line and forcing nodes
inflow = (tf == -1)
need = inflow | (fin & (xf < XC + 40))
yv = np.where(fin, ef * np.sqrt(nu * np.where(fin, xf, 1)), 0)
Fo = sample_chunked(xf[need], yv[need])
phi_o = np.zeros(n); om_o = np.zeros(n); Src = np.zeros(n)
phi_o[need] = np.real(Fo[0][0]) - yv[need]; om_o[need] = np.real(Fo[0][1])
Src[need] = -sum(2 * np.real(Fo[k][2] * np.conj(Fo[k][4]) + Fo[k][3] * np.conj(Fo[k][5])) for k in range(1, K + 1))
Src *= 0.5 * (1 - np.tanh((np.where(fin, xf, 1e9) - XC) / 8))
if os.environ.get('NOSRC') == '1': Src[:] = 0

lat = (np.abs(ef) == EM) & ~inflow
inf_ = (~fin) & ~(np.abs(ef) == EM)
phi = phi_o * inflow + 0.0; Wv = np.where(inflow, xf * om_o, 0.0)
# initial guess: freeze inflow profile in similarity variables
prof_phi = phi_o[inflow]; prof_W = (xf * om_o)[inflow]
phi = np.tile(prof_phi, NS + 1); Wv = np.tile(prof_W, NS + 1)
x2 = np.where(fin, xf, 0.0) ** 2
rhs = np.where(Src != 0, x2 * Src, 0.0)
E = np.diag(eps); NX = np.diag(nu * ix)
latm = np.where(lat & (ef < 0))[0]; latp = latm - NE
INFROW = os.environ.get('INFROW', '1') == '1'
for it in range(30):
    Bp, Ap, BW, AW = B @ phi, A @ phi, B @ Wv, AmI @ Wv
    R1 = B2 @ phi + NX @ (AmI @ Ap) + nu * Wv
    R2 = (1 + eps * Bp) * AW - eps * Ap * BW - B2 @ Wv - NX @ ((A - 2 * Id) @ AW) - rhs
    J11 = B2 + NX @ AmI @ A; J12 = nu * Id
    J21 = np.diag(eps * AW) @ B - np.diag(eps * BW) @ A
    J22 = np.diag(1 + eps * Bp) @ AmI - np.diag(eps * Ap) @ B - B2 - NX @ (A - 2 * Id) @ AmI
    for R, Ja, Jb, which in ((R1, J11, J12, 0), (R2, J21, J22, 1)):
        Ja[inflow] = 0; Jb[inflow] = 0
        if which == 0:
            R[inflow] = phi[inflow] - phi_o[inflow]; Ja[inflow, inflow] = 1
            R[lat] = (B @ phi)[lat]; Ja[lat] = 0; Jb[lat] = 0; Ja[lat] = B[lat]
            R[latm] = phi[latm] + phi[latp]; Ja[latm] = 0; Ja[latm, latm] = 1; Ja[latm, latp] = 1
            if INFROW: R[inf_] = (DT @ phi)[inf_]; Ja[inf_] = 0; Jb[inf_] = 0; Ja[inf_] = DT[inf_]
        else:
            R[inflow] = Wv[inflow] - (xf * om_o)[inflow]; Jb[inflow, inflow] = 1
            R[lat] = Wv[lat]; Ja[lat] = 0; Jb[lat] = 0; Jb[lat, lat] = 1
            if INFROW: R[inf_] = (DT @ Wv)[inf_]; Ja[inf_] = 0; Jb[inf_] = 0; Jb[inf_] = DT[inf_]
    J = np.block([[J11, J12], [J21, J22]]); R = np.r_[R1, R2]
    sc = 1 / np.maximum(np.abs(J).max(1), 1e-300); J = J * sc[:, None]; R = R * sc
    dlt = np.linalg.solve(J, -R)
    lam = 1.0
    phi += lam * dlt[:n]; Wv += lam * dlt[n:]
    print('it %2d |R|sc %.3e |d| %.3e' % (it, abs(R).max(), abs(dlt).max()))
    if abs(dlt).max() < 1e-11: break
print('cond(J_scaled) %.2e' % np.linalg.cond(J)); print('W at inf (eta .5,2.5 via row):', Wv.reshape(NS+1,NE+1)[-1][[NE//2-1]])
P = phi.reshape(NS + 1, NE + 1); Wm = Wv.reshape(NS + 1, NE + 1)
xs = xf.reshape(NS + 1, NE + 1)[:, 0]
# probes by barycentric interpolation in t at fixed x targets, eta=0 and eta=2.5 by Cheb interp
def interp_t(fcol, xt):
    tt = (np.log(xt / X0) - L) / (np.log(xt / X0) + L)  # inverse map
    w = np.r_[0.5, np.ones(NS - 1), 0.5] * (-1) ** np.arange(NS + 1)
    d = tt - t
    if np.any(np.abs(d) < 1e-14): return fcol[np.argmin(np.abs(d))]
    return np.sum(w * fcol / d) / np.sum(w / d)
def interp_e(frow, e0):
    w = np.r_[0.5, np.ones(NE - 1), 0.5] * (-1) ** np.arange(NE + 1); d = e0 - eta
    if np.any(np.abs(d) < 1e-14): return frow[np.argmin(np.abs(d))]
    return np.sum(w * frow / d) / np.sum(w / d)
for xt in [110, 130, 200, 1000, 1e4, 1e8, 1e30]:
    vals = [interp_e(np.array([interp_t(Wm[:, j], xt) for j in range(NE + 1)]), e0) for e0 in (0.5, 2.5)]
    phv = interp_e(np.array([interp_t(P[:, j], xt) for j in range(NE + 1)]), 2.5)
    print('PROBE x=%7.0f  x*om(eta=.5)=%.8e  x*om(eta=2.5)=%.8e  phi(2.5)=%.8e' % (xt, vals[0], vals[1], phv))
# deficit integral at infinity: int (u-1) dy = phi(+EM)-phi(-EM)
print('flux deficit at inf: %.6f ; at inflow: %.6f' % (P[-1, 0] - P[-1, -1], P[0, 0] - P[0, -1]))
# compare with orbit for x<=XCMP
m = need & fin & (xf <= XCMP) & ~inflow
print('vs orbit (x<=%g): max|om-om_orb|/max|om_orb| = %.3e' % (XCMP, abs((ix * Wv - om_o)[m]).max() / abs(om_o[m]).max()))
