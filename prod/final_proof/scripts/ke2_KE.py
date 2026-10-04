"""108 task 3 (INDICATIVE): K_E from 85 Thm 1 + Lemma 3L on the proxy Ubar, at Om = 0.438 (true) and 0.42 (ledger),
over an honest C~ range from supercritical scaling (108 sec 3; SCALING, not an orbit sup). Also the 'FD-sharp' variant
(rho0, rho1 divided by the measured Lemma3L/FD ratio 1.12, NOT a proof) and the 101 l2((1+|k|)) weight variant C~_w = 2C~.
usage: python3 ke2_KE.py"""
import numpy as np, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ke2_rho1 import lemma3L
z = np.load(os.path.join(HERE, 'ke_base65.npz')); xi, th, PS, OM = z['xi'], z['th'], z['PS'], z['OM']
ks = np.arange(30, 400, 1)
def KE(R, Ct, Gt, q, J=25, alpha=.5):
    r0 = np.maximum.accumulate(R[::-1, 0])[::-1]; r1 = np.maximum.accumulate(R[::-1, 1])[::-1]
    for i, K in enumerate(ks):
        if (1 + J/K)**alpha*(Ct*r1[i] + Gt*r0[i]) <= q: return K
from ke_resolvent import fields
nu = 2/65
F = fields(xi, th, PS, OM); r = np.exp(xi)[:, None]; hx = xi[1]-xi[0]; hth = th[1]-th[0]
ur = F['pt']/r; ut = -F['px']/r
d_x = lambda A: np.gradient(A, hx, axis=0, edge_order=2)/r
d_t = lambda A: (np.roll(A, -1, 1) - np.roll(A, 1, 1))/(2*hth)/r
A11 = d_x(ur); A12 = d_t(ur) - ut/r; A21 = d_x(ut); A22 = d_t(ut) + ur/r
sig = np.r_[np.sqrt(((A11-A22)/2)**2 + ((A12+A21)/2)**2).ravel(), .01]; gam = np.r_[(np.abs(A21-A12)/2).ravel(), .02]; u = np.r_[np.hypot(ur, ut).ravel(), 1.0]
S = np.geomspace(1e-3, 30, 300); EPS = (0.3, 0.5, 0.7, 0.85, 0.95)
C = {e: np.array([(sig + s*gam + s*s*u*u/(4*e*nu)).max() for s in S]) for e in EPS}   # same as ke2_rho1.lemma3L
def l3l(Om, k):
    b0 = b1 = np.inf
    for e in EPS:
        mm = S*k*Om - C[e]; ok = mm > 0
        if ok.any():
            b0 = min(b0, (np.sqrt(1+S[ok]**2)/mm[ok]).min()); b1 = min(b1, (np.sqrt(1+S[ok]**2)/(2*np.sqrt((1-e)*nu*mm[ok]))).min())
    return b0, b1
for Om in (0.438, 0.42):
    R = np.array([l3l(Om, k) for k in ks])
    print("Om=%.3f  (L3L rho0, rho1 at k=87: %.4f %.3f)" % (Om, *R[87-30]))
    for Ct in (0.30, 0.35, 0.45, 0.60):
        for Gt in (1.0, 1.5, 2.0):
            print("  Ct=%.2f Gt=%.1f: K_E(1/2)=%s K_E(3/4)=%s | FD-sharp(/1.12) K_E(1/2)=%s | l2((1+|k|)) Ct_w=%.2f: K_E(1/2)=%s" % (
                Ct, Gt, KE(R, Ct, Gt, .5), KE(R, Ct, Gt, .75), KE(R/1.12, Ct, Gt, .5), 2*Ct, KE(R, 2*Ct, 2*Gt, .5)), flush=True)
