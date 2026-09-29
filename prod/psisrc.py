"""THE EXACT psi-SOURCE DtN, DERIVED.  (item 4)

EXTERIOR SOLVE. For r > R_n, Delta psi_m = -om_m with decaying homogeneous solutions r^{-|m|}:
variation of parameters with y1 = r^{|m|}, y2 = r^{-|m|} gives, after the two om(r) terms CANCEL,
    r d_r psi_m + |m| psi_m |_{R_n} = R_n^{|m|} int_{R_n}^inf s^{1-|m|} om_m(s) ds.
That reproduces oseen_rows' "R_n s_src D" exactly, so the STRUCTURE is confirmed; only om_m is at issue.

THE EXTERIOR om. om = e^{lam x1} W with Delta W = mu_e^2 W, so W = sum_n b_n K_n(mu_e r)e^{i n th},
and JACOBI-ANGER e^{z cos th} = sum_k I_k(z) e^{i k th} gives
    om_m(r) = sum_n b_n I_{m-n}(lam r) K_n(mu_e r).
Matching the trace at R_n fixes b, so the psi source is a DENSE MAP OF THE om TRACE:
    M_{mn} = I_{m-n}(z) K_n(z_e),      z = lam R_n, z_e = mu_e R_n
    P_{mn} = R_n int_1^inf u^{p-|m|} I_{m-n}(z u) K_n(z_e u) du
    S      = P M^{-1} om|_{R_n}
with p = 1 from the derivation. oseen.py's own note says its substitution lands on u^{-|m|}, i.e. p = 0,
so BOTH are tested below against s_src -- the gate a candidate must pass before entering the operator.
SCALING: ive(k,x) = I_k e^{-x}, kve(n,x) = K_n e^{x}; at lam_e = 0, z_e = z and the exponentials CANCEL
EXACTLY, so I K = ive*kve with no overflow at any R_n."""
import numpy as np
from scipy.special import ive, kve
from scipy.integrate import quad

def PM(Nt, Rn, lam, lam_e=0.0, p=1, nmax=None, umax=200.0):
    z = lam*Rn
    mu_e = np.sqrt(lam*lam + 2*lam*lam_e + 0j); mu_e = mu_e if mu_e.real>=0 else -mu_e
    ze = mu_e*Rn
    k = np.fft.fftfreq(Nt, d=1.0/Nt).astype(int)
    N = Nt if nmax is None else nmax
    ms = k; ns = k
    M = np.zeros((Nt,Nt), complex); P = np.zeros((Nt,Nt), complex)
    for i,m in enumerate(ms):
        am = abs(int(m))
        for j,n in enumerate(ns):
            an = abs(int(n)); d = abs(int(m)-int(n))
            M[i,j] = ive(d, z)*kve(an, abs(ze))
            f = lambda u: u**(p-am)*ive(d, z*u)*kve(an, abs(ze)*u)
            v1,_ = quad(f, 1.0, 3.0, limit=200, epsabs=0, epsrel=1e-10)
            v2,_ = quad(f, 3.0, umax, limit=200, epsabs=0, epsrel=1e-8)
            P[i,j] = Rn*(v1+v2)
    return P, M
