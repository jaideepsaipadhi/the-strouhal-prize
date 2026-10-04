#!/usr/bin/env python3
"""self-test of the identities in sigct_doc80.py against the direct velocity-form inner products with the explicit
harmonic pressure (gal_core's (Ay)_r = (im/r)zeta + pi', (Ay)_th = -zeta' + (im/r)pi).  doc80_small, a few m."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sigct_doc80 import Setup, R
Su = Setup('doc80_small', 4, extra=20)
r = Su.r[:, None]; w = Su.w[:, None]
for m in (1, 3, 17):
    GJ, GT, S, V = Su.mats(m)
    zJ, dzJ = [x.toarray() for x in Su.zeta(Su.J, m)]; zT, dzT = [x.toarray() for x in Su.zeta(Su.T, m)]
    E0, E1, E2 = Su.Jend; rr = np.array([1.0, R])[:, None]
    Z = -(E2 + E1/rr - m*m*E0/rr**2)
    q = R**(-m); al = 1j*(Z[1] - q*Z[0])/(1-q*q); be = 1j*(q*Z[1] - Z[0])/(1-q*q)
    pi = al*(r/R)**m + be*r**(-m); dpi = (m/r)*(al*(r/R)**m - be*r**(-m))
    AyR = 1j*m/r*zJ - dpi; AyT = -dzJ - 1j*m/r*pi          # P(curl zeta) = curl zeta - grad pi
    uR = 1j*m*Su.T[0].toarray()/r; uT = -Su.T[1].toarray()
    AuR = 1j*m/r*zT; AuT = -dzT
    ip = lambda a, b, c, d: np.conj(a).T @ (c*w) + np.conj(b).T @ (d*w)
    e1 = np.abs(ip(uR, uT, AyR, AyT) - S).max()/np.abs(S).max()
    e2 = np.abs(ip(AuR, AuT, AyR, AyT) - V).max()/np.abs(V).max()
    e3 = np.abs(ip(AyR, AyT, AyR, AyT) - GJ).max()/np.abs(GJ).max()
    # boundary normal component of Ay must vanish
    bn = np.abs((1j*m*Z[0] - (m*(al*q - be)))).max()
    print(f"m={m}: <u,Ay> rel {e1:.1e}  <Au,Ay> rel {e2:.1e}  ||Ay||^2 rel {e3:.1e}  (Ay)_r(1) {bn:.1e}")
