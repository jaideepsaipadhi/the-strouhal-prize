#!/usr/bin/env python3
"""121: streamline proxy for the L2 core-inverse norm ||C|| on D2 as a function of R2 and time harmonic k.
Model (IND): along a streamline of length l = 2*R2 (inflow Dirichlet), after the unitary phase conjugation
u = e^{-ik Om x} w the Oseen-type operator ik Om + d_x - nu d_xx acts as d_x + a_k + O(nu d_xx), a_k = nu k^2 Om^2.
||(d_x + a)^{-1}||_{L2[0,l]} = norm of the Volterra kernel e^{-a(x-y)} 1_{y<x}; computed by Nystrom SVD.
Asymptotics: 2l/pi (a l << 1), 1/a (a l >> 1).  Calibration: ||C||(R2) = 3000 * g(R2)/g(100) (109 placeholder at r<=100).
Run: python3 scripts/r2_Cnorm.py > scripts/r2_Cnorm.log  (<30 s)"""
import numpy as np
nu = 2/65; St = 0.1394; Om = 2*np.pi*St/2      # D = 2, U = 1
def vnorm(a, l, n=500):
    return l*vnorm1(a*l, n)
def vnorm1(b, n):
    l = 1.0; a = b
    x = (np.arange(n)+0.5)*l/n; h = l/n
    K = np.tril(np.exp(-a*(x[:, None]-x[None, :])))*h
    np.fill_diagonal(K, h/2)
    return np.linalg.norm(K, 2)
Rs = [100, 300, 1e3, 3e3, 1e4]; ks = [0, 1, 2, 4, 8]
print(f"Om={Om:.4f}  1/(nu Om^2)={1/(nu*Om**2):.1f}")
print("g(R2,k) = ||(d_x+a_k)^-1|| on l=2R2:")
G = {}
for k in ks:
    a = nu*k*k*Om*Om
    G[k] = [vnorm(a, 2*R) for R in Rs]
    print(f" k={k:2d} a={a:.2e} " + " ".join(f"{g:9.1f}" for g in G[k]))
gmax = [max(G[k][i] for k in ks) for i in range(len(Rs))]
print("sup_k g:", " ".join(f"{g:.1f}" for g in gmax))
print("||C|| proxy = 3000*sup_k g(R2)/sup_k g(100):")
Fstar = lambda C: 3.1e-11*(3000/C)**2
for R, g in zip(Rs, gmax):
    C = 3000*g/gmax[0]
    print(f" R2={R:7.0f}  ||C||~{C:9.3g}  F*(Z=.5, L_c=454)~{Fstar(C):.2e}")
# k>=1 only (k=0 carried in the weighted 12-type norm, REQUIREMENT K0)
g1 = [max(G[k][i] for k in ks if k >= 1) for i in range(len(Rs))]
print("k>=1 only, calibrated to the same 3000 at R2=100 (k=0 g(100)):")
for R, g in zip(Rs, g1):
    C = 3000*g/gmax[0]
    print(f" R2={R:7.0f}  ||C_k>=1||~{C:9.3g}  F*~{Fstar(C):.2e}")
