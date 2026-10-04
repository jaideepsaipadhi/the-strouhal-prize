#!/usr/bin/env python3
"""121: c_A = 1/sqrt(1-gamma_1^2) (72 P1/108 §2.1) on D2={1<r<R2}, same 4x4 Lagrange system as a7_pressure.gamma2,
with R as a parameter. mpmath float, INDICATIVE. Run: python3 scripts/r2_cA.py > scripts/r2_cA.log (<10 s)"""
import mpmath as mp
mp.mp.dps = 60
def Ipow(p, a, b):
    p = mp.mpf(p); return mp.log(b/a) if p == -1 else (b**(p+1) - a**(p+1))/(p+1)
def gamma2(m, R):
    R = mp.mpf(R); one = mp.mpf(1)
    e = R**(-2*m); P = m*(1+e)/(1-e)
    if m == 1:
        B = [lambda r: r, lambda r: 1/r, lambda r: r**3, lambda r: r*mp.log(r)]
        dB = [lambda r: 1, lambda r: -1/r**2, lambda r: 3*r**2, lambda r: mp.log(r)+1]
        pts = [one] + [mp.mpf(x) for x in (2, 5, 20, 100, 1e3, 1e4) if x < R] + [R]
        A = mp.matrix(4, 4)
        for j in range(4):
            A[0, j] = B[j](one); A[1, j] = B[j](R)
            A[2, j] = mp.quad(lambda r: B[j](r)*r**2, pts); A[3, j] = mp.quad(lambda r: B[j](r), pts)
        c = mp.lu_solve(A, mp.matrix([1, 0, 0, 0]))
        E = mp.quad(lambda r: ((sum(c[j]*dB[j](r) for j in range(4)))**2 + (sum(c[j]*B[j](r) for j in range(4)))**2/r**2)*r, pts)
        return P/E
    ps = [m, -m, m+2, 2-m]; A = mp.matrix(4, 4)
    for j, p in enumerate(ps):
        A[0, j] = 1; A[1, j] = R**p; A[2, j] = Ipow(p+1+m, one, R); A[3, j] = Ipow(p+1-m, one, R)
    c = mp.lu_solve(A, mp.matrix([1, 0, 0, 0]))
    E = mp.fsum(ci*cj*(pi*pj+m*m)*Ipow(pi+pj-1, one, R) for ci, pi in zip(c, ps) for cj, pj in zip(c, ps))
    return P/E
print("R2      g1^2      c_A(m=1)   g2^2     c_A(m=2)   Agmon sqrt(c_A)")
for R in (100, 300, 1e3, 3e3, 1e4):
    g1 = gamma2(1, R); g2 = gamma2(2, R)
    cA = 1/mp.sqrt(1-g1)
    print(f"{R:7.0f} {float(g1):.6f} {float(cA):9.3f} {float(g2):.5f} {float(1/mp.sqrt(1-g2)):8.3f} {float(mp.sqrt(cA)):7.3f}")
