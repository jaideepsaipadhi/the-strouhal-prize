#!/usr/bin/env python3
"""78 (A4b) -- Stokes-pressure constants over the FULL Stokes domain D(A) (psi = psi' = 0 at r = 1 and r = R; the
vorticity trace b = omega_m(R) is FREE), as needed by the time tail E-hat of 78 §2 (psi''(R) free at |k| >= K_E).
72's gamma_m (a7_pressure.gamma2) is the sup over V (b = 0).  Float/mpmath, NOT interval: COMPUTED.
Run: python3 scripts/a4b_pressure_DA.py > scripts/a4b_pressure_DA.log   (< 1 min)

Per mode m >= 1:  omega = Delta_m psi;  psi = psi' = 0 at both ends  <=>  int omega r^{1+m} dr = int omega r^{1-m} dr = 0.
||Delta u_m||^2 / 2pi = int (omega'^2 + m^2 omega^2 / r^2) r dr =: E(omega)
||grad pi_m||^2 / 2pi = m [(1+e)(a^2 + b^2) - 4 R^-m a b] / (1 - e),  e = R^-2m,  a = omega(1), b = omega(R)   (72 P0)
The E-minimiser for given (a, b) under the two moment constraints lies in span{r^m, r^-m, r^{m+2}, r^{2-m}}
(m = 1: {r, 1/r, r^3, r log r}), so gamma^2 = lambda_max of a 2x2 generalised eigenproblem on the constraint null space.
Also: beta_m^2 := sup 2 pi R |b|^2 / ||Delta u_m||^2 (outer wall-vorticity trace), for the record.
"""
import mpmath as mp
R = 100

def Ipow(p, a=1, b=R):
    p = mp.mpf(p); a = mp.mpf(a); b = mp.mpf(b)
    return mp.log(b/a) if p == -1 else (b**(p+1) - a**(p+1))/(p+1)

def forms(m):
    """returns (Emat, phi(1), phi(R), constraint rows) for the 4-function basis."""
    if m == 1:
        B = [lambda r: r, lambda r: 1/r, lambda r: r**3, lambda r: r*mp.log(r)]
        dB = [lambda r: mp.mpf(1), lambda r: -1/r**2, lambda r: 3*r**2, lambda r: mp.log(r)+1]
        pts = [1, 2, 5, 20, R]
        E = mp.matrix(4, 4)
        for i in range(4):
            for j in range(i, 4):
                E[i, j] = E[j, i] = mp.quad(lambda r: (dB[i](r)*dB[j](r) + B[i](r)*B[j](r)/r**2)*r, pts)
        C = mp.matrix(2, 4)
        for j in range(4):
            C[0, j] = mp.quad(lambda r: B[j](r)*r**2, pts); C[1, j] = mp.quad(lambda r: B[j](r), pts)
        p1 = [B[j](mp.mpf(1)) for j in range(4)]; pR = [B[j](mp.mpf(R)) for j in range(4)]
        return E, p1, pR, C
    ps = [m, -m, m+2, 2-m]
    E = mp.matrix(4, 4); C = mp.matrix(2, 4)
    for i, pi_ in enumerate(ps):
        for j, pj in enumerate(ps):
            E[i, j] = (pi_*pj + m*m)*Ipow(pi_+pj-1)
        C[0, i] = Ipow(pi_+1+m); C[1, i] = Ipow(pi_+1-m)
    p1 = [mp.mpf(1)]*4; pR = [mp.mpf(R)**p for p in ps]
    return E, p1, pR, C

def nullspace2(C):
    """2-dim null space of the 2x4 matrix C (columns 2,3 eliminated)."""
    A = mp.matrix([[C[0, 2], C[0, 3]], [C[1, 2], C[1, 3]]])
    N = mp.matrix(4, 2)
    for k in range(2):
        rhs = mp.matrix([-C[0, k], -C[1, k]]); x = mp.lu_solve(A, rhs)
        N[k, k] = 1; N[2, k] = x[0]; N[3, k] = x[1]
    return N

def gen_eig_max(P, E):
    """largest lambda of det(P - lambda E) = 0, 2x2 symmetric, E > 0."""
    a = E[0, 0]*E[1, 1] - E[0, 1]**2
    b = -(P[0, 0]*E[1, 1] + P[1, 1]*E[0, 0] - 2*P[0, 1]*E[0, 1])
    c = P[0, 0]*P[1, 1] - P[0, 1]**2
    disc = mp.sqrt(max(b*b - 4*a*c, 0))
    return (-b + disc)/(2*a)

def gammas(m):
    """(gamma^2 over V [b = 0], gamma^2 over D(A) [b free], beta^2 [trace])."""
    if m == 0:
        return mp.mpf(0), mp.mpf(0), None
    mp.mp.dps = int(4.2*m) + 60
    E4, p1, pR, C = forms(m)
    N = nullspace2(C)
    En = N.T*E4*N
    a_ = mp.matrix([sum(p1[j]*N[j, k] for j in range(4)) for k in range(2)])
    b_ = mp.matrix([sum(pR[j]*N[j, k] for j in range(4)) for k in range(2)])
    e = mp.mpf(R)**(-2*m); f = m/(1-e)
    P = mp.matrix(2, 2)
    for i in range(2):
        for j in range(2):
            P[i, j] = f*((1+e)*(a_[i]*a_[j] + b_[i]*b_[j]) - 2*mp.mpf(R)**(-m)*(a_[i]*b_[j] + b_[i]*a_[j]))
    gDA = gen_eig_max(P, En)
    # V: b = 0 -> 1-dim: direction t with b_.t = 0
    t = mp.matrix([b_[1], -b_[0]])
    num = (t.T*P*t)[0]; den = (t.T*En*t)[0]
    gV = num/den
    Bm = mp.matrix(2, 2)
    for i in range(2):
        for j in range(2):
            Bm[i, j] = R*b_[i]*b_[j]
    beta = gen_eig_max(Bm, En)
    return gV, gDA, beta

def tau_loc(m, r0):
    """tau_loc^2 = sup ||grad pi_m||^2_{r0<r<R} / ||A u_m||^2 over D(A) (b free), ||A u||^2 = ||Delta u||^2 - ||grad pi||^2.
    pi = alpha r^m + beta r^-m with pi'(1) = -i m a, pi'(R) = -i m b / R (72 P0); real (a, b) suffice (Hermitian form)."""
    mp.mp.dps = int(4.2*m) + 60
    E4, p1, pR, C = forms(m)
    N = nullspace2(C)
    En = N.T*E4*N
    a_ = [sum(p1[j]*N[j, k] for j in range(4)) for k in range(2)]
    b_ = [sum(pR[j]*N[j, k] for j in range(4)) for k in range(2)]
    Rm = mp.mpf(R)
    # alpha, beta linear in (a, b): m(alpha - beta) = m a ; m(alpha R^{m-1} - beta R^{-m-1}) = m b / R  (drop common -i)
    Mab = mp.matrix([[1, -1], [Rm**(m-1), -Rm**(-m-1)]])
    def ab_coef(a, b):
        return mp.lu_solve(Mab, mp.matrix([a, b/Rm]))
    cf = [ab_coef(a_[k], b_[k]) for k in range(2)]     # (alpha_k, beta_k) for null-space basis vector k
    def Ploc(i, j, lo, hi):
        ai, bi = cf[i]; aj, bj = cf[j]
        # |grad pi|^2 r = (pi'^2 + m^2 pi^2 / r^2) r ; pi = al r^m + be r^-m
        # pi' pi' r = m^2 (al r^{m-1} - be r^{-m-1})(...) r ; m^2 pi pi / r = m^2 (al r^m + be r^-m)(...) / r
        t = m*m*(ai*aj*(Ipow(2*m-1, lo, hi)*2) + bi*bj*(Ipow(-2*m-1, lo, hi)*2))
        return t
    Pl = mp.matrix(2, 2); Pf = mp.matrix(2, 2)
    e = Rm**(-2*m); f = m/(1-e)
    for i in range(2):
        for j in range(2):
            Pl[i, j] = Ploc(i, j, mp.mpf(r0), Rm)
            Pf[i, j] = f*((1+e)*(a_[i]*a_[j] + b_[i]*b_[j]) - 2*Rm**(-m)*(a_[i]*b_[j] + b_[i]*a_[j]))
    return gen_eig_max(Pl, En - Pf)

MS = [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 200, 264]

def table():
    out = {}
    for m in MS:
        gV, gDA, be = gammas(m)
        out[m] = (float(gV), float(gDA), float(be))
    return out

if __name__ == '__main__':
    print("78 a4b_pressure_DA.py: gamma_m^2 over V (72, b = omega(R) = 0) vs over D(A) (b free); beta_m^2 = sup 2piR|b|^2/||Delta u||^2")
    print(f"{'m':>4} {'gam2_V':>10} {'gam2_DA':>10} {'tau_V':>8} {'tau_DA':>8} {'cD_V':>8} {'cD_DA':>8} {'beta2':>10}")
    T = table()
    worst = 0
    for m, (gV, gDA, be) in T.items():
        tV = (gV/(1-gV))**.5; tD = (gDA/(1-gDA))**.5
        worst = max(worst, gDA)
        print(f"{m:4d} {gV:10.6f} {gDA:10.6f} {tV:8.4f} {tD:8.4f} {(1-gV)**-.5:8.4f} {(1-gDA)**-.5:8.4f} {be:10.4g}")
    print(f"sup_m gamma^2_DA (over the listed m) = {worst:.6f}  =>  c_Delta^DA = {(1-worst)**-.5:.4f}")
