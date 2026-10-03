"""309 (b): reflection of the Dirichlet (v = 0) edge at r = R for the time tail E^ (|k| >= K_E), per angular mode m.
Model (per k != 0, m): unsteady Stokes resolvent (i k Om - nu Lap) u + grad p = 0 on 1 < r < R, stream function
   psi = A r^m + B r^-m + C I_m(kap r) + D K_m(kap r),  kap = sqrt(i k Om / nu), Re kap > 0.
The transparent continuation u~ has, between the source and R, the outgoing potential part r^-m (k-independent, 116-Q/F)
plus a vortical part that is <= e^{-g_k (R - rho_c)} (306 T2-e, Oseen rate g_k; that piece is NOT recomputed here).
Reflection d := (Dirichlet solution) - (transparent) solves the homogeneous problem with
   psi(1) = psi'(1) = 0 (wall: both satisfy it),  psi(R) = -R^-m, psi'(R) = m R^-m-1   (v = 0 at R: u_r ~ psi, u_th = -psi').
Q(k, m) := |u_d|(rho_c) / |u_inc|(rho_c)   (|u|^2 = |m psi/r|^2 + |psi'|^2, per mode; inc = r^-m).
Also Qmax_in(k,m) := sup over r in [1, rho_c] of |u_d|(r)/|u_inc|(rho_c) (grid, IND) -- the d field peaks at rho_c for m >= 1.
k -> infinity limit (boundary layers decouple; normal condition only), closed form:
   Q_inf(m) = (rho_c/R)^{2m} * (1 + rho_c^{-2m}) / (1 - R^{-2m})      [velocity ratio, both components equal weight]
m = 0 at k != 0: u_th solves a Bessel equation (no harmonic swirl: Gamma/r would need a multivalued pressure), so the
m = 0 reflection is purely vortical: <= e^{-g_k D} (306).  arb (python-flint acb), 256 bits.
usage: python3 etail309_arb.py [Omega_lo=0.43] [K_E=87]"""
import sys
from flint import acb, arb, acb_mat, ctx
ctx.prec = 256
Om = arb(sys.argv[1]) if len(sys.argv) > 1 else arb('0.43')
KE = int(sys.argv[2]) if len(sys.argv) > 2 else 87
nu = arb(2)/65

def basis(m, kap, r):
    """psi, psi' of the 4 basis functions at r (acb)."""
    r = acb(r); M = acb(m)
    Iv, Kv = (kap*r).bessel_i(M), (kap*r).bessel_k(M)
    Ip = kap*((kap*r).bessel_i(M-1) - M/(kap*r)*Iv)
    Kp = kap*(-(kap*r).bessel_k(M-1) - M/(kap*r)*Kv)
    return [r**M, r**(-M), Iv, Kv], [M*r**(M-1), -M*r**(-M-1), Ip, Kp]

def Q(k, m, R, rc, grid=0):
    kap = (acb(0, 1)*k*Om/nu).sqrt()
    if kap.real < 0: kap = -kap
    p1, d1 = basis(m, kap, 1); pR, dR = basis(m, kap, R)
    # scale columns: I by 1/I_m(kap R), K by 1/K_m(kap)
    sI, sK = pR[2], p1[3]
    def sc(v): return [v[0], v[1], v[2]/sI, v[3]/sK]
    rows = [sc(p1), sc(d1), sc(pR), sc(dR)]
    A = acb_mat(rows)
    b = acb_mat([[0], [0], [-acb(R)**(-m)], [acb(m)*acb(R)**(-m-1)]])
    x = A.solve(b)
    def u2(r):
        p, d = basis(m, kap, r); p, d = sc(p), sc(d)
        ps = sum((x[i, 0]*p[i] for i in range(4)), acb(0)); dps = sum((x[i, 0]*d[i] for i in range(4)), acb(0))
        return (abs(acb(m)*ps/r)**2 + abs(dps)**2).sqrt()
    inc = (arb(m)**2*arb(rc)**(-2*m-2) + arb(m)**2*arb(rc)**(-2*m-2)).sqrt()
    q = u2(rc)/inc
    if grid:
        mx = max((u2(arb(1) + (arb(rc) - 1)*i/grid)/inc).upper() for i in range(1, grid + 1))
        return q, mx
    return q, None

def Qinf(m, R, rc):
    R, rc = arb(R), arb(rc)
    return (rc/R)**(2*m)*(1 + rc**(-2*m))/(1 - R**(-2*m))

if __name__ == '__main__':
    print(f"Omega_lo = {Om}, K_E = {KE}, nu = 2/65")
    for (rc, R) in ((50, 300), (40, 100), (100, 300), (40, 300), (250, 300)):
        print(f"\n(rho_c, R) = ({rc}, {R})")
        for m in (1, 2, 3, 5):
            line = []
            for k in (KE, 130, 287, 600, 3000, 10000):
                try:
                    q, _ = Q(k, m, R, rc)
                    line.append(f"k={k}: {q.str(6)}")
                except ZeroDivisionError:
                    line.append(f"k={k}: (arb solve lost precision; skipped)")
            print(f"  m={m}: " + "  ".join(line) + f"   | k->inf {Qinf(m, R, rc).str(6, radius=False)}")
        q, mx = Q(KE, 1, R, rc, grid=200)
        print(f"  m=1 k=K_E: sup_[1,rho_c] |u_d| / |u_inc(rho_c)| (grid 200, IND) <= {mx}")
