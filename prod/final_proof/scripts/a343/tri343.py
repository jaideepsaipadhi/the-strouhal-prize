"""343 (1): exact Galerkin coupling factors for ALL harmonic blocks k (incl. k>=4) from exact Hermite triples.
T_{m;ab} = -int psi_m' psi_a psi_b deta (328 basis: psi_m(eta/sqrt2) Hermite functions; here in the orthonormal variable).
Identities checked in arb (python-flint acb.integral):
  (I1) cyclic IBP: T_{m;ab} + T_{a;mb} + T_{b;am} = 0   (int (psi_m psi_a psi_b)' = 0)
  (I2) T_{1;00} = -2 T_{0;01}                             (special case of I1)
  (I3) parity: T_{m;ab} = 0 unless m+a+b odd;  (I4) T_{m;ab} = T_{m;ba}
n_eta = 1 closure: harmonic k carries mode c(k) = 0 (k odd) / 1 (k even, k != 0)  [street parity: omega_odd even, omega_even odd];
factor f(k; j, l) = T_{c(k); c(j), c(l)} / T_{0;01} for j, l, k != 0  (k = 0 rows/cols keep 312's rule).
usage: python3 tri343.py [MMAX=6] [KMAX=8]   -> tri343.json"""
import sys, json, numpy as np
from flint import arb, acb, ctx
sys.path.insert(0, '/root/cyl/prod/final_proof/scripts/a329')
MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6; KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 8
def herm_exact(Mh):   # = street329._herm_exact (328 verbatim)
    NGH = 3*Mh+8; tq, wq = np.polynomial.hermite.hermgauss(NGH); e = tq*np.sqrt(2/3); w = wq*np.sqrt(2/3)
    Hh = np.zeros((Mh+1, NGH)); Hh[0] = np.pi**-.25; Hh[1] = np.sqrt(2)*e*Hh[0]
    for m in range(2, Mh+1): Hh[m] = np.sqrt(2/m)*e*Hh[m-1]-np.sqrt((m-1)/m)*Hh[m-2]
    I3 = np.einsum('ae,be,ce,e->abc', Hh, Hh, Hh, w); T = np.zeros((Mh, Mh, Mh))
    for m in range(Mh): T[m] = -(np.sqrt(m/2)*I3[m-1, :Mh, :Mh] if m > 0 else 0)+np.sqrt((m+1)/2)*I3[m+1, :Mh, :Mh]
    return T
T = herm_exact(MMAX+1)
ctx.prec = 120
def psi(m, x):   # orthonormal Hermite function in arb (recurrence)
    p0 = arb.pi()**arb(-0.25)*(-x*x/2).exp()
    if m == 0: return p0
    p1 = arb(2).sqrt()*x*p0
    for n in range(2, m+1): p0, p1 = p1, (arb(2)/n).sqrt()*x*p1-(arb(n-1)/n).sqrt()*p0
    return p1
def dpsi(m, x): return (arb(m)/2).sqrt()*psi(m-1, x)*(1 if m else 0)-(arb(m+1)/2).sqrt()*psi(m+1, x)
def Tarb(m, a, b):
    f = lambda z, an: acb(-dpsi(m, z.real)*psi(a, z.real)*psi(b, z.real))
    return acb.integral(f, -14, 14).real   # tails < e^{-3*14^2/2}
err = 0.0; cyc = 0.0; nchk = 0
for m in range(MMAX+1):
    for a in range(MMAX+1):
        for b in range(a, MMAX+1):
            if (m+a+b) % 2 == 0: assert abs(T[m, a, b]) < 1e-14; continue
            v = Tarb(m, a, b); err = max(err, abs(float(v.mid())-T[m, a, b])); nchk += 1
for m in range(MMAX+1):
    for a in range(MMAX+1):
        for b in range(MMAX+1): cyc = max(cyc, abs(T[m, a, b]+T[a, m, b]+T[b, a, m])); assert abs(T[m, a, b]-T[m, b, a]) < 1e-14
t100, t001 = Tarb(1, 0, 0), Tarb(0, 0, 1); ratio = t100/t001
c = lambda k: 0 if abs(k) % 2 else 1
fac = {f"{k};{j},{k-j}": float(T[c(k), c(j), c(k-j)]/T[0, 0, 1]) for k in range(KMAX+1) for j in range(-KMAX, KMAX+1)
       if j != 0 and k-j != 0 and k != 0 and abs(k-j) <= KMAX}
import street329 as P   # check street329's _etaf reproduces the table for every block (incl. k >= 4)
mis = max(abs(P._etaf(int(key.split(';')[1].split(',')[0]), int(key.split(',')[1]))-v) for key, v in fac.items())
classes = sorted({(c(int(key.split(';')[0])), c(int(key.split(';')[1].split(',')[0])), c(int(key.split(',')[1])), v) for key, v in fac.items()})
print(f"[343 tri] float vs arb: {nchk} nonzero triples (m,a,b <= {MMAX}): max |diff| = {err:.2e}; cyclic IBP max = {cyc:.2e}")
print(f"[343 tri] arb: T_1;00 = {t100.str(15)}  T_0;01 = {t001.str(15)}  ratio = {ratio.str(15)}")
print(f"[343 tri] n_eta=1 factor classes (c(k);c(j),c(l) -> f): {classes};  street329._etaf vs table over all |k|,|j|,|l| <= {KMAX}: max diff {mis:.1e}")
json.dump(dict(MMAX=MMAX, KMAX=KMAX, float_vs_arb=err, cyclic=cyc, T100=t100.str(20), T001=t001.str(20), ratio=ratio.str(20),
               classes=[list(x) for x in classes], etaf_mismatch=mis, factors=fac, T=T.tolist()),
          open('/root/cyl/prod/final_proof/scripts/a343/tri343.json', 'w'), indent=1)
