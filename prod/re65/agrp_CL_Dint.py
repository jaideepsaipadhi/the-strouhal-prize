# agrp_CL.py -- rigorous bound on C_L = ||Lam T0 Lam^{-1}|| on the even, flux-free class (modes n>=2 even), H norm.
# Exact identity (verified symbolically): L T0 = T0 L - T0/2 + 2B,  B g = G' g' - G'' g   =>
#   K := Lam T0 Lam^{-1} = T0 + (1/2) T0 Lam^{-1} - 2 B Lam^{-1}.
# Split K = M + E Q with M = T0 + E P (E = K - T0), P = modes < NN, Q = modes >= NN.
# ||M|| by the round-3 refined block bound (same PT0Q Gram, same d_T >= ||QT0Q||); only the P-columns change.
# ||E Q|| <= ||T0||/(2 lam_N) + 2( sup|G'| ||d Lam^{-1} Q|| + sup|G''| / lam_N ),
#   sup|G'| = 1/sqrt(2e), sup|G''| = 1/2, ||d Lam^{-1} Q||^2 <= 1/lam_N + 1/(2 lam_N^2)  (since ||g'||_H^2 = <Lam g,g> + ||g||^2/2).
import os as _os
_NU=_os.environ.get('PPL_NU','0.04'); _D=_os.environ.get('PPL_D','1.52')
# [253] D may be a point 'x', an arb ball '[m +/- r]', or an interval 'lo,hi' (arb union).
def _Dparse(s):
    from flint import arb as _a
    if ',' in s:
        lo, hi = s.split(','); return _a(lo).union(_a(hi))
    return _a(s)
_DHI = _D.split(',')[-1]   # mpmath paths: upper endpoint (worst case; monotone increasing in D, see doc 253 §2)

import sys, runpy
NNarg = sys.argv[1] if len(sys.argv) > 1 else '40'
sys.argv = ['agrp_T0_even.py', NNarg]
S = runpy.run_path('agrp_T0_even.py')
arb=S['arb']; arb_mat=S['arb_mat']; IDX=S['IDX']; N=S['N']; NN=S['NN']; c=S['c']; He=S['He']; X=S['X']
s2=S['s2']; is2=S['is2']; half=S['half']; one=S['one']; nrmI=S['nrmI']; ipH_pp=S['ipH_pp']; phi=S['phi']
Tphi=S['Tphi']; A=S['A']; GS=S['GS']; dT=S['dT']; refined=S['refined']; Tbar=S['Tbar']
def Kphi(n):  # (p, a=1): (1+1/(2lam))T phi_n - (2/lam)(G' phi_{n+1} - G'' phi_n)
    lam = arb(n) / 2
    pT, _ = Tphi(n)
    Gp = -X * is2                       # G' = -(eta/2)G, eta = sqrt2 x, G = e^{-x^2/2}
    Gpp = (X * X - 1) * half            # G'' = (eta^2/4 - 1/2) G
    pB = Gp * (c[n + 1] * He[n + 1]) - Gpp * (c[n] * He[n])
    return ((1 + 1 / (2 * lam)) * pT - (2 / lam) * pB, one)
cols = [None if n == 0 else Kphi(n) for n in IDX]
AK = arb_mat(N, N); GK = arb_mat(N, N)
for j, n in enumerate(IDX):
    if n == 0: continue
    for i, m in enumerate(IDX):
        AK[i, j] = ipH_pp(phi(m), cols[j]) / (S['nrm2'][m] * S['nrm2'][n]).sqrt()
    for jj, nn in enumerate(IDX):
        if nn == 0: continue
        GK[j, jj] = ipH_pp(cols[j], cols[jj]) / (nrmI[j] * nrmI[jj]).sqrt()
CG = GK - AK.transpose() * AK
M = refined(AK, CG, GS - A * A.transpose(), dT, '||M||')
lamN = arb(NN) / 2
EQ = Tbar / (2 * lamN) + 2 * ((1 / (2 * arb(1).exp())).sqrt() * (1 / lamN + 1 / (2 * lamN * lamN)).sqrt() + half / lamN)
CL = M + EQ
print('NN', NN, '||M|| <=', M.upper(), ' ||EQ|| <=', EQ.upper(), '  C_L <=', CL.upper())
for R0 in (200, 300, 400):
    e0 = _Dparse(_D) / (4 * arb.pi() * arb(_NU)).sqrt() / arb(R0).sqrt()
    a = e0 * (CL / (1 - e0 * CL) + (1 + Tbar) / (1 - e0 * Tbar))
    print('R0', R0, 'eps0', e0.upper(), 'a <=', a.upper(), 'Gamma_1 <=', (1 / (1 - a)).upper() if a.upper() < 1 else 'FAIL')
import numpy as np
Gf = np.array([[float(GK[i, j].mid()) for j in range(N)] for i in range(N)])
print('Galerkin lower ||K P|| >=', np.sqrt(np.linalg.eigvalsh(Gf)[-1]))
