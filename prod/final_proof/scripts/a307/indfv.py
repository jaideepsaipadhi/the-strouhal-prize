# IND (float): the IBP variant  a <= [(eps/4) sigma_S kap^2 + eps c_FV kap]/g  (+ small remainders)
import numpy as np, sympy as sp
from math import sqrt, pi
exec(open("indsplit.py").read().split("allc = ")[0])
eps = 0.136488
e = sp.symbols('eta'); Gs = sp.exp(-e**2/4); Gd_ = [sp.simplify(sp.diff(Gs, e, j)/Gs) for j in range(5)]
R12 = sp.Rational(1, 2)
F1t = {'P1': -Gd_[2], 'P2': -Gd_[3], 'fp': 2*Gd_[2]-e*Gd_[1]-Gd_[0], 'f0': -(4*Gd_[1]+2*Gd_[3]), 'f1': -(2*Gd_[4]+Gd_[2])}
K1t = {'P1': -Gd_[2], 'P2': -Gd_[3], 'fp': 2*Gd_[2]-e*Gd_[1]-R12*Gd_[0], 'f0': -(sp.Rational(5, 2)*Gd_[1]+2*Gd_[3]), 'f1': -(2*Gd_[4]-R12*Gd_[2]), 'f2': R12*Gd_[3]}
Ft = {'psi': Gd_[0], 'P2': -Gd_[2], 'fp': 2*Gd_[1], 'f0': -Gd_[0], 'f1': -2*Gd_[3]-Gd_[1]}
ee = sp.Symbol('ep')
A = {k: (F1t.get(k, 0)*Gs + ee*Gs**2*K1t.get(k, 0)) for k in set(F1t) | set(K1t)}    # a_k (full functions)
dcomp = {'P1': {'psi': 1}, 'P2': {'P1': 1}, 'fp': {'psi': 1, 'fp': -e/2, 'f0': -1}, 'f0': {'fp': 1}, 'f1': {'f0': 1}, 'f2': {'f1': 1}}
FV = {k: Ft.get(k, 0)*Gs for k in ['psi', 'P1', 'P2', 'fp', 'f0', 'f1', 'f2']}
for k, a in A.items():
    FV[k] += sp.diff(a, e) + e/2*a
    for kk, cf in dcomp[k].items(): FV[kk] += a*cf
FV = {k: sp.expand(sp.powsimp(sp.expand(v.subs(ee, eps)))) for k, v in FV.items()}
fn = {k: sp.lambdify(e, v, 'numpy') for k, v in FV.items()}
def FVop(cc): return sum(np.broadcast_to(fn[k](eta), eta.shape)*cc[k] for k in fn)
cFV = opn([FVop(cc) for cc in C])
mS = 3*(-eta/2*G)*(1 + eps*Gt); sig = (mS**2/Gt).max()
kap, g = 1.2594, 0.9709
print('sigma_S = %.4f  c_FV(H, IND) = %.4f  -> a ~ %.4f (kap %.4f) ; with kap 1.158: %.4f' % (sig, cFV, (eps/4*sig*kap**2 + eps*cFV*kap)/g, kap, (eps/4*sig*1.158**2 + eps*cFV*1.158)/g))
