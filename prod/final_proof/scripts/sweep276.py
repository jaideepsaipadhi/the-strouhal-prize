"""276: sweep260 + the r >= 50 flux slot of E_ee^tail (weighted-L4 slot, Lemma 276.1/276.2). Float, IND.
e-row per unit B (tail data L2 = 1):
  loc (x lambda_O): 260's 0.202013 ring + 3.7645 z_in + 4.6097 z_out  + 0.4*Lam0out*T/K  (G grad(eta), eta linear on [45,50])
  flux (no lambda_O): s = [C4Os(K-J) * F4 + theta_O * (2/nu) * F2] / M0
     F4 = 2 LamW1 2^{-1/4} (T Y)^{1/2} K^{-3/4},   F2 = Lam0out Y/sqrt K + (Lam0p_out + 0.4 Lam0out) T/K
  LamW1 = sum_{j!=0} sup_{r>=45} W|U_j| (lamw276.py, pol_k16 grid, IND; street beyond 100 assumed <= : S1W).
K* (x*y gate) is the c-row x core product: the flux slot is e-row only, so K* is sweep260's.
usage: OMP_NUM_THREADS=1 python3 sweep276.py [LamW1=1.93] [theta_O=1]"""
import sys, os, numpy as np, warnings
warnings.filterwarnings('ignore')
sys.argv = [sys.argv[0]] + sys.argv[1:]
LW = float(sys.argv[1]) if len(sys.argv) > 1 else 1.93
THO = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
sys.argv = ['sweep260', '0.4355']
import sweep260 as S
import flux276 as F
v = S.V[os.environ.get('V260', '**C2 all + c_ee, DTN c1 (v67 adopted, 309)**')]   # v68 (316): DTN row default; 0F row: V260='C2 all + c_ee, 0F c1 (260 adopted; superseded v67)'
L0o, L0po = S.LOUT
def row(K):
    T, Y, X = S.steps(K, S.EXTA)
    x, r, zi, zo, dw = S.ext(K, v)
    dwloc = dw + 0.4*L0o*T/K
    C4, q1, aq, cab, _ = F.consts(K - S.J); C4o = C4/(1 - q1)
    F4 = 2*LW*2**-0.25*np.sqrt(T*Y)*K**-0.75
    F2 = L0o*Y/np.sqrt(K) + (L0po + 0.4*L0o)*T/K
    out = {M0: (C4o*F4 + THO*(2/S.nu)*F2)/M0 for M0 in (2.49e3, 1.0)}
    return T, Y, dwloc, C4o, q1, F4, F2, out
if __name__ == '__main__':
    kw2, kw0 = S.thresh(v, 2.5, 0.0), S.thresh(v, 2.5, 1.0)
    print(f"K*(x*y<=2.5) = {kw2:.4e} (W2) / {kw0:.4e} (W0)   [sweep260, unchanged by the e-row flux slot]")
    print(" K        T       Y       dw_loc/lamO  C4Os    q1      F4        F2        s(M0=2.49e3)  s(M0=1)   dw_tot(lamO=0.4, M0=2.49e3)")
    for K in (7680, 1.23e5, 1e6, kw2, kw0, 1e7, 1e8):
        T, Y, dl, C4o, q1, F4, F2, o = row(K)
        print(f"{K:<9.4g}{T:<8.4g}{Y:<8.4g}{dl:<13.4g}{C4o:<8.4g}{q1:<8.3g}{F4:<10.3e}{F2:<10.3e}{o[2.49e3]:<14.3e}{o[1.0]:<10.3e}{0.4*dl + o[2.49e3]:.4g}")
