# 43: assemble the G->e block under the region-wise min(velocity route, CZ route), optimise theta_H,
# for (A) the current X (Hoelder e-slot for every |k| >= 26, k -> infinity included) and (B) a Hoelder e-slot truncated at K_max.
# FLOAT, INDICATIVE.  Inputs: E_int(k) from eblock_vel_kernel.py (Om = 0.42), the 31 collar numbers (drift-free, circle),
# the O/S collar ratio r_OS, the CZ entries from eblock_vel_cz.py.  Usage: python3 eblock_vel_assemble.py
import numpy as np, sys
sys.argv = ['x', '0.42']
exec(open('/root/cyl/prod/final_proof/scripts/eblock_vel_cz.py').read().split('if __name__')[0])
Minf = 1.738594                                  # int_0^inf |K0(e^{i pi/4} r)| r dr  (k -> infinity limit of M0^W, M0^{W2})
kk = [26, 35, 50, 70, 100, 150, 200, 300, 400, 600, 1000]
tab = {k: masses(k) for k in kk}
def M(k):
    if k <= 1000:
        return tuple(np.interp(np.log(k), np.log(kk), [tab[q][i] for q in kk]) for i in (0, 1))
    return tuple(Minf + (tab[1000][i] - Minf)*np.sqrt(1000/k) for i in (0, 1))
def cz(k):
    MW, MW2 = M(k)
    return (3.51*MW2 + (8.38*MW + 1.71*MW2)/al)/Om, MW2/(al*Om), 3873.3*MW2/Om, 345.63*MW2/Om, MW, MW2
Eint_k = [26, 100, 400, 1000]; Eint_v = [99.2, 104.1, 137.4, 173.8]
def Eint(k):
    return np.interp(np.log(k), np.log(Eint_k), Eint_v) if k <= 1000 else 173.8*(k/1000)**0.375
# 52: collar E_H from DIRECT M^1 computation (52_COLLAR_LARGEK.md), replacing 43's r_OS x 31-drift-free power law.
# ECOL[label] = {k: circle E_H WITHOUT W-variation}; beyond the last computed k: proved asymptotic rate k^{7/8}
# (52 §2) times the last computed value.
import json, os
ECOL = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'collar_largek_values.json')))
def Ecol(k, lab, grow=0.875):
    t = sorted((float(a), b) for a, b in ECOL[lab].items()); ks = np.array([a for a, b in t]); vs = np.array([b for a, b in t])
    if k <= ks[-1]: return float(np.exp(np.interp(np.log(k), np.log(ks), np.log(vs))))
    return float(vs[-1]*(k/ks[-1])**grow)
wI = np.exp(0.648) - 1   # interior weight variation, |grad ln W| <= 0.648 on segments between points of D (|x-x'| <= 1)
wC = 0.121               # collar weight variation (31 §2.2)
def eG(k, th, lab, grow):
    a, b, c, h, MW, MW2 = cz(k)
    CZ = max(a + th*c, b/th + h)
    out = 0
    for E, w in ((Eint(k), wI), (Ecol(k, lab, grow), wC)):
        V = max(a + th*(E + w*a), b/th + w*b)
        out = max(out, min(V, CZ))
    return out
def other(th):   # f->e and m->e at k = 26 (decreasing in k)
    MW, MW2 = M(26)
    return max(13.2*MW2/Om, MW*(1 + 1.71*th)/Om)
ks_all = np.unique(np.round(np.geomspace(26, 1e9, 400)).astype(int))
print("k      M0^W   M0^W2   a      b'     c        h       E_int  E_col(circle)")
for k in [26, 50, 100, 200, 400, 1000, 2000, 10**4, 10**6, 10**8]:
    a, b, c, h, MW, MW2 = cz(k)
    print(f"{k:<7d}{MW:.3f}  {MW2:.3f}  {a:6.1f} {b:6.2f} {c:.3e} {h:7.1f}  {Eint(k):6.1f} {Ecol(k,'circle'):8.1f}")
print(f"k->inf: a={(3.51*Minf+(8.38*Minf+1.71*Minf)/al)/Om:.1f} b'={Minf/(al*Om):.2f} c={3873.3*Minf/Om:.4g} h={345.63*Minf/Om:.1f}")
ths = np.linspace(0.02, 0.2, 181)
for lab, Kmax in (("A: all k (fallback, level-3 tail)", 10**9), ("E: K_E = 300 (sup K_GP)", 300), ("E: K_E = 190", 190), ("E: K_E = 100", 100), ("E: K_E = 60", 60)):
    for rOS, grow in (('halfplane', 0.875), ('circle', 0.875), ('sure', 0.875), ('sure', 1.0)):
        ks = ks_all[ks_all <= Kmax]
        vals = []
        for th in ths:
            e = max(max(eG(k, th, rOS, grow) for k in ks), other(th))
            if Kmax >= 10**9:     # k -> infinity: velocity routes diverge, CZ limit
                a, b, c, h = (3.51*Minf + (8.38*Minf + 1.71*Minf)/al)/Om, Minf/(al*Om), 3873.3*Minf/Om, 345.63*Minf/Om
                e = max(e, max(a + th*c, b/th + h))
            vals.append(e)
        i = int(np.argmin(vals)); th = ths[i]
        karg = max(ks, key=lambda k: eG(k, th, rOS, grow))
        print(f"{lab:24s} collar={rOS:6s} collar growth k^{grow}:  e-block = {vals[i]:.4g} at theta = {th:.3f}  (worst finite k = {karg}, other slots {other(th):.0f})")
