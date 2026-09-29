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
def Ecol(k, rOS, grow):   # 31: circle E_H (drift-free) 840 @26, 1900 @100; power law beyond 100
    base = 840*(k/26)**(np.log(1900/840)/np.log(100/26)) if k <= 100 else 1900*(k/100)**grow
    return rOS*base
wI = np.exp(0.648) - 1   # interior weight variation, |grad ln W| <= 0.648 on segments between points of D (|x-x'| <= 1)
wC = 0.121               # collar weight variation (31 §2.2)
def eG(k, th, rOS, grow):
    a, b, c, h, MW, MW2 = cz(k)
    CZ = max(a + th*c, b/th + h)
    out = 0
    for E, w in ((Eint(k), wI), (Ecol(k, rOS, grow), wC)):
        V = max(a + th*(E + w*a), b/th + w*b)
        out = max(out, min(V, CZ))
    return out
def other(th):   # f->e and m->e at k = 26 (decreasing in k)
    MW, MW2 = M(26)
    return max(13.2*MW2/Om, MW*(1 + 1.71*th)/Om)
ks_all = np.unique(np.round(np.geomspace(26, 1e9, 400)).astype(int))
print("k      M0^W   M0^W2   a      b'     c        h       E_int  E_col(1.49, .608)")
for k in [26, 50, 100, 200, 400, 1000, 2000, 10**4, 10**6, 10**8]:
    a, b, c, h, MW, MW2 = cz(k)
    print(f"{k:<7d}{MW:.3f}  {MW2:.3f}  {a:6.1f} {b:6.2f} {c:.3e} {h:7.1f}  {Eint(k):6.1f} {Ecol(k,1.49,.608):8.1f}")
print(f"k->inf: a={(3.51*Minf+(8.38*Minf+1.71*Minf)/al)/Om:.1f} b'={Minf/(al*Om):.2f} c={3873.3*Minf/Om:.4g} h={345.63*Minf/Om:.1f}")
ths = np.linspace(0.02, 0.2, 181)
for lab, Kmax in (("A: all k (current X)", 10**9), ("B: K_max = 300", 300), ("B: K_max = 100", 100), ("B: K_max = 30", 30)):
    for rOS, grow in ((1.36, 0.608), (1.49, 0.608), (2.26, 0.608), (1.49, 0.75)):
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
        print(f"{lab:24s} r_OS={rOS:.2f} collar growth k^{grow}:  e-block = {vals[i]:.4g} at theta = {th:.3f}  (worst finite k = {karg}, other slots {other(th):.0f})")
