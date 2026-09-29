# 52: re-run of the 43 assembly with the DIRECT large-k M^1 collar values (52 §2) in place of r_OS x (31 circle) x k^grow.
# FLOAT, INDICATIVE. E_col(k) = c_circ * E_H^{O,half-plane}(k): 41 values at 26/100 (circle, no W-var: 1240/1998),
# 52 direct values at 300..3e4, and the proved asymptote C* k^{7/8} beyond (52 §3). Usage: python3 eblock_52_assemble.py
import numpy as np, sys
ARGV = list(sys.argv)
src = open('/root/cyl/prod/final_proof/scripts/eblock_vel_assemble.py').read().split('ks_all =')[0]
exec(src)
CC = 1.03                                   # circle / half-plane (41: 1240/1205, 1998/1952)
KC = [26, 100, 300, 1000, 3000, 10000, 30000]
def make(EHO, cstar):
    v = [1240, 1998] + [CC*e for e in EHO]
    def Ecol52(k, *_):
        if k <= KC[-1]: return float(np.exp(np.interp(np.log(k), np.log(KC), np.log(v))))
        return CC*cstar*k**0.875
    return Ecol52
def run(Ecol52, lab):
    global Ecol
    Ecol = Ecol52
    ks = np.unique(np.round(np.geomspace(26, 1e9, 250)).astype(int)); ths = np.linspace(0.04, 0.14, 101)
    a_, b_, c_, h_ = (3.51*Minf + (8.38*Minf + 1.71*Minf)/al)/Om, Minf/(al*Om), 3873.3*Minf/Om, 345.63*Minf/Om
    vals = [max(max(eG(k, th, 1, 0) for k in ks), other(th), a_ + th*c_ if False else max(a_ + th*c_, b_/th + h_)) for th in ths]
    i = int(np.argmin(vals)); th = ths[i]; kw = max(ks, key=lambda k: eG(k, th, 1, 0))
    # crossover: first k where the collar velocity route exceeds CZ at this theta
    def V(k):
        a, b, c, h, MW, MW2 = cz(k); E = Ecol(k); return max(a + th*(E + wC*a), b/th + wC*b), max(a + th*c, b/th + h)
    kx = next((k for k in ks if V(k)[0] > V(k)[1]), None)
    print(f"{lab:40s} e-block = {vals[i]:.4g} at theta = {th:.3f}; worst k = {kw}; collar->CZ crossover k = {kx}")
    return vals[i]
if __name__ == "__main__":
    import json
    EHO = json.loads(ARGV[1])
    cs = float(ARGV[2]) if len(ARGV) > 2 else 31.1
    Eold = lambda k, r=1.49, g=0.608: r*(840*(k/26)**(np.log(1900/840)/np.log(100/26)) if k <= 100 else 1900*(k/100)**g)
    if len(ARGV) > 3: run(lambda k, *_: Eold(k), "43 baseline (r_OS 1.49, k^0.608)")
    run(make(EHO, cs), "52 direct collar (central)")
    run(make([1.10*e for e in EHO], 1.10*cs), "52 direct collar x1.10 (sure-form margin)")
    run(make([2*e for e in EHO], 2*cs), "52 direct collar x2 (stress)")
