"""89 (4): rigorous P1 (61's poinc_bubble.certify, unchanged) + arb Q on the layout the Galerkin code actually uses:
gal_basis.RadialBasis.from_layout('doc80') = 80 §3.4 nodes rounded to 2^-10 (exact dyadic rationals), element 28 split at
100 - 1/128, lift element [100-1/128, 100] with p = 5.  29 elements.  Nodes/p are read FROM gal_basis (no retyping) and
converted to fmpq exactly (dyadics are exact floats).  Raises p_e if Lambda_r < need.  Q as in p1_level2_Q28.py.
Usage: python3 p1_doc80.py  -> p1_doc80.json/.log"""
import sys, json, time
d0 = __file__.rsplit('/', 1)[0]; sys.path.insert(0, d0); sys.path.insert(0, d0 + '/gal')
import numpy as np
from flint import fmpq, arb, ctx
from poinc_bubble import certify
from gal_basis import RadialBasis
ctx.prec = 256
Bs = RadialBasis.from_layout('doc80')
def exq(x):
    n, d = float(x).as_integer_ratio(); return fmpq(n, d)
EL = [(exq(a), exq(b)) for a, b in Bs.elems]; P = list(Bs.p) if hasattr(Bs, 'p') else None
assert len(EL) == 29 and EL[-1][1] == 100 and EL[-1][0] == fmpq(12799, 128) and EL[0][0] == 1
for (a, b), (c, d) in zip(EL[:-1], EL[1:]): assert b == c
for a, b in EL[:-1]: assert (a*1024).denom() == 1 and (b*1024).denom() == 1 or b == fmpq(12799, 128)
M, MU = 603, 1.0
nu = arb(2)/65; t1 = arb('0.188')
def target(b): return 175.3 if b <= 1.5 else 36.01 if b <= 4 else 17.64 if b <= 28 else 6.03
def Gs(b): return 5.5 if b <= 1.5 else 2.5 if b <= 4 else 0.6 if b <= 30 else 0.07
if __name__ == "__main__":
    t0 = time.time(); out = []
    for i, (a, b) in enumerate(EL):
        p0 = P[i]; p = p0; af, bf = float(a), float(b); h = (bf - af)/2; rho = (a + b)/(b - a)
        need = max(target(bf), M/(MU*af))
        while True:
            r = certify(p, rho); lam = 1/(h*np.sqrt(r["lam"]))
            ok = r["certified"] and lam >= need
            if ok or not r["certified"]: break
            p += 1
        print("e%02d [%.10g, %.10g] rho=%.4f p=%d%s Lr=%.4f need=%.4f margin=%+.2f%% cert=%s"
              % (i+1, af, bf, float(rho), p, "*" if p != p0 else "", lam, need, 100*(lam/need-1), r["certified"]), flush=True)
        r.update(e=i+1, a=str(a), b=str(b), p0=p0, p=p, need=need, Lambda_r=lam, meets=bool(ok)); out.append(r)
    json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
    # ---- Q in arb (formula of p1_level2_Q28.py / bl_level2_Q.py) ----
    c = arb(M)/(M-2); a_s = arb(0); rf = arb(0); allok = True; binder = None
    for d in out:
        a, b = arb(fmpq(*map(int, d['a'].split('/'))) if '/' in d['a'] else int(d['a'])), \
               arb(fmpq(*map(int, d['b'].split('/'))) if '/' in d['b'] else int(d['b']))
        bf = float(b.mid()); h = (b - a)/2
        n_, d_ = map(int, d['lam_q'].split('/')); lr = 1/(h*(arb(n_)/d_).sqrt())
        G = arb(Gs(bf)); Gf = 2*G; L = arb('175.3') if bf <= 1.5 else ((G*3)/(nu*t1)).sqrt()
        angS = arb(M+1)/(c.sqrt()*b); angF = (arb(M)*(M+1)/c.sqrt()).sqrt()/b
        ok = bool(lr >= L and angS >= L and angF >= L); allok &= ok
        tS = max(G/lr**2, c*G*b*b/arb(M+1)**2); tF = max(Gf/lr**2, c.sqrt()*Gf*b*b/(arb(M)*(M+1)))
        if bool(tS > a_s) or bool(tF > rf): binder = d['e']
        a_s = max(a_s, tS); rf = max(rf, tF)
        print(f"  e{d['e']:02d} p={d['p']:2d} Lr={float(lr.mid()):10.3f} L={float(L.mid()):8.3f} angS={float(angS.mid()):8.3f} "
              f"Q_e={float(((tS+tF)/nu).mid()):.4e} {'ok' if ok else 'FAIL'}")
    Q = (a_s + rf)/nu
    print(f"all certified: {all(d['certified'] for d in out)}  all meet need: {all(d['meets'] for d in out)}  "
          f"p changed: {[(d['e'], d['p0'], d['p']) for d in out if d['p'] != d['p0']]}")
    print(f"Q = {Q.str(12)}  Q<=0.188: {bool(Q <= t1)}  margin {float(((t1/Q)-1).mid())*100:.4f}%  elements ok: {allok}  "
          f"time {time.time()-t0:.1f}s")
