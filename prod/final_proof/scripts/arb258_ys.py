"""arb258_ys.py -- doc 258: RIGOROUS y_S(k) (m = 0, 0F, core) at the C^2 cut. arb216_m0 with chi = 1 - s(tau),
s = 6t^5-15t^4+10t^3 (CUT=5, default) or 3t^2-2t^3 (CUT=3, reproduces 216). p = -s'(tau), chi' = p/(Lt), Lap chi = p'/(L^2 t^2),
(Lap chi)' = p''/(L^3 t^3) - 2p'/(L^2 t^3). At CUT=5, [Lap chi]_{r1,r2} = 0 (Lemma 244.1): F2 = lam chi' - nu (Lap chi)' is the WHOLE
beta-output (no delta part), so y_S is a full H^-1 bound. Point evaluations; NaN / loose balls -> PREC escalation 320 -> 640 -> 1280.
usage: CUT=5 python3 arb258_ys.py k1 k2 ...   |  CUT=5 python3 arb258_ys.py --file kfile out.json"""
import sys, os, json, time
os.environ.setdefault('PREC', '640')
import importlib, arb216_m0 as A
from flint import arb, ctx
CUT = int(os.environ.get('CUT', 5)); L = A.L; r1 = A.r1
def chi(t):
    tau = (t/r1).log()/L
    if CUT == 5: p = -30*tau**2*(1 - tau)**2; pp = -60*tau*(1 - tau)*(1 - 2*tau); ppp = -60*(1 - 6*tau + 6*tau*tau)
    else:        p = -6*tau + 6*tau*tau;       pp = -6 + 12*tau;                  ppp = 12 + 0*tau
    c1 = p/(L*t); lap = pp/(L*L*t*t); dlap = ppp/(L**3*t**3) - 2*pp/(L*L*t**3); c2 = lap - c1/t
    return c1, c2, lap, dlap
A.chi = chi
def ys_cert(k):
    global A
    for prec in (640, 480, 320, 1000, 1280):   # flint Bessel K loses digits in prec-dependent |z| bands; switch prec
        if ctx.prec != prec:
            os.environ['PREC'] = str(prec); A = importlib.reload(A); A.chi = chi   # module constants at the new precision
        Tb, Ta, _, _ = A.ys(arb(k)); v = Tb + Ta
        if v.is_finite() and v.rad() < 1e-4*abs(v.mid()): return float(v.upper()), prec
    raise RuntimeError(f'no enclosure at k={k}')
if __name__ == '__main__':
    if sys.argv[1] == '--file':
        ks = [float(x) for x in open(sys.argv[2]).read().split()]; out = []
        if len(sys.argv) > 4:   # resume from a previous log: lines 'k v prec t'
            done = {float(l.split()[0]): (float(l.split()[1]), int(l.split()[2])) for l in open(sys.argv[4]) if l[0].isdigit()}
            out = [[k, *done[k]] for k in ks if k in done]; ks = [k for k in ks if k not in done]
        for k in ks:
            t0 = time.time(); v, p = ys_cert(repr(k)); out.append([k, v, p])
            print(f"{k!r} {v:.10f} {p} {time.time()-t0:.1f}", flush=True)
        json.dump(out, open(sys.argv[3], 'w'))
    else:
        for k in sys.argv[1:]:
            t0 = time.time(); v, p = ys_cert(k); print(f"k={k} CUT={CUT} y_S <= {v:.10f} (prec {p}) [{time.time()-t0:.1f}s]", flush=True)
