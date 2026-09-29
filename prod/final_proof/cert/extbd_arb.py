# 17 item 8b: arb port of scripts/extbd_cert.py (08 EXT-BDRY overlap constants Q_v, Q_q on 100<=|x|<=1e6).
# Same majorants and reduction as 08 §4 (Lemma K0 Phi_0, Phi_1 = 8.40 W^-2, Phi_N = 1/(2 pi|z|)); every
# enclosure is an arb ball (no float padding). The phi-partition is taken from the float code (it only has to
# COVER [-pi, pi]; its end points are replaced by the exact arb -pi, pi).
# Usage:
#   python3 extbd_arb.py box Ra Rb ta tb          one box (sandbox spot-check)
#   python3 extbd_arb.py worst                    the two float-critical boxes of extbd_cert.log
#   python3 extbd_arb.py full Tv Tq [i0 i1]       branch and bound in arb over shells i0..i1-1 of Re (all 23 by default)
import sys, math, time
sys.path.insert(0, '/root/cyl/prod/final_proof/scripts')
_av = sys.argv; sys.argv = sys.argv[:1]
import extbd_cert as F                       # float code: partition() and the box list only
sys.argv = _av
from flint import arb, ctx
ctx.prec = 64
PI = arb.pi(); NU = arb(2)/65; A = 1/(2*NU); SQ2 = arb(2).sqrt()
R1, R2, DEL = arb(98), arb(99), arb(2)
SMAX = 1/(2*A)
def iv(lo, hi):
    lo, hi = arb(lo), arb(hi); return arb(lo).union(hi)
def lo_(v): return arb(v.lower())
def hi_(v): return arb(v.upper())
def Fs(sb):                                   # max of sqrt(s) e^{-a s} over the ball sb (s>=0), unimodal, peak at SMAX
    slo, shi = max(sb.lower(), 0), sb.upper(); slo, shi = arb(slo), arb(shi)
    f = lambda s: s.sqrt()*(-A*s).exp()
    if shi <= SMAX: return hi_(f(shi))
    if slo >= SMAX: return hi_(f(slo))
    return hi_(f(SMAX))
def cos_rng(l, h, shift=0):
    """range enclosure of cos(t - shift*pi/2) over [l,h] (arb end points): end values plus +/-1 if an
    extremum (t - shift*pi/2 = j*pi) may lie inside (conservative float test with 1e-9 slack)."""
    sh = PI*shift/2
    c1 = (l - sh).cos(); c2 = (h - sh).cos(); out = c1.union(c2)
    lf, hf = float((l - sh).lower()) - 1e-9, float((h - sh).upper()) + 1e-9
    for j in range(math.floor(lf/math.pi), math.ceil(hf/math.pi) + 1):
        if lf <= j*math.pi <= hf: out = out.union(arb(1 if j % 2 == 0 else -1))
    return out
def kern(x1, x2, rho, ph, cs):
    y1 = rho*cs[0]; y2 = rho*cs[1]
    z1 = x1 - y1; z2 = x2 - y2
    def sq(z):                                  # interval square: [lo, hi] as arbs (no ball dependency loss)
        l, h = lo_(z), hi_(z)
        lo = arb(0) if (z.lower() <= 0 <= z.upper()) else min(lo_(l*l), lo_(h*h), key=float)
        return lo, max(hi_(l*l), hi_(h*h), key=float)
    a1, b1 = sq(z1); a2, b2 = sq(z2)
    rlo = max(lo_((a1 + a2).sqrt()), arb(1), key=float)        # |z| >= |x|-|y| >= 1
    r = rlo.union(hi_((b1 + b2).sqrt()))
    # s = |z| - z1 >= max(rlo - z1hi, z2^2/(|z|+z1)_hi)
    s_a = rlo - hi_(z1)
    z2sq_lo = a2
    den = hi_(r) + hi_(z1)
    s_b = z2sq_lo/den if den > 0 else arb(0)
    slo = max(lo_(s_a), lo_(s_b), arb(0), key=float)
    shi = hi_(r) - lo_(z1)
    E0b = (PI/(2*A*rlo)).sqrt()
    P0 = ((-A*slo).exp()*E0b*(A/PI + SQ2/(4*PI*rlo))
          + (SQ2*A/(2*PI))*E0b*(2/rlo).sqrt()*(1 + 3/(8*A*rlo)).sqrt()*Fs(slo.union(shi))
          + SQ2/(2*PI*rlo))
    P1 = arb('8.40')/((1+rlo)*(1+slo)); PN = 1/(2*PI*rlo)
    Wy2 = (1+lo_(rho))*(1 + lo_(rho)*lo_(1 - cs[0]))
    iWy = 1/Wy2.sqrt()
    return hi_(P0*iWy), hi_(P1*iWy), hi_(PN*iWy)
NRC = 4
def box_bound(Ra, Rb, ta, tb):
    R = iv(Ra, Rb); th = iv(ta, tb); ct = cos_rng(arb(ta), arb(tb)); x1 = R*ct; x2 = R*cos_rng(arb(ta), arb(tb), 1)
    Rm = 0.5*(Ra+Rb); tm = 0.5*(ta+tb); e = F.partition(Rm*math.cos(tm), Rm*math.sin(tm), 98.5)
    E = [-PI] + [arb(float(v)) for v in e[1:-1]] + [PI]
    I = [arb(0)]*3; Ic = arb(0)
    rb = [R1 + (R2-R1)*k/NRC for k in range(NRC+1)]
    for i in range(len(E)-1):
        ph = E[i].union(E[i+1]); df = E[i+1] - E[i]
        cs = (cos_rng(E[i], E[i+1]), cos_rng(E[i], E[i+1], 1))
        for k in range(NRC):
            rho = rb[k].union(rb[k+1]); K = kern(x1, x2, rho, ph, cs)
            meas = (2/DEL)*(rb[k+1]**2 - rb[k]**2)/2*df
            for j in range(3): I[j] += K[j]*meas
        for p in (R1, R2):
            Ic += kern(x1, x2, p, ph, cs)[0]*p*df
    Wx = hi_(((1+hi_(R))*(1 + hi_(R)*hi_(1 - ct))).sqrt())
    Qv = Wx*((1+NU/R1)*I[0] + NU*Ic + 2*NU*I[1] + I[2]); Qq = Wx*I[0]
    return float(Qv.upper()), float(Qq.upper())
if __name__ == "__main__":
    t0 = time.time(); mode = sys.argv[1]
    if mode == 'box':
        a = list(map(float, sys.argv[2:6])); print('arb', box_bound(*a), 'float', F.box_bound(*a))
    elif mode == 'worst':
        for b in [(100.25, 100.5, 1.3192234775816514, 1.325359400733194), (483900.040424961, 484199.95123662794, 0.0, 0.0007669903939428206)]:
            print(b, 'arb', box_bound(*b), 'float', F.box_bound(*b), flush=True)
    elif mode == 'full':
        # 22 §2: pod-ready.  optional shell range i0 i1 (indices into Re) so the run can be split over cores/sessions;
        # every shell prints one CERTIFIED line; the certificate is the max over all shells 0..22.
        Tv, Tq = float(sys.argv[2]), float(sys.argv[3])
        Re = [100., 100.25, 100.5, 101, 102, 104, 108, 116, 132, 164, 228, 356, 612, 1124, 2148, 4196, 8292, 16484, 32868, 65636, 131172, 262244, 524388, 1e6]
        i0, i1 = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, len(Re) - 1)
        j0, j1 = (int(sys.argv[6]), int(sys.argv[7])) if len(sys.argv) > 7 else (0, 64)      # optional theta sub-range (of 64)
        THI = math.nextafter(math.pi, 4.0)          # > pi (fl(pi) < pi); theta in [0, pi] suffices by x2 -> -x2 symmetry (08 §4)
        for i in range(i0, i1):
            t1 = time.time()
            boxes = [(Re[i], Re[i+1], j*math.pi/64, (j+1)*math.pi/64 if j < 63 else THI) for j in range(j0, j1)]
            worst = [0, 0]; nev = 0; done = 0; bad = 0
            while boxes:
                Ra, Rb, ta, tb = boxes.pop(); qv, qq = box_bound(Ra, Rb, ta, tb); nev += 1
                if qv <= Tv and qq <= Tq:
                    done += 1; worst = [max(worst[0], qv), max(worst[1], qq)]; continue
                if (Rb-Ra) > Rb*(tb-ta) and (Rb-Ra) > 1e-4:
                    Rm = math.sqrt(Ra*Rb) if Rb/Ra > 1.5 else 0.5*(Ra+Rb); boxes += [(Ra, Rm, ta, tb), (Rm, Rb, ta, tb)]
                elif tb-ta > 1e-9:
                    tm = 0.5*(ta+tb); boxes += [(Ra, Rb, ta, tm), (Ra, Rb, tm, tb)]
                else: print("UNRESOLVED", Ra, Rb, ta, tb, qv, qq, flush=True); bad += 1
                if nev % 500 == 0: print("   shell %d: %d evals, stack %d, %ds, last box %s -> %.5f %.5f" % (i, nev, len(boxes), time.time()-t1, (Ra, Rb, ta, tb), qv, qq), flush=True)
            print("shell %2d [%g,%g] theta-blocks %d..%d %s: leaves %d evals %d max Qv %.6f max Qq %.6f  %ds" % (i, Re[i], Re[i+1], j0, j1-1,
                  'CERTIFIED(arb)' if bad == 0 else 'FAILED(%d unresolved)' % bad, done, nev, worst[0], worst[1], time.time()-t1), flush=True)
    print("time %.1fs" % (time.time()-t0))
