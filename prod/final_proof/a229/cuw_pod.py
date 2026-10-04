# 229 POD driver: certified sup_{1<=|x|<=R} [ W(x) I(x) + wall(x) ] by branch and bound over polar x-boxes (theta in [0,π]),
# each box bounded by cuw_arb.Utaylor (rigorous: arb, closed-form kernel cells, Taylor in x with kernel-derivative bounds).
# Usage (pod):  OMP_NUM_THREADS=1 python cuw_pod.py T NPROC [r_lo r_hi th_lo th_hi]   e.g.  python cuw_pod.py 63 126
#        smoke: python cuw_pod.py --smoke [NPROC]     (tiny grid + arb point value at (200,0); < 2 min)
# v62 (referee 229, ledger v53) fixes:
#  (1) STRIP SEPARATION: r < R_W boxes carry no wall term; they are reported separately (max_strip_wp, and the
#      IND strip total max_strip_wp + W^max*A_IND). max_total_outer covers r >= R_W only (incl. wall) and is the certified C.
#  (2) NaN GUARD: a non-finite U/wall/total/estimate aborts (FAIL nan) instead of looping on bisection.
#  (3) OUTWARD MARGIN: every float taken from an arb upper bound is rounded up one ulp and totals get +1e-12 (MARGIN)
#      before the comparison with T; C is reported as the max of these padded totals.
#  (4) CACHE/OOM: Pool(maxtasksperchild) + per-worker cache cap on KC/KD; partial JSON written on any FAIL/abort.
import sys, os, time, json, math, signal
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
SMOKE = len(sys.argv) > 1 and sys.argv[1] == '--smoke'
if SMOKE:
    T = 63.0; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    REG = None
else:
    T = float(sys.argv[1]); NP = int(sys.argv[2])
    REG = list(map(float, sys.argv[3:7])) if len(sys.argv) >= 7 else None
sys.argv = [sys.argv[0], str(T), os.environ.get('CUW_R', '300')]   # v97: R = R0 = 300 (was hard-coded 200)
import cuw_arb as C
from flint import arb
from multiprocessing import Pool
R_W = 1.01
MARGIN = 1e-12
A_IND = 2.72            # 220 §2 wall constant in the strip (IND) -- strip total is NOT certified
CACHE_MAX = int(os.environ.get('CUW_CACHE_MAX', '400000'))   # entries per cache per worker
MAXTASK = int(os.environ.get('CUW_MAXTASK', '50'))

def fup(x):
    """float upper bound of an arb (or float that is already an upper bound): round outward by one ulp"""
    v = float(x.upper()) if isinstance(x, arb) else float(x)
    return math.nextafter(v, math.inf)

def fin(*xs): return all(math.isfinite(v) for v in xs)

def work(args):
    r0, r1, t0, t1, lev0, Fb = args
    if len(C.KC) > CACHE_MAX: C.KC.clear()
    if len(C.KD) > CACHE_MAX: C.KD.clear()
    wall = 0.0
    if r0 >= R_W:
        wall = fup((C.Wpolar_sup(r1, t1)*arb(2).sqrt()*arb(Fb)/(arb(r0)*(arb(r0)**2-1).sqrt())).upper())
    lev = lev0
    while True:
        U, e, d = C.Utaylor(r0, r1, t0, t1, lev)
        Uf = fup(U)
        tot = Uf + wall + MARGIN
        if not fin(Uf, wall, tot, e, d['WcFc']):
            return ('nan', (r0, r1, t0, t1, lev, Uf, wall, tot, e))
        if tot <= T: return ('ok', (r0, r1, t0, t1, lev, Uf, wall, tot, e))
        taylor = Uf - d['WcFc']
        # escalate the cell budget when the point part's overestimate (which splitting cannot shrink) uses > 1/3 of the room,
        # else split. (v62: the old test WcFc + 0.3*taylor > T-0.5 never escalated once taylor shrank -> endless splitting
        # near the peak.) Heuristic only: affects run time, never validity.
        ploss = d['WcFc'] - (e - d['N'])
        if lev < len(C.LEV3)-1 and (ploss > (T - e - wall)/3 or d['WcFc'] + wall + 0.3*taylor > T - 0.5) and e + wall < T - 0.3:
            lev += 1; continue
        return ('split', (r0, r1, t0, t1, lev, d['d1']*d['G1']*14, d['d2']*d['G2']*14, tot, e))

class Fail(Exception): pass

def children(b):
    r0, r1, t0, t1, lev, l1, l2, tot, e = b
    if e > T: raise Fail('estimate above T at box %s (est %.3f)' % ((r0, r1, t0, t1), e))
    if (r1-r0) < 1e-4 and r1*(t1-t0) < 1e-5: raise Fail('box too small %s U=%.3f' % ((r0, r1, t0, t1), tot))
    # v99: split the PHYSICALLY longer side (the remainder-based rule kept halving theta while r-width stayed 4-8 -> no progress)
    if (r1-r0) >= r1*(t1-t0) and (r1-r0) > 1e-4:
        m = 0.5*(r0+r1); return [(r0, m, t0, t1, lev), (m, r1, t0, t1, lev)]
    m = 0.5*(t0+t1); return [(r0, r1, t0, m, lev), (r0, r1, m, t1, lev)]

SMOKE_BOXES = [(199.5, 200.0, 0.0, 2.5e-4, 0),                 # peak patch (outer, wall ~1e-3)
               (1.0, 1.01, 0.0, math.pi/4, 0),                  # strip box (no wall; separated)
               (1.01, 1.02, 3*math.pi/4, math.pi, 0)]            # worst wall box (referee: ~57)
def initial():
    if SMOKE: return list(SMOKE_BOXES)
    redges = [1, 1.01, 1.02, 1.05, 1.1, 1.2, 1.5, 2, 3, 5, 8, 12, 20, 30, 45, 60, 80, 100, 120, 140, 160, 175, 185, 192, 197, 200]
    RR = float(C.R)                                   # v99: cover the WHOLE domain 1 <= r <= R (was hard-capped at 200)
    if RR > 200: redges += [e for e in (215, 230, 245, 260, 272, 282, 290, 295, 298) if e < RR] + [RR]
    redges = [e for e in redges if e <= RR] + ([RR] if redges[-1] < RR else [])
    boxes = []
    for i in range(len(redges)-1):
        r0, r1 = redges[i], redges[i+1]
        nt = min(128, max(4, int(math.ceil(math.pi*r1/max(r1-r0, 0.5)))))
        for j in range(nt):
            t0, t1 = math.pi*j/nt, math.pi*(j+1)/nt
            if REG and (r1 <= REG[0] or r0 >= REG[1] or t1 <= REG[2] or t0 >= REG[3]): continue
            if REG: r0c, r1c, t0c, t1c = max(r0, REG[0]), min(r1, REG[1]), max(t0, REG[2]), min(t1, REG[3])
            else: r0c, r1c, t0c, t1c = r0, r1, t0, t1
            boxes.append((r0c, r1c, t0c, t1c, 0))
    return boxes

def summary(status, done, front, Fb, t00, msg=None):
    outer = [d for d in done if d[0] >= R_W]; strip = [d for d in done if d[0] < R_W]
    strip_ind = [d[5] + fup(C.Wpolar_sup(d[1], d[3])*arb(A_IND)) + MARGIN for d in strip]
    return dict(status=status, msg=msg, T=T, F=Fb, R_W=R_W, region=REG, margin=MARGIN, nbox=len(done), frontier_left=len(front),
                max_total_outer=max((d[7] for d in outer), default=None),      # CERTIFIED C (r >= R_W, incl. wall, +margin)
                max_wp_outer=max((d[5] for d in outer), default=None),
                max_strip_wp=max((d[5] for d in strip), default=None),        # whole-plane part in r < R_W (arb)
                strip_total_IND=max(strip_ind, default=None), A_IND=A_IND,   # + W^max*A (A IND) -- NOT certified
                t=time.time()-t00, boxes=done, frontier=front)

def smoke_point():
    """arb point certificate at (200,0) at the doc's 150k-cell level; doc 229 §2: 61.495 (est 60.872)"""
    t = time.time(); X1, X2 = arb(200), arb(0)
    I, e, n = C.Iw(X1, X2, 0.0, 400.0 + 1e-6, 2e-3, 150000)
    Wv = C.Wpolar_sup(200.0, 0.0); U = fup(Wv*I)
    ok = fin(U, e) and 61.40 <= U <= 61.60 and U >= float(Wv.mid())*e
    print('SMOKE point (200,0): W*I upper %.4f  est %.4f  cells %d  %.1fs  [doc 61.495 / 60.872] -> %s'
          % (U, float(Wv.mid())*e, n, time.time()-t, 'PASS' if ok else 'FAIL'), flush=True)
    return ok

if __name__ == '__main__':
    t00 = time.time()
    fn = 'cuw_pod_T%g%s.json' % (T, '_smoke' if SMOKE else ('' if not REG else '_reg'))
    pt_ok = smoke_point() if SMOKE else True
    Fb, tf = C.wallF(nb=32, lev=1); Fb = fup(Fb)
    if not fin(Fb): raise SystemExit('FAIL nan in F bound')
    print('F bound %.6f (%.1fs)' % (Fb, tf), flush=True)
    front = initial(); done = []; rnd = 0; status = 'OK'; msg = None
    try:
        with Pool(NP, maxtasksperchild=MAXTASK) as pool:
            while front:
                rnd += 1
                res = pool.map(work, [b + (Fb,) for b in front], chunksize=1)
                new = []
                for st, b in res:
                    if st == 'ok': done.append(b)
                    elif st == 'nan': raise Fail('nan at box %s (U %r wall %r est %r)' % (b[:4], b[5], b[6], b[8]))
                    else: new += children(b)
                front = new
                mx = max((d[7] for d in done), default=0)
                print('round %d: accepted %d, frontier %d, max accepted total %.4f, %.0fs' % (rnd, len(done), len(front), mx, time.time()-t00), flush=True)
    except Fail as ex:
        status, msg = 'FAIL', str(ex)
    except BaseException as ex:
        status, msg = 'ABORT', repr(ex)
    out = summary(status, done, front, Fb, t00, msg)
    json.dump(out, open(fn + ('' if status == 'OK' else '.partial'), 'w'))
    print('DONE' if status == 'OK' else status, {k: v for k, v in out.items() if k not in ('boxes', 'frontier')}, flush=True)
    if SMOKE:
        ok = pt_ok and status == 'OK' and out['max_total_outer'] is not None and out['max_total_outer'] <= T
        print('SMOKE', 'PASS' if ok else 'FAIL', flush=True)
        sys.exit(0 if ok else 1)
    if status != 'OK': sys.exit(1)
