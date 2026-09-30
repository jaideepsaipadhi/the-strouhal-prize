# 229 POD driver: certified sup_{1<=|x|<=R} [ W(x) I(x) + wall(x) ] by branch and bound over polar x-boxes (theta in [0,π]),
# each box bounded by cuw_arb.Utaylor (rigorous: arb, closed-form kernel cells, Taylor in x with kernel-derivative bounds).
# Usage (pod):  OMP_NUM_THREADS=1 python cuw_pod.py T NPROC [r_lo r_hi th_lo th_hi]   e.g.  python cuw_pod.py 63 126
import sys, os, time, json, math
sys.argv = [sys.argv[0]] + sys.argv[1:]
T = float(sys.argv[1]); NP = int(sys.argv[2])
REG = list(map(float, sys.argv[3:7])) if len(sys.argv) >= 7 else None
sys.argv = [sys.argv[0], str(T), '200']
import cuw_arb as C
from flint import arb
from multiprocessing import Pool
R_W = 1.01
FB = None

def work(args):
    r0, r1, t0, t1, lev0, Fb = args
    wall = 0.0
    if r0 >= R_W:
        wall = float((C.Wpolar_sup(r1, t1)*arb(2).sqrt()*arb(Fb)/(arb(r0)*(arb(r0)**2-1).sqrt())).upper())
    lev = lev0; out = None
    while True:
        U, e, d = C.Utaylor(r0, r1, t0, t1, lev)
        tot = float(U) + wall
        if tot <= T: return ('ok', (r0, r1, t0, t1, lev, float(U), wall, tot, e))
        taylor = float(U) - d['WcFc'] - 0.0
        # escalate the cell budget if the point part is what fails, else split
        if lev < len(C.LEV3)-1 and d['WcFc'] + wall + 0.3*(taylor) > T - 0.5 and e + wall < T - 0.3:
            lev += 1; continue
        return ('split', (r0, r1, t0, t1, lev, d['d1']*(d['G1']*14) , d['d2']*d['G2']*14, tot, e))

def children(b):
    r0, r1, t0, t1, lev, l1, l2, tot, e = b
    if e > T: raise SystemExit('FAIL: estimate above T at box %s (est %.3f)' % ((r0, r1, t0, t1), e))
    if (r1-r0) < 1e-4 and r1*(t1-t0) < 1e-5: raise SystemExit('FAIL: box too small %s U=%.3f' % ((r0, r1, t0, t1), tot))
    if l1 >= l2 and (r1-r0) > 1e-4:
        m = 0.5*(r0+r1); return [(r0, m, t0, t1, lev), (m, r1, t0, t1, lev)]
    m = 0.5*(t0+t1); return [(r0, r1, t0, m, lev), (r0, r1, m, t1, lev)]

def initial():
    redges = [1, 1.01, 1.02, 1.05, 1.1, 1.2, 1.5, 2, 3, 5, 8, 12, 20, 30, 45, 60, 80, 100, 120, 140, 160, 175, 185, 192, 197, 200]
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

if __name__ == '__main__':
    t00 = time.time()
    Fb, tf = C.wallF(nb=32, lev=1); Fb = float(Fb)
    print('F bound %.6f (%.1fs)' % (Fb, tf), flush=True)
    front = initial(); done = []; rnd = 0
    with Pool(NP) as pool:
        while front:
            rnd += 1
            res = pool.map(work, [b + (Fb,) for b in front], chunksize=1)
            front = []
            for st, b in res:
                if st == 'ok': done.append(b)
                else: front += children(b)
            mx = max((d[7] for d in done), default=0)
            print('round %d: accepted %d, frontier %d, max accepted total %.4f, %.0fs' % (rnd, len(done), len(front), mx, time.time()-t00), flush=True)
    strip = [d for d in done if d[0] < R_W]
    out = dict(T=T, F=Fb, R_W=R_W, region=REG, nbox=len(done), max_total=max(d[7] for d in done),
               max_wp=max(d[5] for d in done), max_strip_wp=max((d[5] for d in strip), default=None), t=time.time()-t00, boxes=done)
    fn = 'cuw_pod_T%g%s.json' % (T, '' if not REG else '_reg')
    json.dump(out, open(fn, 'w'))
    print('DONE', {k: v for k, v in out.items() if k != 'boxes'}, flush=True)
