#!/usr/bin/env python3
"""gsym_oseen_cert.py -- arb certification of the far-zone G_sym / G_full values of 54 (ASSUMED 0.07 / 0.14 for b > 30) for the
steady LINEAR OSEEN far-wake base flow, and the Q of 89 (doc80 layout) recomputed with them.  Side bundle item 3.

WHAT IS CERTIFIED (and what is not)
  * No Re = 65 base flow exists in the sandbox (120 §1): the true orbit U(x,t) cannot be enclosed.  The only base flow the
    ledger defines for r >= 28 is the Oseen far wake with drag F = 1.362 (C_D = 1.36, Re 65, nu = 2/65), ASSUMED in 110/111/114.
    This script uses the EXACT linear 2-D Oseen solution for a point force (not only its Gaussian leading order):
        U = e1 - F [ -grad(log r)/(2 pi) + e1 G - nu grad G ],   G = e^{k x} K0(k r)/(2 pi nu),  k = 1/(2 nu),
    which solves (d_1 - nu Lap) u + grad p = -F delta e1, div u = 0, p = -F x1/(2 pi r^2).
  * G_sym,e := sup_{x in annulus [a_e,b_e]} |sym grad U|_op ,  G_full,e := sup |grad U|_op, enclosed by branch-and-bound
    on (r, theta) boxes (theta in [0, pi]: U is even in y, so |.|_op is even), arb interval evaluation on each box
    (scaled Bessel K_n(kr) e^{kr}, the factor e^{-k r (1 - cos theta)} kept explicitly).  Output: [lower, upper] with
    lower = value at a sample point, upper = max over the remaining boxes (rigorous).
  * NOT covered: (i) the time-periodic part of the true orbit (harmonics U_j, 120: sup|grad U_1| ~ 0.1 at Re 50, located
    r ~ 15-23 -- no data beyond); (ii) the nonlinear near wake; (iii) zones r < 28 (wall layer, near wake): the 54 values
    5.5 / 2.5 / 0.6 stay ASSUMED.  So the result is "certified for the ASSUMED Oseen model", not for x-bar.
Q: formula of p1_doc80.py (89), reading p1_doc80.json (rigorous Lambda_r, lam_q) -- no P1 recomputation.
Usage: python3 gsym_oseen_cert.py [TOL=0.005]   (reads ../../scripts/p1_doc80.json and gal layout; ~minutes on 1 core)
"""
import sys, os, json, heapq, time
from flint import arb, fmpq, ctx
ctx.prec = 128
HERE = os.path.dirname(os.path.abspath(__file__))
SCR = os.environ.get("FP_SCRIPTS", os.path.join(HERE, "..", "..", "scripts"))
TOL = float(sys.argv[1]) if len(sys.argv) > 1 else 0.005
nu = arb(2)/65; k = 1/(2*nu); PI = arb.pi()
F = arb(os.environ.get("OSEEN_F", "1.362"))
c = 1/(2*PI*nu)

def grads(r, th):
    """arb balls (sym op-norm, full op-norm) of grad U on the (r, theta) box."""
    n1, n2 = th.cos(), th.sin()
    kr = k*r
    K0 = kr.bessel_k(0, scaled=True); K1 = kr.bessel_k(1, scaled=True)
    E = (-k*r*(1 - n1)).exp()                      # e^{k x - k r}, x - r = -r(1-cos)
    g, gp = K0, -k*K1                              # (times e^{-kr}, absorbed in E)
    gpp = k*k*(K0 + K1/kr)
    # Hessian of g(r): gpp n n^T + gp/r (I - n n^T)
    nn = [[n1*n1, n1*n2], [n1*n2, n2*n2]]; I2 = [[1, 0], [0, 1]]
    Hg = [[gpp*nn[i][j] + gp/r*(I2[i][j] - nn[i][j]) for j in range(2)] for i in range(2)]
    nv = [n1, n2]; d1 = [1, 0]
    # grad G, Hess G (common factor c*E)
    gG = [c*E*(k*d1[i]*g + gp*nv[i]) for i in range(2)]
    HG = [[c*E*(k*k*d1[i]*d1[j]*g + k*d1[i]*gp*nv[j] + k*d1[j]*gp*nv[i] + Hg[i][j]) for j in range(2)] for i in range(2)]
    Hlog = [[(I2[i][j] - 2*nn[i][j])/(r*r) for j in range(2)] for i in range(2)]
    # A_ij = d_j U_i = -F[ -Hlog_ij/(2pi) + delta_i1 dG_j - nu HG_ij ]
    A = [[-F*(-Hlog[i][j]/(2*PI) + d1[i]*gG[j] - nu*HG[i][j]) for j in range(2)] for i in range(2)]
    a, b, cc, d = A[0][0], A[0][1], A[1][0], A[1][1]
    s12 = (b + cc)/2
    sym = abs(a + d)/2 + (((a - d)/2)**2 + s12**2).sqrt()
    Fr = a*a + b*b + cc*cc + d*d; det = a*d - b*cc
    disc = Fr*Fr - 4*det*det
    if disc.lower() >= 0:
        full = ((Fr + disc.sqrt())/2).sqrt()
    else:
        full = Fr.sqrt() if Fr.lower() >= 0 else arb(0).union(Fr.upper()).sqrt()
    return sym, full

def up(x): return float(arb(x.upper()).mid()) if x.is_finite() else float('inf')

def sup_annulus(a, b, which, tol=TOL, nth0=64, nr0=None):
    """certified sup over r in [a,b], theta in [0,pi] of grads()[which]; returns (lower, upper, nboxes)."""
    a, b = float(a), float(b)
    nr0 = nr0 or max(1, int(round(b - a)))
    best = 0.0; heap = []; nb = 0
    def push(r0, r1, t0, t1):
        nonlocal best, nb
        rb = arb((r0 + r1)/2, (r1 - r0)/2) ; tb = arb((t0 + t1)/2, (t1 - t0)/2)
        v = grads(rb, tb)[which]; U = up(v); nb += 1
        vm = grads(arb((r0 + r1)/2), arb((t0 + t1)/2))[which]; best = max(best, float(vm.lower()))
        heapq.heappush(heap, (-U, r0, r1, t0, t1))
    import math
    for i in range(nr0):
        for j in range(nth0):
            push(a + (b-a)*i/nr0, a + (b-a)*(i+1)/nr0, math.pi*j/nth0, math.pi*(j+1)/nth0 if j < nth0-1 else float(PI.upper()))
    while True:
        U, r0, r1, t0, t1 = heapq.heappop(heap); U = -U
        if U <= best*(1 + tol) or nb > 2_000_000:
            heapq.heappush(heap, (-U, r0, r1, t0, t1)); break
        # bisect the side with the larger effect: compare theta-extent (scaled by k r sin) vs r-extent
        rm, tm = (r0 + r1)/2, (t0 + t1)/2
        if (t1 - t0)*r1*max(abs(math.sin(tm)), (t1 - t0))*float(k.mid()) > (r1 - r0)*(1 - math.cos(min(t1, math.pi)))*float(k.mid()) + (r1 - r0)/r1:
            push(r0, r1, t0, tm); push(r0, r1, tm, t1)
        else:
            push(r0, rm, t0, t1); push(rm, r1, t0, t1)
    return best, -heap[0][0], nb

if __name__ == "__main__":
    t0 = time.time()
    sys.path.insert(0, SCR); sys.path.insert(0, os.path.join(SCR, "gal"))
    out = json.load(open(os.path.join(SCR, "p1_doc80.json")))
    def fq(s): return fmpq(*map(int, s.split('/'))) if '/' in s else fmpq(int(s))
    far = [d for d in out if float(fq(d['b']).p)/float(fq(d['b']).q) > 30]
    print(f"Oseen far-wake model: F={F.str(6)} nu=2/65; elements with b>30 (54 zone value G_sym=0.07, G_full=0.14 ASSUMED)")
    cert = {}
    for d in far:
        a, b = fq(d['a']), fq(d['b']); af, bf = float(a.p)/float(a.q), float(b.p)/float(b.q)
        ls, us, ns = sup_annulus(af, bf, 0); lf, uf, nf = sup_annulus(af, bf, 1)
        cert[d['e']] = (us, uf)
        print(f" e{d['e']:02d} r in [{af:.4f},{bf:.4f}]  G_sym in [{ls:.5f}, {us:.5f}]  G_full in [{lf:.5f}, {uf:.5f}]  "
              f"(G_full/G_sym {uf/ls:.3f}; boxes {ns}+{nf})  {time.time()-t0:.0f}s", flush=True)
    zs = max(v[0] for v in cert.values()); zf = max(v[1] for v in cert.values())
    print(f"ZONE r in [28,100]: G_sym <= {zs:.5f} (54 ASSUMED 0.07: {'OK' if zs <= 0.07 else 'EXCEEDED'}),  "
          f"G_full <= {zf:.5f} (54 ASSUMED 2*0.07=0.14: {'OK' if zf <= 0.14 else 'EXCEEDED'})")
    # ---- Q of 89 with these values (formula of p1_doc80.py) ----
    M = 603; t1 = arb('0.188'); cM = arb(M)/(M-2)
    def Gs54(bf): return 5.5 if bf <= 1.5 else 2.5 if bf <= 4 else 0.6 if bf <= 30 else 0.07
    def Qrun(mode):
        a_s = arb(0); rf = arb(0); binder = None; allok = True
        for d in out:
            a, b = arb(fq(d['a'])), arb(fq(d['b'])); bf = float(b.mid()); h = (b - a)/2
            n_, d_ = map(int, d['lam_q'].split('/')); lr = 1/(h*(arb(n_)/d_).sqrt())
            G = arb(Gs54(bf)); Gf = 2*G
            if bf > 30 and mode == "elem": G, Gf = arb(cert[d['e']][0]), arb(cert[d['e']][1])
            if bf > 30 and mode == "zone": G, Gf = arb(zs), arb(zf)
            tS = max(G/lr**2, cM*G*b*b/arb(M+1)**2); tF = max(Gf/lr**2, cM.sqrt()*Gf*b*b/(arb(M)*(M+1)))
            L = arb('175.3') if bf <= 1.5 else ((arb(Gs54(bf))*3)/(nu*t1)).sqrt()
            angS = arb(M+1)/(cM.sqrt()*b); allok &= bool(lr >= L and angS >= L)
            if bool((tS+tF) > (a_s+rf)): binder = d['e']
            a_s = max(a_s, tS); rf = max(rf, tF)
        Q = (a_s + rf)/nu
        return Q, binder
    for mode, lab in (("54", "54 ASSUMED (reproduces 89)"), ("zone", "certified Oseen zone max on b>30"),
                      ("elem", "certified Oseen per-element on b>30")):
        Q, bi = Qrun(mode)
        print(f"Q [{lab}] = {Q.str(10)}  <=0.188: {bool(Q <= t1)}  margin {float(((t1/Q)-1).mid())*100:.3f}%")
    print(f"time {time.time()-t0:.1f}s")
