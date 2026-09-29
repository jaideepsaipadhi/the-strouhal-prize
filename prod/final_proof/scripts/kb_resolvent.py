"""96 (band split): per-harmonic resolvent ||L_k^-1|| and one-step band coupling c(k) = sum_d ||L_k^-1 B_{k,k+-d}||
continued to large k.  Float, INDICATIVE, sandbox.
usage:  SPEC_CORE_DIR=<rdeal core> R1=0.044 DEC=0.45 KX=4 python3 kb_resolvent.py N K  [kgrid comma list]
Method.  The harmonic-k diagonal block of the rdeal core depends on k ONLY through s = i k Omega (time derivative
Om*dtau, Oseen ring symbol _ringsym(Re, k*Om), wake kernel _wake_C: s = 1j*k*Om/Uc -- checked in the source), and
the coupling blocks B_{k,k+-d} depend on U_d only (no Omega), provided the fold term U_{k+q} vanishes.
So with the state's Omega replaced by Omega*k_eff/k0, the built block J_{k0,k0} IS L_{k_eff} (in the Fix(S) sector
of parity k0; both parities are measured).  The state is 68's synthetic state with |j| > KX zeroed; k0 = K/2, K/2+1
(fold-free: 2k0 - KX > KX, k0 +- KX in [2, K]).
The consistency check "kb check": at scale 1 the block equals the directly built J_{k,k} of a K'=k build (done by
comparing k0 at scale k/k0 with the block k of the scale-1 build, for k <= K)."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
KX = int(os.environ.get('KX', 4))
base = open(os.path.join(HERE, 'd2b_test.py')).read().split("t = time.time(); Ji = np.linalg.inv(Jb)")[0]
old = "amp = R1*w0*(1 if k == 1 else DEC**(k-2));"; assert old in base
base = base.replace(old, "amp = (0.0 if k > %d else R1*w0*(1 if k == 1 else DEC**(k-2)));" % KX)
anchor = "x = SN.S_proj(S, x); "; assert anchor in base
base = base.replace(anchor, anchor + "_pp = S.unpack(x); x = S.pack(_pp[0], _pp[1], _pp[2], _pp[3]*OMSC, _pp[4]); ")
_argv = list(sys.argv)
N_, K_ = int(_argv[1]), int(_argv[2])
kgrid = [int(v) for v in _argv[3].split(',')] if len(_argv) > 3 else [6, 7, 8, 12, 16, 24, 32, 48, 64, 96, 128, 200, 290, 400]
def build(omsc):
    g = {'__file__': os.path.join(HERE, 'd2b_test.py'), 'OMSC': omsc, '__name__': 'kb'}
    sys.argv = [_argv[0], str(N_), str(K_), 'none']
    exec(base, g); return g
k0 = {0: K_//2 - (K_//2) % 2, 1: K_//2 - (K_//2) % 2 + 1}
for p in (0, 1): assert k0[p]-KX >= 2 and k0[p]+KX <= K_ and 2*k0[p]-KX > KX, (k0, KX, K_)
g1 = build(1.0)
Om0 = float(g1['S'].unpack(g1['x'])[3]); print("KX=%d k0=%s Omega=%.6f" % (KX, k0, Om0), flush=True)
def parts(g, k):
    Jb, bl, Wv = g['Jb'], g['blocks'], g['Wv']
    blk = lambda a, b: Jb[np.ix_(bl[a], bl[b])]
    return blk, bl, Wv
# check: scaled block == directly built block (k <= K)
for k in (k0[0]+2, k0[1]+2):
    if k > K_: continue
    par = k % 2; gs = build(k/k0[par]); b1, _, _ = parts(g1, k); bs, _, _ = parts(gs, k0[par])
    A, Bm = b1(k, k), bs(k0[par], k0[par])
    print("check k=%d via k0=%d x %.3f: rel diff %.2e" % (k, k0[par], k/k0[par], np.abs(A-Bm).max()/np.abs(A).max()), flush=True)
def Xn(B, Wr, Wc, k, q): return (1.0+k)/(1.0+q)*(np.abs(B) @ (1/Wc) * Wr).max()
blk1, bl1, Wv1 = parts(g1, 0)
Bc = {p: {d: (blk1(k0[p], k0[p]-d), blk1(k0[p], k0[p]+d), Wv1[bl1[k0[p]-d]], Wv1[bl1[k0[p]+d]]) for d in range(1, KX+1)} for p in (0, 1)}
DEC = g1['DEC']
print("\n   k  par ||L^-1||_2  ||L^-1||_X  ||B||_2 sum  c_l2(k)   c_X(k)   [c_X per d=1..KX]  (+X tail d>KX)")
rows = []
for k in kgrid:
    par = k % 2; gs = build(k/k0[par]); b, bl, Wv = parts(gs, 0); L = b(k0[par], k0[par]); Wk = Wv[bl[k0[par]]]
    Li = np.linalg.inv(L); nl2 = 1/np.linalg.svd(L, compute_uv=False)[-1]; nX = Xn(Li, Wk, Wk, k, k)
    cl2 = cX = bs = 0.0; per = []
    for d in range(1, KX+1):
        Bd, Bu, Wd, Wu = Bc[par][d]; t = 0.0
        for Bb, Wc_, q in ((Bd, Wd, k-d), (Bu, Wu, k+d)):
            M = Li @ Bb; cl2 += np.linalg.norm(M, 2); bs += np.linalg.norm(Bb, 2); v = Xn(M, Wk, Wc_, k, q); cX += v; t += v
        per.append(t)
    tail = per[-1]*DEC/(1-DEC); rows.append((k, nl2, nX, cl2, cX+tail))
    print("%4d  %d  %.3e  %.3e  %.2e  %.3e  %.3e  %s  (+%.1e)" % (k, par, nl2, nX, bs, cl2, cX+tail,
          " ".join("%.1e" % p_ for p_ in per), tail), flush=True)
for qb in (0.5, 0.25):
    for nm, i in (("l2", 3), ("X", 4)):
        ok = [r[0] for j, r in enumerate(rows) if all(rr[i] <= qb for rr in rows[j:])]
        print("onset K_low(q_b=%.2f, %s) = %s" % (qb, nm, ok[0] if ok else ">%d" % kgrid[-1]))
