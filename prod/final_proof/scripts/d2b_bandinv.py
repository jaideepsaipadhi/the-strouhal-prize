"""68 idea (a'): banded approximate inverse.  A := Yhat_B with harmonic blocks |k-q| > B set to zero.
  ideal : Yhat_B = J^-1 truncated to |k-q| <= B                        (decay of the exact inverse)
  local : row block k of Yhat taken from the EXACT inverse of the window J[Wk,Wk], Wk = {q: |q-k| <= Bw} (Bw >= B),
          then truncated to |k-q| <= B.  Only windows of 2Bw+1 harmonics are ever factored -> cost linear in K.
Z0 = ||I - Yhat J||_X (float; the certinv rounding term is O(gamma cond) ~ 1e-5 here, see 57 route r) and
||J^-1||_X <= ||Yhat||_X/(1 - Z0) when Z0 < 1.
usage: SPEC_CORE_DIR=.. R1=0.044 python3 d2b_bandinv.py N K B1,B2,.. [extra window Bw-B list, default 0,2,4]"""
import sys, os, numpy as np, time
_a = sys.argv; sys.argv = _a[:3] + ['none']
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'd2b_test.py')).read().split("if 'dec' in modes:")[0])
Bs = [int(v) for v in _a[3].split(',')]; ext = [int(v) for v in (_a[4] if len(_a) > 4 else '0,2,4').split(',')]
Jp = Jb[np.ix_(perm, perm)]; Jip = Ji[np.ix_(perm, perm)]
pos = {}; p = 0
for k in allk: pos[k] = slice(p, p+len(blocks[k])); p += len(blocks[k])
I = np.eye(Nn)
def trunc(Y, B):
    Z = Y.copy()
    for k in allk:
        for q in allk:
            if abs(k-q) > B: Z[pos[k], pos[q]] = 0
    return Z
for B in Bs:
    Yb = trunc(Jip, B); z = Xn_sub(I - Yb @ Jp, allk, allk)
    s = "[ideal] B=%2d  Z0=||I-Y_B J||_X=%.3e" % (B, z)
    if z < 1: s += "   ||J^-1||_X <= %.4e (exact %.4e, ratio %.4f)" % (Xn_sub(Yb, allk, allk)/(1-z), XJi, Xn_sub(Yb, allk, allk)/(1-z)/XJi)
    print(s, flush=True)
    for e in [e for e in ext if e >= 0]:
        Bw = B + e; t = time.time(); Y = np.zeros_like(Jp); fl = 0
        for k in allk:
            Wk = [q for q in allk if abs(q-k) <= Bw]; ii = np.concatenate([np.arange(Nn)[pos[q]] for q in Wk])
            Yw = np.linalg.inv(Jp[np.ix_(ii, ii)]); fl += len(ii)**3
            rk = np.arange(Nn)[pos[k]]; loc = np.searchsorted(ii, rk)
            for q in Wk:
                if abs(q-k) <= B:
                    cq = np.arange(Nn)[pos[q]]; Y[np.ix_(rk, cq)] = Yw[np.ix_(loc, np.searchsorted(ii, cq))]
        z = Xn_sub(I - Y @ Jp, allk, allk)
        s = "   [local] B=%2d Bw=%2d  Z0=%.3e" % (B, Bw, z)
        if z < 1: s += "  ||J^-1||_X <= %.4e (ratio %.4f)" % (Xn_sub(Y, allk, allk)/(1-z), Xn_sub(Y, allk, allk)/(1-z)/XJi)
        print(s + "  (window flops %.1e vs full %.1e)  %.0fs" % (fl, float(Nn)**3, time.time()-t), flush=True)
