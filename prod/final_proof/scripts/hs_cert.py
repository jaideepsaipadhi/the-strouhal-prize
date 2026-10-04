"""120: CERTIFIED harmonic sups from a Galerkin xbar (python-flint arb). For each j=1..J:
   sup_x |U_j|  and  sup_x ||grad U_j||_op  over D = {1<=r<=R2} (Hermitian norms, complex harmonic),
then C~ = 2 sum_j sup|U_j|, G~ = 2 sum_j sup||grad U_j|| (factor 2: U_{-j} = conj U_j).
INPUT (adapter, edit load_xbar if the Galerkin format differs): npz with
   psi_hat : complex array [J+1, M, 2L+1]  streamfunction PERTURBATION coeffs,  psi_j = sum_{m,l} c_{jml} T_m(s) e^{i l th},
             l = -L..L,  s in [-1,1],  xi = log r = LX*(s+1)/2,  LX = log(R2)   (straight theta, no phi-map)
   LX      : float.   (Float coeffs are taken as EXACT dyadic data; the certificate is for this xbar.)
Method: interval (arb ball) evaluation of U_j, grad U_j on a uniform box grid in (s,th) with adaptive bisection of the
boxes whose upper bound exceeds (current best lower bound)*(1+tol). Enclosure is rigorous: every box value is a ball
containing the range (Clenshaw on ball s, exp(i l th) on ball th). Derivatives: exact chebder recurrence in arb.
grad in polar: u_r = psi_th/r, u_t = -psi_xi/r;  d_r = (1/r) d_xi.  op norm via s_max^2 = (F+sqrt(F^2-4|det|^2))/2.
usage (pod):  python3 hs_cert.py xbar_galerkin.npz --J 3 --tol 0.02 --boxes 256x256 --prec 106 > hs_cert.log
"""
import sys, argparse, numpy as np
from flint import arb, acb, ctx
ap = argparse.ArgumentParser(); ap.add_argument('f'); ap.add_argument('--J', type=int, default=3)
ap.add_argument('--tol', type=float, default=0.02); ap.add_argument('--boxes', default='128x128'); ap.add_argument('--prec', type=int, default=106)
ap.add_argument('--maxsplit', type=int, default=200000)
def load_xbar(f):
    z = np.load(f); return z['psi_hat'], float(z['LX'])
def chebder_arb(c):                    # c: list (over m) of acb ; returns coeffs of d/ds
    n = len(c); d = [acb(0)]*max(n-1, 1)
    for k in range(n-1, 0, -1):
        d[k-1] = 2*k*c[k] + (d[k+1] if k+1 < n-1 else 0)
    if n > 1: d[0] = d[0]/2
    return d
def clen(c, s):                        # Clenshaw, s arb ball
    b1 = b2 = acb(0)
    for ck in reversed(c[1:]): b1, b2 = 2*s*b1 - b2 + ck, b1
    return s*b1 - b2 + c[0]
def main():
    a = ap.parse_args(); ctx.prec = a.prec
    P, LX = load_xbar(a.f); J = min(a.J, P.shape[0]-1); M, NL = P.shape[1], P.shape[2]; L = (NL-1)//2
    ls = list(range(-L, L+1)); k = arb(2)/arb(LX)             # d/dxi = (2/LX) d/ds
    ns, nt = map(int, a.boxes.split('x')); out = {}
    for j in range(1, J+1):
        # per-l Chebyshev series of psi, psi_xi, psi_xixi (in s)
        C0 = [[acb(complex(P[j, m, i])) for m in range(M)] for i in range(NL)]
        C1 = [[k*x for x in chebder_arb(c)] for c in C0]; C2 = [[k*x for x in chebder_arb(c)] for c in C1]
        def ev(sb, tb):
            r = (arb(LX)*(sb+1)/2).exp(); E = [acb(0, l*tb).exp() for l in ls]
            p = [clen(C0[i], sb) for i in range(NL)]; px = [clen(C1[i], sb) for i in range(NL)]; pxx = [clen(C2[i], sb) for i in range(NL)]
            S = lambda v, w=0: sum((v[i]*E[i]*(acb(0, ls[i])**w) for i in range(NL)), acb(0))
            pt, ptt, pxv, pxt, pxxv = S(p, 1), S(p, 2), S(px), S(px, 1), S(pxx)
            ur, ut = pt/r, -pxv/r
            # derivatives: d_xi ur = (pxt - pt)/r ; d_th ur = ptt/r ; d_xi ut = -(pxx - px)/r ; d_th ut = -pxt/r
            A11 = (pxt - pt)/r/r; A12 = ptt/r/r - ut/r; A21 = -(pxxv - pxv)/r/r; A22 = -pxt/r/r + ur/r
            U = (abs(ur)**2 + abs(ut)**2).sqrt()
            F = abs(A11)**2 + abs(A12)**2 + abs(A21)**2 + abs(A22)**2; det = abs(A11*A22 - A12*A21)
            disc = F*F - 4*det*det                                   # >= 0 mathematically
            dU = max(float(disc.upper()), 0.0); dL = max(float(disc.lower()), 0.0)
            Gu = arb((float(F.upper()) + arb(dU).sqrt())/2).sqrt()   # arb ops on exact floats -> rigorous ball
            Gl = arb((float(F.lower()) + arb(dL).sqrt())/2).sqrt()
            G = (Gl, Gu)
            return U, G
        def box(s0, s1, t0, t1): return arb((s0+s1)/2, (s1-s0)/2), arb((t0+t1)/2, (t1-t0)/2)
        res = {}
        for q in (0, 1):
            Q = []; lo = 0.0
            for i in range(ns):
                for jj in range(nt):
                    s0, s1 = -1+2*i/ns, -1+2*(i+1)/ns; t0, t1 = 2*np.pi*jj/nt, 2*np.pi*(jj+1)/nt
                    v = ev(*box(s0, s1, t0, t1))[q]; v = v[1] if q else v; Q.append((float(v.upper()), s0, s1, t0, t1))
                    w = ev(arb((s0+s1)/2), arb((t0+t1)/2))[q]; lo = max(lo, float((w[0] if q else w).lower()))
            nsp = 0
            while True:
                Q.sort(reverse=True); up = Q[0][0]
                if up <= lo*(1+a.tol) or nsp > a.maxsplit: break
                _, s0, s1, t0, t1 = Q.pop(0); sm, tm = (s0+s1)/2, (t0+t1)/2; nsp += 1
                for bb in ((s0, sm, t0, tm), (sm, s1, t0, tm), (s0, sm, tm, t1), (sm, s1, tm, t1)):
                    v = ev(*box(*bb))[q]; Q.append((float((v[1] if q else v).upper()),) + bb)
                    w = ev(arb((bb[0]+bb[1])/2), arb((bb[2]+bb[3])/2))[q]; lo = max(lo, float((w[0] if q else w).lower()))
            res[q] = (lo, up, nsp)
        out[j] = res
        print('j=%d  sup|U_j| in [%.6e, %.6e] (splits %d)   sup||gradU_j|| in [%.6e, %.6e] (splits %d)' % (
            j, res[0][0], res[0][1], res[0][2], res[1][0], res[1][1], res[1][2]), flush=True)
    Cu = 2*sum(out[j][0][1] for j in out); Gu = 2*sum(out[j][1][1] for j in out)
    print('CERTIFIED (upper, float-rounded up by arb.upper): C~ <= %.6e  G~ <= %.6e  [harmonics |j|<=%d only;' % (Cu, Gu, J))
    print('  add the |j|>J tail bound from the Galerkin coefficient l1 norm if xbar has more harmonics]')
if __name__ == '__main__': main()
