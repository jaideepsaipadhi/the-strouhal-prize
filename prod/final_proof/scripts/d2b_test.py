"""68_D2_BANDED: harmonic-coupling decay, banded / windowed coupled inverses, block-norm majorant for ||J^-1||_X.
usage: SPEC_CORE_DIR=<rdeal-patched core> [R1=0.044] [DEC=0.45] python3 d2b_test.py N K [modes=dec,band,win]
Operator/state/X-proxy identical to d2z_test.py (57).  Dense sandbox.
 dec : block norms ||J_kq||_X (w_k/w_q W-weighted sup->sup), ||J_kk^-1||_X, BJ one-step blocks ||J_kk^-1 J_kq||,
       vs |k-q| and k.
 band: P_b = J with harmonic blocks |k-q| > b zeroed (folded index);  ||I - P_b^-1 J||_X  (idea (a): remote-coupling tail).
 win : windows W_0 = {0..kc} (+border), W_i = next w harmonics.  Certified-shape per-window inverse (float Y_I plus
       certinv residual T_I, delta_I = ||T_I||_X), coupling majorant M_IJ >= ||P_I^-1 J_IJ||_X
       = (||fl(Y_I J_IJ)||_X + g||Y_I||J_IJ|||_X)/(1-delta_I),  p_I >= ||P_I^-1||_X.
       If rho(M) < 1:  ||J^-1||_X <= max_J sum_I [(I-M)^-1]_IJ p_J  (J = P(I-E), E_IJ = -P_I^-1 J_IJ, |E|_blk <= M).
       Compared with the exact dense ||J^-1||_X (57 route r value)."""
import sys, os, time, numpy as np, scipy.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__)); CORE = os.environ['SPEC_CORE_DIR']
sys.path.insert(0, CORE); sys.path.insert(1, HERE)
import spec_core, spec_newton as SN; assert spec_core.Spec.RDEALIAS, 'core not rdeal-patched'
import lowk_lib as L
N, K = int(sys.argv[1]), int(sys.argv[2]); modes = (sys.argv[3] if len(sys.argv) > 3 else 'dec,band,win').split(',')
DEC = float(os.environ.get('DEC', 0.45))
S0 = spec_core.Spec(24, 25, 2); S = spec_core.Spec(N, N+1, K)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
x = spec_core.prolong(S0, np.load(os.environ.get('ORB', '/root/cyl/prod/orbit65_N24_Np25_K2.npy')), S)
R1 = float(os.environ.get('R1', 0))
if R1 > 0:   # synthetic state of 36/48/57, harmonic decay DEC per step
    p_, o_, Dg, Om, Re = S.unpack(x); Hp, Ho = np.fft.fft(p_, axis=0)/S.NT, np.fft.fft(o_, axis=0)/S.NT; kl = list(S.kt)
    mx = lambda h: np.abs(h).max(); w0 = mx(Ho[0]); sh = {1: (Hp[1]/mx(Ho[1]), Ho[1]/mx(Ho[1])), 0: (Hp[2]/mx(Ho[2]), Ho[2]/mx(Ho[2]))}
    for k in range(1, K+1):
        amp = R1*w0*(1 if k == 1 else DEC**(k-2)); fp, fo = sh[k % 2]; e = np.exp(1j*0.7*k)
        for H, f in ((Hp, fp), (Ho, fo)): H[kl.index(k)] = amp*f*e; H[kl.index(-k)] = np.conj(amp*f*e)
    x = S.pack(np.real(np.fft.ifft(Hp*S.NT, axis=0)), np.real(np.fft.ifft(Ho*S.NT, axis=0)), Dg, Om, 65.0)
x = SN.S_proj(S, x); o = S.unpack(x)[1]; Ho = np.fft.fft(o, axis=0)/S.NT; w1 = Ho[1]; rv = (-np.arange(S.Np)) % S.Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
t0 = time.time(); D = L.build(S, x, ph); Jb = L.bordered(D); n = D['n']; Nn = n+3; off, sz = D['off'], D['sz']
print("N%d K%d state=%s  Nn=%d  build %.0fs" % (N, K, 'syn r1=%.3f dec=%.2f' % (R1, DEC) if R1 else 'raw', Nn, time.time()-t0), flush=True)
pc = D['pc']; kof = np.zeros(Nn, int); Wv = np.ones(Nn); M_ = (S.Np-1)//2
for k in range(K+1):
    sg = -(-1)**(k % 2); per = (1 if sg == 1 else 0) + M_; cm = pc.cm[k]
    for part in ((0,) if k == 0 else (0, 1)):
        base = off[k] + part*2*cm
        for f in range(2):
            for i in range(S.Nx):
                sl = slice(base + f*cm + i*per, base + f*cm + (i+1)*per); kof[sl] = k
                r = S.r[i]; js = np.arange(0 if sg == 1 else 1, M_+1); Wv[sl] = np.sqrt((1+r)*(1+r-r*np.cos(S.phi[js])))
wk = np.array([1.0+kk for kk in range(K+1)])
kof[n:] = int(os.environ.get('BORDER_K', 1))            # border (phase/Omega/...) scalars ride with harmonic BORDER_K
blocks = [np.where(kof == k)[0] for k in range(K+1)]
perm = np.concatenate(blocks); assert len(perm) == Nn and len(set(perm)) == Nn
u = 2.0**-53; gam = lambda p: p*u/(1-p*u)
def bn(B, bk, bq, k, q):
    """X-block norm of a (k<-q) block B (rows bk, cols bq, harmonics k, q), exact for sup->sup: w_k/w_q max_i W_i sum_j |B_ij|/W_j."""
    return wk[k]/wk[q]*(np.abs(B) @ (1/Wv[bq]) * Wv[bk]).max()
def Xn_sub(B, ks, qs):
    """X-induced norm (from window qs to window ks) of a submatrix (rows = concat blocks ks, cols = concat blocks qs)."""
    ri = np.concatenate([blocks[k] for k in ks]); ci = np.concatenate([blocks[q] for q in qs])
    Babs = np.abs(B); best = 0.0; cpos = 0
    rsl = {}; p = 0
    for k in ks: rsl[k] = slice(p, p+len(blocks[k])); p += len(blocks[k])
    for q in qs:
        bq = blocks[q]; v = Babs[:, cpos:cpos+len(bq)] @ (1/Wv[bq]); cpos += len(bq); v = v*Wv[ri]
        best = max(best, sum(wk[k]*v[rsl[k]].max() for k in ks)/wk[q])
    return best
t = time.time(); Ji = np.linalg.inv(Jb); ta = time.time()-t
allk = list(range(K+1)); XF = lambda B: Xn_sub(B[np.ix_(perm, perm)], allk, allk); XJi = XF(Ji)
print("  exact ||J^-1||_X = %.4e   (dense inv %.1fs)" % (XJi, ta), flush=True)

if 'dec' in modes:
    Cn = np.array([[bn(Jb[np.ix_(blocks[k], blocks[q])], blocks[k], blocks[q], k, q) for q in allk] for k in allk])
    Ai = []; Eb = np.zeros((K+1, K+1))
    for k in allk:
        bk = blocks[k]; Pk = np.linalg.inv(Jb[np.ix_(bk, bk)]); Ai.append(bn(Pk, bk, bk, k, k))
        for q in allk:
            if q != k: Eb[k, q] = bn(Pk @ Jb[np.ix_(bk, blocks[q])], bk, blocks[q], k, q)
    Ji_b = np.array([[bn(Ji[np.ix_(blocks[k], blocks[q])], blocks[k], blocks[q], k, q) for q in allk] for k in allk])
    np.set_printoptions(precision=2, linewidth=200)
    print("[dec] ||J_kk||_X:", " ".join("%.2e" % Cn[k, k] for k in allk))
    print("[dec] ||J_kk^-1||_X:", " ".join("%.2e" % a for a in Ai))
    for d in range(1, K+1):
        cj = [Cn[k, k+d] for k in range(K+1-d)] + [Cn[k+d, k] for k in range(K+1-d)]
        ej = [Eb[k, k+d] for k in range(K+1-d)] + [Eb[k+d, k] for k in range(K+1-d)]
        ij = [Ji_b[k, k+d] for k in range(K+1-d)] + [Ji_b[k+d, k] for k in range(K+1-d)]
        print("[dec] |k-q|=%d  max||J_kq||=%.2e  max||J_kk^-1 J_kq||=%.2e  max||(J^-1)_kq||=%.2e" % (d, max(cj), max(ej), max(ij)), flush=True)
    print("[dec] BJ one-step blocks ||J_kk^-1 J_kq|| (rows k, cols q):\n", Eb)
    print("[dec] exact inverse blocks ||(J^-1)_kq||:\n", Ji_b)

if 'band' in modes:
    for b in range(0, K+1):
        Pb = Jb.copy()
        for k in allk:
            for q in allk:
                if abs(k-q) > b: Pb[np.ix_(blocks[k], blocks[q])] = 0
        E = np.eye(Nn) - np.linalg.solve(Pb, Jb)
        print("[band] b=%d  ||I - P_b^-1 J||_X = %.3e   ||I - J P_b^-1||_X = %.3e" % (b, XF(E),
              XF(np.eye(Nn) - Jb @ np.linalg.inv(Pb))), flush=True)

def windows(kc, w):
    W = [list(range(0, kc+1))]; k = kc+1
    while k <= K: W.append(list(range(k, min(k+w, K+1)))); k += w
    return W
if 'win' in modes:
    KCS = [int(v) for v in os.environ['WIN_KC'].split(',')] if 'WIN_KC' in os.environ else list(range(K))
    WS = [int(v) for v in os.environ.get('WIN_W', '1,2,3').split(',')]
    specs = sorted(set((kc, w) for kc in KCS for w in WS if kc < K))
    for kc, w in specs:
        t = time.time(); Ws = windows(kc, w); nW = len(Ws)
        if nW == 1: continue
        idx = [np.concatenate([blocks[k] for k in Wd]) for Wd in Ws]
        M = np.zeros((nW, nW)); p = np.zeros(nW); dl = np.zeros(nW); Mf = np.zeros((nW, nW))
        for I, (Wi, ii) in enumerate(zip(Ws, idx)):
            PI = Jb[np.ix_(ii, ii)]; Y = np.linalg.inv(PI)
            T = np.abs(np.eye(len(ii)) - Y @ PI) + 2*gam(len(ii))*(np.abs(Y) @ np.abs(PI))
            up = (1+u)**(2*len(ii)+16)
            dl[I] = Xn_sub(T, Wi, Wi)*up; assert dl[I] < 1, dl[I]
            p[I] = Xn_sub(Y, Wi, Wi)*up/(1-dl[I])
            for Jw, (Wj, jj) in enumerate(zip(Ws, idx)):
                if Jw == I: continue
                B = Jb[np.ix_(ii, jj)]; YB = Y @ B
                M[I, Jw] = (Xn_sub(YB, Wi, Wj) + gam(len(ii))*Xn_sub(np.abs(Y) @ np.abs(B), Wi, Wj))*up/(1-dl[I])
                Mf[I, Jw] = Xn_sub(YB, Wi, Wj)
        rM = np.abs(np.linalg.eigvals(M)).max()
        if rM < 1:
            Nm = np.linalg.inv(np.eye(nW) - M); bnd = (Nm*p[None, :]).sum(0).max()
            s = "BOUND ||J^-1||_X <= %.4e  (ratio to exact %.3f)" % (bnd, bnd/XJi)
        else: s = "no bound (rho(M) >= 1)"
        print("[win] kc=%d w=%d (%d windows)  rho(M)=%.3e  max colsum M=%.2e  max M=%.2e  max delta=%.1e  %s  %.0fs" % (
            kc, w, nW, rM, M.sum(0).max(), M.max(), dl.max(), s, time.time()-t), flush=True)
        print("       high-window row sums of M (sum_J M_IJ, I>=1):", " ".join("%.1e" % v for v in M[1:].sum(1)))
        print("       p_I:", " ".join("%.1e" % v for v in p))
        if nW <= 6: print("       M =", np.array2string(M, precision=2).replace('\n', '\n           '))
print("done %.0fs" % (time.time()-t0))
