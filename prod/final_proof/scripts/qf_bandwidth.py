"""80 part (1): QF leakage eta = sup_t dist(e^{-ikS} t, W_test)/||t||, t in the physical core test
space, W_test the w-frame polish test space with margin (dp, dM) over the physical core.
 A) radial, 1-D, theta=0 (worst: |dS/dr| largest), exact SVD with the rational test factors
    t = Delta_m phi (phi degree <= p), W = {Delta_m phi~ : deg <= p+dp}, L^2(r dr).
 B) 2-D l1 tail of the Chebyshev(s) x Fourier(theta) coefficients of e^{ikS(r cos th)} on each
    element (multiplication-operator bound: |T_n e^{ij th}| <= 1): tau_r(dp) + tau_th(dM).
True erf-ramp S (35 §1.1). Float, INDICATIVE."""
import numpy as np, sys, time
from numpy.polynomial import legendre as L, chebyshev as C
from qf_common import *
t0 = time.time()
xq, wq = L.leggauss(400)

def radial_eta(a, b, k, p, dp, m):
    h = (b-a)/2; c = (a+b)/2; r = c + h*xq; sw = np.sqrt(wq*r*h)
    def tests(q):
        V = []
        for n in range(q+1):
            e = np.eye(n+1)[n]
            f0 = L.legval(xq, e); f1 = L.legval(xq, L.legder(e))/h; f2 = L.legval(xq, L.legder(e, 2))/h**2
            V.append((f2 + f1/r - m*m*f0/r**2)*sw)
        A = np.array(V).T
        U, s, _ = np.linalg.svd(A, full_matrices=False)
        return U[:, s > 1e-13*s[0]]
    QT = tests(p); QW = tests(p+dp)
    E = np.exp(-1j*k*S_of_x1(r))[:, None]*QT
    R = E - QW @ (QW.T @ E)
    return np.linalg.svd(R, compute_uv=False)[0]

def l1_tails(a, b, k, nr=256, nth=8192):
    s = np.cos(np.pi*(np.arange(nr)+0.5)/nr); h = (b-a)/2; c = (a+b)/2
    th = 2*np.pi*np.arange(nth)/nth
    F = np.exp(1j*k*S_of_x1((c+h*s)[:, None]*np.cos(th)[None, :]))
    Fh = np.fft.fft(F, axis=1)/nth                         # Fourier in theta
    # Chebyshev in s via DCT-II at Chebyshev-Gauss nodes
    from scipy.fft import dct
    A = (dct(Fh.real, type=2, axis=0) + 1j*dct(Fh.imag, type=2, axis=0))/nr
    A[0] /= 2
    absA = np.abs(A)
    jj = np.fft.fftfreq(nth, 1/nth).astype(int)
    colsum = absA.sum(axis=0); rowsum = absA.sum(axis=1)
    tau_r = np.cumsum(rowsum[::-1])[::-1]                  # tau_r[n] = sum_{n'>=n}
    order = np.argsort(np.abs(jj)); aj = np.abs(jj)[order]; cs = colsum[order]
    tail_th = {}
    return tau_r, aj, cs

def first(tau_vec, tgt):
    idx = np.nonzero(tau_vec <= tgt)[0]
    return int(idx[0]) if len(idx) else None

if __name__ == "__main__":
    els = list(zip(EDGES[:-1], EDGES[1:])); Ms = ring_M(EDGES, TARGET)
    ks = [1, 4, 8, 16, 25, 50]
    TG = [("7.6e-3", 7.6e-3), ("5.9e-6", 5.9e-6), ("2^-50", 2.0**-50)]
    print("# A) radial eta (1-D SVD, theta=0, m=0 and m=M_e), physical p = 71's p_e (69->64 here)")
    print("# element     k : eta(dp=0)  eta(dp=4)  eta(dp=8)  eta(dp=16)  eta(dp=32)   [m=0]  ; eta(dp=0) at m=M_e")
    for (a, b), p, Me in zip(els, P_71, Ms):
        pp = min(p, 64)
        for k in [1, 8, 25, 50]:
            row = [radial_eta(a, b, k, pp, dp, 0) for dp in (0, 4, 8, 16, 32)]
            rM = radial_eta(a, b, k, pp, 0, Me)
            print("[%5.1f,%5.1f] %2d : " % (a, b, k) + "  ".join("%.2e" % x for x in row) + "   ; %.2e" % rM)
        sys.stdout.flush()
    print("\n# B) 2-D l1 tail of e^{ikS}: minimal radial margin dp and angular margin dM for tau <= target")
    print("#    (each margin with the other direction taken full; total eta <= tau_r(dp)+tau_th(dM))")
    print("# element     k | " + " | ".join("dp,dM @%s" % n for n, _ in TG) + " | tau_r(0) tau_th(0)")
    for (a, b) in els:
        for k in ks:
            tau_r, aj, cs = l1_tails(a, b, k)
            # tau_th(dM) = sum over |j| > dM
            uj = np.unique(aj); tot = cs.sum()
            cum = np.array([cs[aj <= u].sum() for u in uj]); tau_th = tot - cum
            out = []
            for n, tg in TG:
                dp = first(np.append(tau_r[1:], 0.0), tg/2)
                i = np.nonzero(tau_th <= tg/2)[0]; dM = int(uj[i[0]]) if len(i) else None
                out.append("%4s,%5s" % (dp, dM))
            print("[%5.1f,%5.1f] %2d | " % (a, b, k) + " | ".join(out) + " | %.2e %.2e" % (tau_r[1], tau_th[0]))
        sys.stdout.flush()
    print("# time %.1f s" % (time.time()-t0))
