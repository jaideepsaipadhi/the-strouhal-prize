"""Where do the spatial spectral tails live?  usage: python3 where_tail.py ORBIT.npy [N=72] [K=8]"""
import sys, os, numpy as np
sys.path.insert(0, os.getcwd()); import spec_core
fs = sys.argv[1]; N = int(sys.argv[2]) if len(sys.argv) > 2 else 72; K = int(sys.argv[3]) if len(sys.argv) > 3 else 8
S = spec_core.Spec(N, N+1, K); x = np.load(fs); p, o, D, Om, Re = S.unpack(x)
O = np.fft.fft(o, axis=0)/S.NT                       # (NT, Nx, Np) time harmonics
r = S.r; bands = [("r<1.05", r < 1.05), ("1.05-3", (r >= 1.05) & (r < 3)), ("3-10", (r >= 3) & (r < 10)), ("10-30", (r >= 10) & (r < 30)), ("30-100", r >= 30)]
M = (S.Np - 1)//2
print("(A) angular-mode tail: max|om_k,m| over the last 8 modes / max over all modes, per k and radial band")
print("   k  " + " ".join("%9s" % b for b, _ in bands))
for k in range(K+1):
    F = np.abs(np.fft.fft(O[k], axis=1))/S.Np                  # (Nx, Np) phi modes
    row = []
    for _, m in bands:
        A = F[m]; mx = A.max() + 1e-300
        tail = np.maximum(A[:, M-7:M+1].max(), A[:, -M:-M+8].max())
        row.append("%9.1e" % (tail/mx))
    print("  %2d  " % k + " ".join(row))
print("(B) where in phi is the angular tail? (k=2, 30<r<100): top-8 |om| grid points by phi (radians of the PHYSICAL theta)")
k = 2; m = r >= 30; G = np.abs(O[k][m]); th = S.theta[m] if S.theta.ndim == 2 else np.broadcast_to(S.theta, G.shape)
hi = np.fft.ifft(np.where(np.abs(np.fft.fftfreq(S.Np, 1/S.Np)) > M-8, np.fft.fft(O[k][m], axis=1), 0), axis=1)
idx = np.argsort(np.abs(hi).ravel())[-8:]
print("   high-mode part lives at theta =", " ".join("%.3f" % float(np.asarray(th).ravel()[i]) for i in idx), " | r =", " ".join("%.1f" % float(np.broadcast_to(r[m][:, None], G.shape).ravel()[i]) for i in idx))
print("(C) radial Chebyshev tail per k (last 8 coeffs / max), max over phi")
for k in range(K+1):
    f = O[k]                                                   # values at CGL nodes xi_i, i=0..N
    c = np.fft.fft(np.concatenate([f, f[-2:0:-1]], axis=0), axis=0)[:N+1].real  # DCT-I via FFT (up to scaling)
    c = np.abs(np.fft.fft(np.concatenate([f, f[-2:0:-1]], axis=0), axis=0)[:N+1])
    print("   k=%d  %.1e" % (k, c[-8:].max()/(c.max()+1e-300)))
