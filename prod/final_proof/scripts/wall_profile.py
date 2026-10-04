"""Near-wall radial profile of om_k at the theta of max |om_k| near the wall; detects grid-scale (sawtooth) content.
usage: python3 wall_profile.py ORBIT.npy N K k [ORBIT2.npy N2]   (cwd holds spec_core)"""
import sys, os, numpy as np
sys.path.insert(0, os.getcwd()); import spec_core
def load(fs, N, K):
    S = spec_core.Spec(N, N+1, K); x = np.load(fs); o = S.unpack(x)[1]; return S, np.fft.fft(o, axis=0)/S.NT
a = sys.argv[1:]; f1, N1, K, k = a[0], int(a[1]), int(a[2]), int(a[3])
S1, O1 = load(f1, N1, K)
m = S1.r < 3.0; j = np.unravel_index(np.argmax(np.abs(O1[k][m])), O1[k][m].shape)[1]
print("k=%d, phi-index %d (theta=%.3f at wall)" % (k, j, float(np.atleast_2d(S1.theta)[0, j])))
print("  N=%d: r, |om_k|, Re om_k   (sawtooth = sign flips between neighbours)" % N1)
rows = np.where(m)[0]
v = O1[k][rows, j]
for i, rr, vv in zip(rows, S1.r[rows], v): print("   %3d %8.4f %10.3e %+10.3e" % (i, rr, abs(vv), vv.real))
d = np.diff(np.sign(np.diff(v.real))); print("  curvature sign flips in r<3: %d of %d points" % (np.count_nonzero(d), len(v)))
if len(a) > 5:
    S2, O2 = load(a[4], int(a[5]), K)
    x = spec_core.prolong  # compare on N1 grid by exact restriction of the second orbit
    xr = spec_core.prolong(S2, np.load(a[4]), S1); O2r = np.fft.fft(S1.unpack(xr)[1], axis=0)/S1.NT
    w = O2r[k][rows, j]
    print("  second orbit restricted to N=%d grid, same points: r, om_k(1), om_k(2)" % N1)
    for rr, p, q in zip(S1.r[rows], v, w): print("   %8.4f %+10.3e %+10.3e" % (rr, p.real, q.real))
