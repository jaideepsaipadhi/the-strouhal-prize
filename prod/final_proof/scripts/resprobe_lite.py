"""resprobe-style check (02 v13): residual of an orbit re-evaluated on refined grids, plus wall |om_k|.
usage (cwd holds the spec_core to test, e.g. /workspace/rdeal with rdeal_patch applied):
    python3 -u resprobe_lite.py ORBIT.npy N K [N2,Np2,K2 ...]
  default probes: (N,N+1,K) native, (4N/3,N+1,K) radial, (N,4N/3+1,K) angular, (N,N+1,2K) time.
Prints, per time harmonic k, max|G_k| on the WALL row (dropped Poisson; the v13 criterion: k=3 wall value <~1e-2),
max|G_k|, max|F_k| over interior rows, and at the native grid the wall |om_k| (compare FreeFEM: 0.330/1.2e-2/5.9e-4/2e-5).
Uses resid(parts=True): raw PDE rows before boundary/ring rows are substituted. FLOAT, INDICATIVE. ~1-3 min at N96/K8."""
import sys, os, time, numpy as np
sys.path.insert(0, os.getcwd()); import spec_core
a = sys.argv[1:]; fs, N, K = a[0], int(a[1]), int(a[2]); RE = 65.0
S0 = spec_core.Spec(N, N+1, K); x0 = np.load(fs); assert len(x0) == 2*S0.nf + 3, "size mismatch"
print("spec_core:", spec_core.__file__, " RDEALIAS patched:", 'RDEALIAS' in open(spec_core.__file__).read())
p, o, D, Om, Re = S0.unpack(x0)
print("orbit %s N=%d K=%d  St=%.8f  drag=%.6f  Re=%g" % (fs, N, K, Om/np.pi, D, Re))
oh = np.fft.fft(o, axis=0)/S0.NT
print("wall |om_k| (max over phi, r=1):", " ".join("k%d %.3e" % (k, np.abs(oh[q, 0]).max()) for q, k in enumerate(S0.kt) if 0 <= k <= K))
probes = [tuple(int(v) for v in s.split(',')) for s in a[3:]] or \
         [(N, N+1, K), ((4*N)//3, N+1, K), (N, (4*N)//3+1, K), (N, N+1, 2*K)]
for (N2, Np2, K2) in probes:
    t = time.time(); S = spec_core.Spec(N2, Np2, K2)
    for Sx in (S0, S): Sx.set_conj(on=False); Sx.RING_S = 1.0; Sx.WAKE_S = 1.0; Sx.set_wake(True)
    x = spec_core.prolong(S0, x0, S)
    G, F = S.resid(x, 'fixRe', 0.0, None, RE, parts=True)
    Gh = np.fft.fft(G, axis=0)/S.NT; Fh = np.fft.fft(F, axis=0)/S.NT
    print("probe N=%d Np=%d K=%d (%.0fs):  k: wallG | intG | intF" % (N2, Np2, K2, time.time()-t))
    for q, k in enumerate(S.kt):
        if 0 <= k <= K2:
            print("   k=%2d  %.2e | %.2e | %.2e" % (k, np.abs(Gh[q, 0]).max(), np.abs(Gh[q, 1:-1]).max(), np.abs(Fh[q, 1:-1]).max()))
