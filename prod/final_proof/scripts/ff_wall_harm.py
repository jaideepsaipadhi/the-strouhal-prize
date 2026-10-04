"""Independent arbiter: time-harmonic content of FreeFEM vorticity at the proof's wall rows.
usage (cwd with spec_core): python3 ff_wall_harm.py FFDIR [tag=D] [N=72] [K=8] [Tend=400] [W=30] [dts=0.25]"""
import sys, os, numpy as np
sys.path.insert(0, os.getcwd()); import spec_core
a = sys.argv[1:]; ffd = a[0]; tag = a[1] if len(a) > 1 else "D"; N = int(a[2]) if len(a) > 2 else 72; K = int(a[3]) if len(a) > 3 else 8
Tend = float(a[4]) if len(a) > 4 else 400.0; W = float(a[5]) if len(a) > 5 else 30.0; dts = float(a[6]) if len(a) > 6 else 0.25
S = spec_core.Spec(N, N+1, K); Nx, Np = S.Nx, S.Np
fs = sorted([f for f in os.listdir(ffd) if f.startswith("nodal_%s_" % tag)], key=lambda f: int(f.split("_")[-1].split(".")[0]))
t = np.array([Tend - W + dts*int(f.split("_")[-1].split(".")[0]) for f in fs])
Om = [];  O = np.array([np.loadtxt(os.path.join(ffd, f))[:, 1] for f in fs]).reshape(len(fs), Nx, Np)
kk = np.arange(-K, K+1)
def fit(om):
    E = np.exp(1j*np.outer(t - t[0], kk*om)); C, *_ = np.linalg.lstsq(E, O.reshape(len(t), -1), rcond=None)
    return C, np.linalg.norm(E @ C - O.reshape(len(t), -1))
grid = np.linspace(0.430, 0.442, 121); best = min(grid, key=lambda w: fit(w)[1]); C, _ = fit(best)
C = C.reshape(2*K+1, Nx, Np)
print("FreeFEM run %s, Om_fit=%.5f (St=%.5f). max|om_k| over theta at radial rows:" % (tag, best, best/np.pi))
rows = [i for i in range(Nx) if S.r[i] < 3.0][:12]
print("   r      " + " ".join("   k=%d   " % k for k in range(K+1)))
for i in rows:
    print("  %7.4f " % max(S.r[i], 1.0005) + " ".join("%9.2e" % np.abs(C[K+k, i]).max() for k in range(K+1)))
print("  band max r<1.05 / 1.05-3 / 3-30:")
for k in range(K+1):
    b = [np.abs(C[K+k][m]).max() for m in (S.r < 1.05, (S.r >= 1.05) & (S.r < 3), (S.r >= 3) & (S.r < 30))]
    print("   k=%d  %9.2e %9.2e %9.2e" % (k, *b))
