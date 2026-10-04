"""FreeFEM snapshots (psi, omega at the proof nodes) -> proof-model seed; reports how well it solves the proof's equations.
Usage (in orbit65v5/):  python3 ff2seed.py FFDIR [tag=D] [N=72] [K=8] [T=300] [W=30] [dts=0.25]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import spec_core, spec_newton as SN
a = sys.argv[1:]; ffd = a[0]; tag = a[1] if len(a) > 1 else "D"; N = int(a[2]) if len(a) > 2 else 72; K = int(a[3]) if len(a) > 3 else 8
Tend = float(a[4]) if len(a) > 4 else 300.0; W = float(a[5]) if len(a) > 5 else 30.0; dts = float(a[6]) if len(a) > 6 else 0.25
RE = 65.0; S = spec_core.Spec(N, N+1, K); S.set_conj(on=False); Nx, Np, NT = S.Nx, S.Np, S.NT
files = sorted([f for f in os.listdir(ffd) if f.startswith("nodal_%s_" % tag)], key=lambda f: int(f.split("_")[-1].split(".")[0]))
n = [int(f.split("_")[-1].split(".")[0]) for f in files]
t = np.array([Tend - W + dts*i for i in n])
Ps = np.empty((len(t), Nx*Np)); Os = np.empty((len(t), Nx*Np))
for j, f in enumerate(files):
    d = np.loadtxt(os.path.join(ffd, f)); Ps[j], Os[j] = d[:, 0], d[:, 1]
print("%d snapshots, t = %.2f .. %.2f" % (len(t), t[0], t[-1]))
# frequency: least-squares harmonic fit residual, minimised over Om (seeded by lift zero crossings)
d = np.loadtxt(os.path.join(ffd, "cdcl_%s.csv" % tag), delimiter=",", skiprows=1); tt, cd, cl = d.T
m = tt > tt[-1] - 100; tt, cd, cl = tt[m], cd[m], cl[m]
i = np.where((cl[:-1] < 0) & (cl[1:] >= 0))[0]; z = tt[i] - cl[i]*(tt[i+1]-tt[i])/(cl[i+1]-cl[i]); P = np.diff(z)
print("lift periods (last 100): n=%d  T=%.5f  spread %.1e  -> St=%.5f" % (len(P), P.mean(), P.max()-P.min(), 2/P.mean()))
kk = np.arange(-K, K+1); Y = np.hstack([Ps, Os])
def fit(Om):
    E = np.exp(1j*np.outer(t - t[0], kk*Om)); C, *_ = np.linalg.lstsq(E, Y, rcond=None)
    return C, np.linalg.norm(E @ C - Y)/np.linalg.norm(Y - Y.mean(0))
lo, hi = 2*np.pi/P.mean()*0.99, 2*np.pi/P.mean()*1.01; g = (np.sqrt(5)-1)/2
for _ in range(40):
    m1, m2 = hi - g*(hi-lo), lo + g*(hi-lo)
    if fit(m1)[1] < fit(m2)[1]: hi = m2
    else: lo = m1
Om = 0.5*(lo+hi); C, rel = fit(Om)
print("harmonic fit: Om=%.6f  St=Om/pi=%.5f  relative fit residual %.1e  (aperiodicity + transients; want < 1e-3)" % (Om, Om/np.pi, rel))
# evaluate on the proof's time nodes tau_j = 2 pi j/NT
tau = 2*np.pi*np.arange(NT)/NT; E = np.exp(1j*np.outer(tau, kk)); V = np.real(E @ C)
psi = V[:, :Nx*Np].reshape(NT, Nx, Np); om = V[:, Nx*Np:].reshape(NT, Nx, Np); psi[:, 0, :] = 0.0
nper = int(np.floor((tt[-1]-tt[0])*Om/(2*np.pi))); mm = tt >= tt[-1] - nper*2*np.pi/Om
D = cd[mm].mean(); print("mean drag Cd (whole periods) = %.5f" % D)
x = SN.S_proj(S, S.pack(psi, om, D, Om, RE))
w1 = np.fft.fft(S.unpack(x)[1], axis=0)[1]/NT; rv = (-np.arange(Np)) % Np; w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
for r_, w_, lab in ((0, 0, "stage 0 (stepper model)"), (1, 0, "exact ring, no wake closure"), (1, 1, "FULL proof model")):
    S.RING_S = r_; S.WAKE_S = w_; S.set_wake(w_ > 0); R = S.resid(x, 'fixRe', 0.0, ph, RE)
    nf = S.nf; b = lambda v: np.abs(v.reshape(NT, Nx, Np))
    G, F = b(R[:nf]), b(R[nf:2*nf])
    print("  %-28s |R|=%.2e   G: wall %.1e int %.1e ring %.1e | F: wall %.1e int %.1e ring %.1e | drag row %.1e"
          % (lab, np.abs(R).max(), G[:, 0].max(), G[:, 1:-1].max(), G[:, -1].max(), F[:, 0].max(), F[:, 1:-1].max(), F[:, -1].max(), abs(R[-3])))
fo = "orbit65v5_ffseed_%s_N%d_K%d.npy" % (tag, N, K); np.save(fo, x); print("saved", fo)
