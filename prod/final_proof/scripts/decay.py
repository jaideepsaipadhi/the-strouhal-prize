"""Spectral decay of an orbit (32_POD_DERISK.md sec 3): sets K (time), Np (angle) and N (radial) for the certified core.
Usage:  python3 decay.py ORBIT.npy N K [Np=N+1]
Prints
  (1) per time-harmonic k: max|om_k|, max|psi_k - (mean-flow part at k=0)|, and max|om_k| by radial band;
  (2) geometric fit a_k ~ C rho^k over k >= 1 (all k, and the last half), consecutive ratios, and the K at which the
      tail sum_{k>K} C rho^k = C rho^{K+1}/(1-rho) drops below 1e-12 and 1e-14 (absolute; om units);
  (3) angular (phi Fourier) decay: max over (k, xi) of |c_m| vs |m|, fit, and the Np = 2M+1 for tail < 1e-12 / 1e-14;
  (4) radial (Chebyshev) decay: max over (k, phi) of |T_n coefficient|, fit, and the N for tail < 1e-12 / 1e-14.
Fits use the amplitudes ABOVE the round-off plateau (a > 1e3 eps max a); the fitted K/Np/N are extrapolations: they are
only as good as the geometric model (check the ratio column is roughly constant)."""
import sys, os, numpy as np
sys.path.insert(0, os.getcwd()); sys.path.insert(1, os.path.dirname(os.path.abspath(__file__)))
for p in ('/workspace/orbit65v5', '/root/cyl/prod'):
    if os.path.exists(os.path.join(p, 'spec_core.py')): sys.path.append(p)
import spec_core

a = sys.argv[1:]; fs = a[0]; N = int(a[1]); K = int(a[2]); Np = int(a[3]) if len(a) > 3 else N+1
S = spec_core.Spec(N, Np, K); x = np.load(fs); assert len(x) == 2*S.nf + 3, "size mismatch"
psi, om, D, Om, Re = S.unpack(x); NT, Nx = S.NT, S.Nx
r = S.r
bands = [("wall r<=1.05", r <= 1.05), ("1.05-3", (r > 1.05) & (r < 3)), ("3-30", (r >= 3) & (r < 30)),
         ("30-99.9", (r >= 30) & (r < 99.9)), ("ring", r >= 99.9)]
Ho = np.fft.fft(om, axis=0)/NT; Hp = np.fft.fft(psi, axis=0)/NT
kl = list(S.kt)
ao = np.array([np.abs(Ho[kl.index(k)]).max() for k in range(K+1)])
ap = np.array([np.abs(Hp[kl.index(k)]).max() for k in range(K+1)])
print("orbit %s  N=%d Np=%d K=%d  St=%.8f drag=%.6f Re=%g" % (fs, N, Np, K, Om/np.pi, D, Re))
print("(1) time harmonics (k = 0 psi includes the uniform stream (r - 1/r) sin th)")
print("   k   max|om_k|   max|psi_k|   ratio_om | om by band: " + " | ".join(b for b, _ in bands))
for k in range(K+1):
    q = kl.index(k); rb = " | ".join("%.2e" % (np.abs(Ho[q][m]).max() if m.any() else 0) for _, m in bands)
    print("  %2d   %.3e   %.3e   %s | %s" % (k, ao[k], ap[k], ("%.3f" % (ao[k]/ao[k-1])) if k else "  -  ", rb))

def fit(idx, amp, lab, tols=(1e-12, 1e-14), unit=lambda M: M, uname="K"):
    idx = np.asarray(idx, float); amp = np.asarray(amp, float)
    ok = amp > 1e3*np.finfo(float).eps*amp.max()
    if ok.sum() < 2: print("   %s: not enough points above the round-off plateau" % lab); return
    out = []
    for nm, sel in (("all", ok), ("last half", ok & (idx >= idx[ok][len(idx[ok])//2]))):
        if sel.sum() < 2: continue
        sl, ic = np.polyfit(idx[sel], np.log(amp[sel]), 1); rho = np.exp(sl); C = np.exp(ic)
        if rho >= 1: out.append("%s: rho=%.3f >= 1 (no decay)" % (nm, rho)); continue
        need = []
        for t in tols:
            M = int(np.ceil(np.log(t*(1 - rho)/C)/np.log(rho) - 1)); need.append("%s(tail<%.0e)=%d" % (uname, t, unit(max(M, 0))))
        out.append("%s [%g..%g]: rho=%.4f (x%.2f per step, %.2f digits/step) C=%.2e -> %s" % (nm, idx[sel][0], idx[sel][-1], rho, 1/rho, -np.log10(rho), C, ", ".join(need)))
    for o in out: print("   %s %s" % (lab, o))
    if ok.sum() >= 1 and not ok.all(): print("   %s: round-off plateau from index %g (amp %.1e)" % (lab, idx[~ok][0], amp[~ok][0]))

print("(2) time-harmonic fit (om, k >= 1); tail is absolute in om units (max|om_0| = %.3e)" % ao[0])
fit(range(1, K+1), ao[1:], "om_k")
fit(range(1, K+1), ap[1:], "psi_k")

# (3) angular decay: phi-Fourier coefficients of every time harmonic of om and psi
Co = np.fft.fft(Ho, axis=2)/Np; Cp = np.fft.fft(Hp, axis=2)/Np
M = (Np-1)//2; kp = np.round(np.fft.fftfreq(Np, 1.0/Np)).astype(int)
am = np.array([np.abs(Co[:, :, np.abs(kp) == mm]).max() for mm in range(M+1)])
amp_ = np.array([np.abs(Cp[:, 1:, np.abs(kp) == mm]).max() for mm in range(M+1)])    # psi: skip the wall row (psi=0)
print("(3) angular (phi) modes, max over (k, xi):  |m|: om / psi")
print("   " + "  ".join("%d:%.1e/%.1e" % (mm, am[mm], amp_[mm]) for mm in range(0, M+1, max(1, M//12))))
fit(range(1, M+1), am[1:], "om phi-mode", unit=lambda Mm: 2*Mm+1, uname="Np")
per_k = [np.abs(Co[kl.index(k)][:, np.abs(kp) >= M-3]).max()/max(np.abs(Co[kl.index(k)]).max(), 1e-300) for k in range(K+1)]
print("   last-4-phi-mode / max, per k: " + " ".join("k%d %.1e" % (k, v) for k, v in enumerate(per_k)))

# (4) radial (Chebyshev) decay
Ro = spec_core.cheb_coeffs(np.real(np.fft.ifft(Ho, axis=0))*NT, 1)
an = np.abs(np.fft.fft(Ro, axis=0)/NT).max((0, 2))
print("(4) radial Chebyshev coefficients of om, max over (k, phi):")
print("   " + "  ".join("%d:%.1e" % (n, an[n]) for n in range(0, N+1, max(1, N//12))))
fit(range(1, N+1), an[1:], "om cheb", uname="N")
