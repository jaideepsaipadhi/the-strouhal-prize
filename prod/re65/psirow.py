"""Consistency of the psi outer row r d_r psi + Lam psi = 0 on the wake-mapped theta grid, for exact decaying
harmonics psi = r^-m cos/sin(m th) and for a wake-like harmonic field (sum of many modes)."""
import numpy as np, steadyom
for Nt, a in ((48, 0.75), (48, 0.0), (96, 0.75)):
    ann = steadyom.omann.Ann(64, Nt, 103.1, 2/46.367, 0.0, a=a); th = ann.th; R = ann.Rn
    worst = []
    for m in (1, 2, 4, 8, 12, 16, 20):
        for f in (np.cos, np.sin):
            g = f(m*th)                         # psi(R,th) = R^-m g ; r d_r psi = -m R^-m g
            res = -m*g + ann.Lam @ g
            worst.append((m, np.abs(res).max()/max(m, 1)))
    # a concentrated wake-like profile: exp(-th^2/(2 s^2)), s = wake angle
    s = np.sqrt(4*(2/46.367)/R); g = np.exp(-(((th + np.pi) % (2*np.pi)) - np.pi)**2/(2*s*s))
    gh = np.fft.fft(g); mm = np.fft.fftfreq(Nt, 1/Nt)
    print("Nt=%d a=%.2f  rel. psi-row error for pure modes (m: err/m):" % (Nt, a), [(m, "%.1e" % e) for m, e in worst[::2]],
          "  Lam@wake-profile vs |m|-weighted exact (fine grid spectral):", "n/a")
