"""er_rowA.py -- 126 §4: is the pipeline's r = R closure (gal_bc rows A + B) transparent for exact outgoing Oseen fields?
Row B (omega, exact Jacobi-Anger DtN) is exact to 1e-12..3e-10 on decaying exterior vorticity (gal_bc docstring, measured there).
Row A is the LAPLACE DtN on psi:  R psi_r,m + |m| psi_m = delta_k0 * (drag source).  Exact outgoing Oseen fields whose psi is
NOT harmonic outside R (the vortical wake families W0: psi = theta, W1: psi = d1 theta; theta = e^{Kx}K0(kap r)) leave a
residual.  Output: rel_A = ||R psi_r + |m| psi||_{l2(m)} / (||R psi_r|| + |||m| psi||) per (k, family, R).
Convention here u = perp(psi) (sign/orientation irrelevant for the ratio).  < 10 s."""
import numpy as np
from scipy.special import kve
NU = 2/65; OM = 0.436271; KW = 1/(2*NU)
def theta_trace(lam, R, fam, Nt):
    t = 2*np.pi*np.arange(Nt)/Nt; x, y = R*np.cos(t), R*np.sin(t); kap = np.sqrt(KW**2 + lam/NU + 0j)
    E = np.exp(KW*x - kap*R); k0 = kve(0, kap*R)*E; k1 = kve(1, kap*R)*E
    k0p = -k1*kap                          # d/dr K0(kap r)
    k1p = -(k0 + k1/(kap*R))*kap           # d/dr K1
    # theta and d_r theta ; d_r e^{Kx} = K cos t e^{Kx}
    th = k0; thr = KW*np.cos(t)*k0 + k0p
    if fam == 'W0': return t, th, thr
    # psi = theta_x = K theta - kap (x/r) K1 e^{Kx};  d_r of (x/r) = 0 on rays
    g = -kap*np.cos(t)*k1; gr = -kap*np.cos(t)*(KW*np.cos(t)*k1 + k1p)
    return t, KW*th + g, KW*thr + gr
print("# er_rowA: Laplace-DtN (row A) residual on exact outgoing Oseen wake families; R = closure radius")
for R in (20.0, 50.0, 100.0, 200.0):
    Nt = 2**int(np.ceil(np.log2(40*R)))
    m = np.fft.fftfreq(Nt, 1/Nt)
    line = f"R={R:6.0f} Nt={Nt:6d} |"
    for k in (0, 1, 2, 4, 16):
        lam = 1j*k*OM
        for fam in ('W0', 'W1'):
            t, p, pr = theta_trace(lam, R, fam, Nt)
            P, Pr = np.fft.fft(p), np.fft.fft(pr)
            res = np.linalg.norm(R*Pr + np.abs(m)*P); den = np.linalg.norm(R*Pr) + np.linalg.norm(np.abs(m)*P)
            line += f" k{k}{fam} {res/den:.2f}"
    print(line)
