"""C3: phi-strip truncation estimate under sine wake map th = phi - a(xi) sin phi, a = 1 - delta(xi).
Model wake: om(th) = A(r) exp(-th^2/(2 s^2)), s = c_w sqrt(nu/r) (Oseen wake, c_w = sqrt(2) for exp(-U r th^2/4nu)).
Residual proxy per xi (om-row of r^2-scaled eqn, Theta^3-multiplied dropped: Theta<=2 gives <=8x, reported separately):
  T(xi) = r^2 * sum_{|m|>M} (nu m^2/delta^2 + U m/delta) |c_m| / r^2 ... we report tail sums S0 = sum|c_m|, S2 = sum m^2|c_m|.
Also: indicative decay from FD orbit (a=0.9 const, Nt=32)."""
import numpy as np, sys
nu = 0.04
def coeffs(delta, s, N=4096):
    a = 1 - delta; p = 2*np.pi*np.arange(N)/N
    th = p - a*np.sin(p); th = (th+np.pi) % (2*np.pi) - np.pi
    f = np.exp(-th**2/(2*s**2)) - np.exp(-np.pi**2/(2*s**2))*0
    return np.abs(np.fft.rfft(f))/N
def need(delta, s, tol):
    c = coeffs(delta, s); m = np.arange(len(c))
    S2 = np.cumsum((m**2*c)[::-1])[::-1]  # sum_{m'>=m} m'^2 |c|
    S0 = np.cumsum(c[::-1])[::-1]
    M0 = int(np.argmax(2*S0 < tol)); M2 = int(np.argmax(2*nu*S2 < tol))
    return M0, M2, c
def dprof(xi, d0, lam): return d0*np.exp(-lam*xi)
if __name__ == '__main__':
    R = 100.0
    print("# wake-width check: w solves delta w + w^3/6 = s")
    for (d0, lam) in [(0.25, 0.5), (0.25, 0.4), (0.3, 0.5), (0.25, 0.3), (0.35, 0.45)]:
        rows = []
        for xi in np.linspace(0, np.log(R), 9):
            r = np.exp(xi); s = np.sqrt(2*nu/r); d = dprof(xi, d0, lam)
            M0, M2, c = need(d, s, 1e-7)
            M0b, M2b, _ = need(d, s, 1e-10)
            # tail at Nphi=96 (m>48) and 128 (m>64), relative to unit amplitude, with nu m^2 weight
            m = np.arange(len(c)); t96 = 2*np.sum((1+nu*m**2)[49:]*c[49:]); t128 = 2*np.sum((1+nu*m**2)[65:]*c[65:])
            rows.append((xi, r, d, M2, M2b, t96, t128))
        print(f"delta0={d0} lam={lam}: min delta={rows[-1][2]:.4f}")
        for x in rows: print("  xi=%.2f r=%6.1f d=%.4f  M(1e-7)=%3d M(1e-10)=%3d  tail96=%.1e tail128=%.1e" % x)
    # FD orbit indicative decay
    X = np.load('/root/cyl/prod/orbit_Re50_64x32_R100_K3.npy'); Nr, Nt, K = 64, 32, 3; n = Nr*Nt
    print("# FD orbit (a=0.9 const, Nt=32): |om_k| angular spectrum at selected xi")
    for k in range(K+1):
        om = X[(2*k+1)*n:(2*k+2)*n].reshape(Nr, Nt)
        for i in [0, 21, 42, 63]:
            c = np.abs(np.fft.fft(om[i]))/Nt
            print(f"  k={k} i={i} max|om|={np.abs(om[i]).max():.2e} |c_m| m=0,4,8,12,15:", " ".join("%.1e" % c[j] for j in [0,4,8,12,15]))
