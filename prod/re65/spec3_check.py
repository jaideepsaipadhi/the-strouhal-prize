"""spec3_: (1) MMS of the independent boundary pieces; (2) cross-check vs spec_core.Spec.resid (public interface)."""
import numpy as np, sys, time
import spec3_boundary as B, spec2_residual as S2

def fourier_ops(fvals):
    """exact-ish f_phi and |m|_phi f from dense uniform samples (for non-band-limited MMS functions)."""
    n = fvals.shape[-1]; m = np.fft.fftfreq(n, 1/n); F = np.fft.fft(fvals)
    return np.fft.ifft(1j*m*F), np.fft.ifft(np.abs(m)*F)

def mms_lam():
    print("== MMS Lam (phi-space Hilbert kernel): Lam cos(n th) = n cos(n th)")
    for a in [0.75, 0.9, 0.975]:
        for Np in [65, 257]:
            for n in [1, 3, 7]:
                Nd = 1 << 16; pd = 2*np.pi*np.arange(Nd)/Nd
                fd = np.cos(n*(pd - a*np.sin(pd)))
                fp, Hf = fourier_ops(fd)
                def fun(ph):
                    idx = np.rint(ph/(2*np.pi)*Nd).astype(int) % Nd   # ph on a sub-grid of Nd? use interp via FFT
                    return fp[idx], Hf[idx]
                ref = 16
                # require ref*Np | Nd not needed: evaluate by trig interpolation instead
                def fun(ph, fp=fp, Hf=Hf):
                    Fp = np.fft.fft(fp)/Nd; FH = np.fft.fft(Hf)/Nd; m = np.fft.fftfreq(Nd, 1/Nd)
                    keep = np.abs(m) < 600; E = np.exp(1j*np.outer(ph, m[keep]))
                    return E @ Fp[keep], E @ FH[keep]
                pe = 2*np.pi*np.arange(Np)/Np
                L = B.lam_phi(fun, a, None, Np, ref)
                ex = n*np.cos(n*(pe - a*np.sin(pe)))
                print("  a=%.3f Np=%3d n=%d  max err %.2e" % (a, Np, n, np.abs(L - ex).max()))

def mms_oseen():
    """Oseen far-field MMS: om = e^{x/2nu} K_m(mu r) e^{im th}; row residual relative to |z om| should be O(z^-2)."""
    from scipy.special import kve
    print("== MMS outer Oseen om row (exact Oseen modes, analytic xi-derivative)")
    Re = 50.0; nu = 2/Re; lam = 1/(2*nu); Om = 0.8
    for Rn in [25.0, 50.0, 100.0, 200.0]:
        for k in [0, 1, 3]:
            mu = np.sqrt(lam**2 + 2*lam*1j*k*Om + 0j); th = np.linspace(-np.pi, np.pi, 721)
            worst = 0
            for m in [0, 1, 2, 4]:
                def om(r, th):  # scaled: e^{x/2nu - mu r} K_m e^{mu r}
                    return np.exp(lam*r*np.cos(th) - mu*r)*kve(m, mu*r)*np.exp(1j*m*th)
                r = Rn; w = om(r, th); E0 = w/kve(m, mu*r)
                dK = -(kve(abs(m-1), mu*r) + kve(m+1, mu*r))/2 + kve(m, mu*r)   # d/dz of e^{z}K_m... scaled: (K_m' e^z) = e^z K_m' ; kve' = kve + e^z K_m'
                # kve(z) = e^z K_m(z): e^z K_m'(z) = -(kve_{m-1}+kve_{m+1})/2
                Kp = -(kve(abs(m-1), mu*r) + kve(m+1, mu*r))/2
                wx = r*(lam*np.cos(th)*w + mu*Kp*E0)                          # r d_r
                g = -lam*r*np.sin(th) + 1j*m
                wt = g*w; wtt = (g*g - lam*r*np.cos(th))*w
                q2, ts, rs, cc = B.symbol(Re, Rn, 1j*k*Om, th)
                row = wx - q2*w - ts*wt - cc*wtt
                scale = np.abs(q2*w) + np.abs(wx)
                sel = np.abs(w) > 1e-8*np.abs(w).max()
                worst = max(worst, (np.abs(row)[sel]/scale[sel]).max())
            print("  Rn=%5.0f k=%d  max rel row residual over m<=4: %.2e   |z|=%.0f" % (Rn, k, worst, abs(mu*Rn)))

def rnd(rng, K, Nx, M, dec):
    k = np.arange(-K, K+1)[:, None, None]; j = np.arange(Nx)[None, :, None]; m = np.arange(-M, M+1)[None, None, :]
    C = (rng.standard_normal((2*K+1, Nx, 2*M+1)) + 1j*rng.standard_normal((2*K+1, Nx, 2*M+1)))*dec**(abs(k)+j+abs(m))
    return 0.5*(C + np.conj(C[::-1, :, ::-1]))

def vals(C, sp, t, Om):
    nk, Nx, nm = C.shape; K = (nk-1)//2; M = (nm-1)//2
    X0 = S2._cheb_mats(sp.xi, sp.L, Nx)[0]
    E = np.exp(1j*np.outer(sp.phi, np.arange(-M, M+1))); T = np.exp(1j*Om*np.outer(t, np.arange(-K, K+1)))
    return np.einsum('kjm,aj,bm,ck->cab', C, X0, E, T).real

def cross(N, Np, K, Kin, M, seed=3, dec=0.6, D=0.37):
    import spec_core as SC
    sp = SC.Spec(N, Np, K); rng = np.random.default_rng(seed)
    Om, Re = 0.8, 50.0; t = np.arange(sp.NT)*2*np.pi/sp.NT/Om
    Cp = rnd(rng, Kin, N+1, M, dec); Co = rnd(rng, Kin, N+1, M, dec)
    psi, om = vals(Cp, sp, t, Om), vals(Co, sp, t, Om)
    # amplitude reference: random phiref
    phiref = (rng.standard_normal(sp.Nx*sp.Np) + 1j*rng.standard_normal(sp.Nx*sp.Np))/sp.Nx/sp.Np
    x = sp.pack(psi, om, D, Om, Re)
    t0 = time.time(); r = sp.resid(x, mode='eps', eps=0.0, phiref=phiref); tr = time.time()-t0
    nf = sp.nf; G = r[:nf].reshape(sp.NT, sp.Nx, sp.Np); F = r[nf:2*nf].reshape(sp.NT, sp.Nx, sp.Np)
    ss = sp.ssrc(Re)
    b = B.rows(Cp, Co, D, Om, Re, sp.L, sp.Rn, sp.phi, t, ssrc=ss)
    bt = B.rows(Cp, Co, D, Om, Re, sp.L, sp.Rn, sp.phi, t, ssrc=ss, exact_lam=False, Nf_theta=4096)
    e = lambda A, Bv: np.abs(A - np.real(Bv)).max()
    print("N=%d Np=%d K=%d (inputs |k|<=%d, |m|<=%d)  resid %.2fs" % (N, Np, K, Kin, M, tr))
    print("  wall G (psi=0)       |row|=%.2e diff=%.2e" % (np.abs(b['Gw']).max(), e(G[:, 0, :], b['Gw'])))
    print("  wall F (psi_xi=0)    |row|=%.2e diff=%.2e" % (np.abs(b['Fw']).max(), e(F[:, 0, :], b['Fw'])))
    print("  outer G (DtN psi)    |row|=%.2e diff=%.2e (exact-Lam) | diff=%.2e (theta-FFT Lam, Nf=4096)"
          % (np.abs(b['Go']).max(), e(G[:, -1, :], b['Go']), e(G[:, -1, :], bt['Go'])))
    print("     Lam sin th check: max|Spec.Lam sin thL - sin thL| = %.2e" % np.abs(sp.Lam @ np.sin(sp.thL) - np.sin(sp.thL)).max())
    print("  outer F (Oseen om)   |row|=%.2e diff=%.2e" % (np.abs(b['Fo']).max(), e(F[:, -1, :], b['Fo'])))
    print("  drag row             ref=%.6e diff=%.2e" % (b['rd'].real, abs(r[2*nf] - b['rd'].real)))
    # amplitude: exact om_hat_1 on (xi,phi) grid
    X0 = S2._cheb_mats(sp.xi, sp.L, sp.Nx)[0]; Mm = (Co.shape[2]-1)//2
    w1 = np.einsum('jm,aj,bm->ab', Co[Kin+1], X0, np.exp(1j*np.outer(sp.phi, np.arange(-Mm, Mm+1)))).ravel() if Kin >= 1 else 0*phiref
    amp = np.vdot(phiref, w1)
    print("  amplitude rows       diff re=%.2e im=%.2e" % (abs(r[2*nf+1]-amp.real), abs(r[2*nf+2]-amp.imag)))
    return sp, Cp, Co, t, Om, Re, G, F

def time_path(N, Np, K, M, seed=5, dec=0.7):
    """full-K inputs: spec's dealiased interior F vs exact F truncated to |k|<=K (Galerkin) and vs aliased."""
    import spec_core as SC
    sp = SC.Spec(N, Np, K); rng = np.random.default_rng(seed)
    Om, Re = 0.8, 50.0; t = np.arange(sp.NT)*2*np.pi/sp.NT/Om
    Cp = rnd(rng, K, N+1, M, dec); Co = rnd(rng, K, N+1, M, dec)
    psi, om = vals(Cp, sp, t, Om), vals(Co, sp, t, Om)
    G, F = sp.resid(sp.pack(psi, om, 0.0, Om, Re), parts=True)
    nt = 4*K+3; tf = np.arange(nt)*2*np.pi/nt/Om
    _, Ff = S2.evaluate(Cp, Co, Om, Re, sp.L, sp.xi, sp.phi, tf)       # (Nx, Np, nt)
    Fh = np.fft.fft(Ff, axis=2)/nt; kf = np.round(np.fft.fftfreq(nt, 1/nt)).astype(int)
    keep = np.abs(kf) <= K
    Ftr = np.einsum('abk,ck->cab', Fh[:, :, keep], np.exp(1j*Om*np.outer(t, kf[keep]))).real
    _, Fal = S2.evaluate(Cp, Co, Om, Re, sp.L, sp.xi, sp.phi, t); Fal = np.transpose(Fal.real, (2, 0, 1))
    inner = slice(1, -1)
    dtr = np.abs(F - Ftr)[:, inner]; dal = np.abs(F - Fal)[:, inner]
    trunc = np.abs(Ftr - Fal)[:, inner].max()
    print("time path N=%d Np=%d K=%d full-K inputs |m|<=%d: |F|=%.2e  |spec-Galerkin|=%.2e  |spec-aliased|=%.2e  (aliasing size %.2e)"
          % (N, Np, K, M, np.abs(Ftr).max(), dtr.max(), dal.max(), trunc))
    d = dtr.max(axis=(0, 2)); print("   per-xi max |spec-Galerkin| (wall..outer, every 8th):", " ".join("%.1e" % v for v in d[::8]))

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "lam"): mms_lam()
    if what in ("all", "oseen"): mms_oseen()
    if what in ("all", "cross"):
        cross(32, 257, 4, 2, 6)
        cross(32, 257, 4, 4, 6)
    if what in ("all", "time"):
        time_path(32, 257, 4, 6)
        time_path(32, 129, 4, 6)
