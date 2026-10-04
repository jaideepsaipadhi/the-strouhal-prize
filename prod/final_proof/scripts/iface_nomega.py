"""10_IFACE_NOMEGA computations (float, INDICATIVE). Re=65. (B) Omega-derivatives of the ring rows; (A) aliasing."""
import sys, numpy as np, time
sys.path.insert(0, '/root/cyl/prod')
import spec_core as sc
Re = 65.0; nu = 2/Re; R = 100.0
Oms = np.linspace(np.pi*0.144, np.pi*0.166, 9)

def sym(S, k, Om):
    q2, ts, rs, cc = S.symbol(Re, 1j*k*Om); z = S._zlast
    return q2, ts, rs, cc, z

def partB(Np=49):
    S = sc.Spec(8, Np, 0)
    print("== (B) Np=%d aL=%.5f ==" % (Np, S.aL))
    print(" k | sup|dq2| sup|d2q2| | sup|rs dq2| sup|rs d2q2| | sup|rs dts| | ||rs dRm|| ||rs d2Rm|| | ||dRm||raw | dlog rs | ||dCm|| ||d2Cm|| ||Cm||")
    out = []
    for k in [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30]:
        worst = np.zeros(12)
        for Om in Oms:
            h = 1e-4
            vals = [sym(S, k, Om + s*h) for s in (-1, 0, 1)]
            q2m, q20, q2p = [v[0] for v in vals]; tsm, ts0, tsp = [v[1] for v in vals]
            rs0 = vals[1][2]
            Rms = [S.ring_m(v[3], v[4]) for v in vals]
            dq2 = (q2p - q2m)/(2*h); d2q2 = (q2p - 2*q20 + q2m)/h**2
            dts = (tsp - tsm)/(2*h)
            dRm = (Rms[2] - Rms[0])/(2*h); d2Rm = (Rms[2] - 2*Rms[1] + Rms[0])/h**2
            n = lambda M: np.abs(M).sum(1).max()
            drs = np.abs((vals[2][2] - vals[0][2])/(2*h)/rs0).max()
            if k <= 30 and hasattr(S, 'set_wake'):
                S.set_wake(True)
                C = [S.wake_Cm(k, Om + s*1e-3) for s in (-1, 0, 1)]
                dC = (C[2]-C[0])/2e-3; d2C = (C[2]-2*C[1]+C[0])/1e-6
                wc = (n(dC), n(d2C), n(C[1]))
            row = [np.abs(dq2).max(), np.abs(d2q2).max(), np.abs(rs0*dq2).max(), np.abs(rs0*d2q2).max(),
                   np.abs(rs0*dts).max(), n(rs0[:, None]*dRm), n(rs0[:, None]*d2Rm), n(dRm), drs, *wc]
            worst = np.maximum(worst, row)
        out.append((k, worst))
        print("%2d | %.3e %.3e | %.3e %.3e | %.3e | %.3e %.3e | %.3e | %.3e | %.3e %.3e %.3e" % (k, *worst), flush=True)
    return out

def closed_form():
    print("== closed form z(Om)=R lam sqrt(1+i eps), eps=4 nu k Om ==")
    for k in [1, 5, 10, 20, 30]:
        for Om in (Oms[0], Oms[-1]):
            e = 4*nu*k*Om
            print(" k=%2d Om=%.4f eps=%.3f |dz|=%.3e |d2z|=%.3e |d3z|=%.3e" % (k, Om, e, k*R/(1+e*e)**.25,
                  2*nu*k*k*R/(1+e*e)**.75, 12*nu**2*k**3*R/(1+e*e)**1.25))

def partA(Np=49, M=None, seed=0):
    """aliasing: (a) collocation D_theta^2 vs exact; (b) DFT of nodal row vs true phi-Fourier coefficients."""
    S = sc.Spec(8, Np, 0); a = S.aL; rng = np.random.default_rng(seed)
    Mx = (Np-1)//2
    Nf = 4096; pf = 2*np.pi*np.arange(Nf)/Nf; Thf = 1 - a*np.cos(pf); thf = pf - a*np.sin(pf)
    print("== (A) Np=%d aL=%.5f Th in [%.4f, %.4f] ==" % (Np, a, 1-a, 1+a))
    for M in [2, 4, 8, 12, Mx]:
        ms = np.arange(-M, M+1); c = (rng.standard_normal(2*M+1) + 1j*rng.standard_normal(2*M+1))*np.exp(-0.0*np.abs(ms))
        c = 0.5*(c + np.conj(c[::-1]))            # real field
        f = lambda p, d=0: np.real(((1j*ms)**d*c)[None, :]*np.exp(1j*np.outer(p, ms))).sum(1)
        # exact D_theta^2 f = Th^-1 d_phi(Th^-1 f_phi) = f''/Th^2 - a sin(phi) f'/Th^3
        def D2ex(p):
            T = 1 - a*np.cos(p); return f(p, 2)/T**2 - a*np.sin(p)*f(p, 1)/T**3
        fn = f(S.phi); e_col = S.D2thL @ fn - D2ex(S.phi)
        # row coefficient check with a smooth multiplier (the k=1 q2 at Om=0.48) : g = q2(theta) f + tsin D_theta f
        q2, ts, rs, cc = S.symbol(Re, 1j*0.48)
        # q2, ts as functions of theta on fine grid (symbol formula is explicit in theta)
        Sf = type('X', (), {})()
        lam = 1/(2*nu); mu = sc.omann.mu_of(lam, 1j*0.48); z = mu*R; t = lam/mu; j2 = 1 - 1/z
        q2f = z*(t*np.cos(thf) - 1) - 0.5 + j2/(8*z) + j2*(z*t*t*np.sin(thf)**2/2 + (t/2)*np.cos(thf))
        tsf = j2*t*np.sin(thf); rsf = 1/(1 - q2f)
        gf = rsf*(q2f*f(pf) + tsf*f(pf, 1)/Thf)
        coef_true = np.fft.fft(gf)/Nf
        gn = rs*(q2*fn + ts*(S.DthL @ fn)); coef_col = np.fft.fft(gn)/Np
        kp = S.kp; err = np.abs(coef_col - coef_true[kp % Nf]).max(); scale = np.abs(coef_true).max()
        tail = np.abs(coef_true[np.abs(np.fft.fftfreq(Nf, 1/Nf)) > Mx]).sum()
        print(" M=%2d |D2 colloc - exact|_inf=%.2e (rel %.2e) | row coeff alias err %.2e (rel %.2e), true tail sum_{|m|>%d}=%.2e"
              % (M, np.abs(e_col).max(), np.abs(e_col).max()/np.abs(D2ex(S.phi)).max(), err, err/scale, Mx, tail))

if __name__ == '__main__':
    t0 = time.time(); closed_form()
    pass
    partB(49); print("time %.1fs" % (time.time()-t0))
