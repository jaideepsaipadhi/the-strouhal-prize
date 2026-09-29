# 66_OUTER_EDGE §3: weak (L^2 / L^3 / H^1-dual) transmission constants for the tail on A=[98,99] and the collar [98,100].
# FLOAT, k = 0 true Oseen kernel (same formulas as extbd_float.kern). INDICATIVE; the arb path is 08's branch-and-bound
# with the same majorants (Phi_0, Phi_N) squared, see 66 §3.5.
#   Lf  = sup_x W(x) || |E|_F(x-.) ||_{L2(A)}                    (f-slot, per unit ||f||_{L2(A)})
#   Lh  = sup_x W(x) || Phi_N(x-.) ||_{L2(A)}                     (h-slot)
#   Lc  = sup_x W(x) || |E|_F(x-.) ||_{L2(C_rho)}, rho=98,99       (circle terms of Delta chi)
#   Lp  = sup_x W(x) sup_q |int_A E(x-y) e_r q| / ||grad q||_{L2(A)} (pressure, Neumann duality, q mean-free)
#   LG  = sup_x W(x) || |grad E|_F(x-.) ||_{L^{3/2}(98<=|y|<=100)}  (G-slot, local, per unit ||G||_{L^3})
#   LR  = sup_x W(x) || |E|_F(x-.) ||_{L^2(98<=|y|<=100)}   (66 Lemma 3': tail T-row image = -E*(chi R_t), per unit ||R_t||_{L2})
# Usage: python3 a1_weak.py [full]   (default ~6 min on a loaded 2-core box; 'full' adds the Lf/Lh/Lc/Lp scan, +10 min)
import sys, time, numpy as np
from scipy.special import k0e, k1e
nu = 2/65; a = 1/(2*nu)
def W(x1, x2):
    r = np.hypot(x1, x2); return np.sqrt((1+r)*(1+r-x1))
def Ecomp(z1, z2):
    """k=0 Oseen tensor components E11,E12,E22 (08 §2 / extbd_float.kern)."""
    r = np.hypot(z1, z2); s = r - z1; x = a*r; c = z1/r; sn = z2/r
    e = np.exp(-a*s); E0 = k0e(x); E1 = k1e(x)
    g = e*E0; g1 = a*e*(E0 - c*E1); g2 = -a*e*sn*E1
    h1 = (c/r + g1)/(2*np.pi); h2 = (sn/r + g2)/(2*np.pi)
    return a*g/np.pi - h1, -h2, h1
def Efro(z1, z2):
    E11, E12, E22 = Ecomp(z1, z2); return np.sqrt(E11**2 + 2*E12**2 + E22**2)
def gradEfro(z1, z2):
    r = np.hypot(z1, z2); h = 1e-6*np.maximum(r, 1e-3)
    tot = 0
    for d1, d2 in ((h, 0*h), (0*h, h)):
        P = Ecomp(z1+d1, z2+d2); M = Ecomp(z1-d1, z2-d2)
        tot = tot + sum(((p-m)/(2*h))**2*w for p, m, w in zip(P, M, (1, 2, 1)))
    return np.sqrt(tot)

quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
NT = 2**13 if quick else 2**14
NR = 16
# Chebyshev on r in [98,99]
k = np.arange(NR); xc = np.cos(np.pi*k/(NR-1)); rr = 98.5 + 0.5*xc
def chebD(N):
    x = np.cos(np.pi*np.arange(N)/(N-1)); c = np.ones(N); c[0] = c[-1] = 2; c *= (-1)**np.arange(N)
    X = np.tile(x, (N, 1)).T; dX = X - X.T; D = np.outer(c, 1/c)/(dX + np.eye(N)); D -= np.diag(D.sum(1)); return D
D1 = chebD(NR)/0.5
# Clenshaw-Curtis weights on [98,99]
def ccw(N):
    n = N-1; th = np.pi*np.arange(N)/n; w = np.zeros(N); v = np.ones(N-2)
    if n % 2 == 0:
        w[0] = w[-1] = 1/(n**2-1)
        for kk in range(1, n//2): v -= 2*np.cos(2*kk*th[1:-1])/(4*kk**2-1)
        v -= np.cos(n*th[1:-1])/(n**2-1)
    else:
        w[0] = w[-1] = 1/n**2
        for kk in range(1, (n-1)//2+1): v -= 2*np.cos(2*kk*th[1:-1])/(4*kk**2-1)
    w[1:-1] = 2*v/n; return w
wr = ccw(NR)*0.5
th = 2*np.pi*np.arange(NT)/NT; dth = 2*np.pi/NT
Rg, Tg = np.meshgrid(rr, th, indexing='ij'); Y1 = Rg*np.cos(Tg); Y2 = Rg*np.sin(Tg)
m = np.fft.fftfreq(NT, 1/NT)
# Neumann operator per mode: -(1/r)(r phi')' + m^2/r^2 phi, rows 0,-1 -> phi'=0
Rm = np.diag(rr); Lbase = -(D1@D1) - np.diag(1/rr)@D1
def neumann_energy(Kr):  # Kr: (NR, NT) real field on A; returns ||grad phi||^2, -Lap phi = K - mean, Neumann
    mean = (wr*rr) @ Kr.sum(1)*dth / ((99**2-98**2)/2*2*np.pi)
    Kh = np.fft.fft(Kr - mean, axis=1)/NT        # K = sum_m Kh_m e^{im th}
    A = np.broadcast_to(Lbase, (NT, NR, NR)).copy()
    A += (m[:, None, None]**2)*np.diag(1/rr**2)[None]
    rhs = Kh.T.copy()
    A[:, 0, :] = D1[0]; A[:, -1, :] = D1[-1]; rhs[:, 0] = 0; rhs[:, -1] = 0
    phi = np.empty_like(rhs)
    phi[1:] = np.linalg.solve(A[1:], rhs[1:][..., None])[..., 0]
    # m = 0: least-squares with gauge
    A0 = Lbase.astype(complex); A0[0] = D1[0]; A0[-1] = D1[-1]; b0 = Kh[:, 0].copy(); b0[0] = b0[-1] = 0
    phi[0] = np.linalg.lstsq(A0, b0, rcond=None)[0]
    en = 2*np.pi*np.real(np.sum(np.conj(Kh.T)*phi*(wr*rr)[None, :]))
    return max(en, 0.0)

def consts_at(x1, x2):
    Wx = W(x1, x2); z1 = x1 - Y1; z2 = x2 - Y2
    E11, E12, E22 = Ecomp(z1, z2); Ef = np.sqrt(E11**2 + 2*E12**2 + E22**2)
    area_w = (wr*rr)[:, None]*dth
    Lf = Wx*np.sqrt((Ef**2*area_w).sum())
    Lh = Wx*np.sqrt(((1/(2*np.pi*np.hypot(z1, z2)))**2*area_w).sum())
    Lc = 0
    for rho in (98., 99.):
        y1 = rho*np.cos(th); y2 = rho*np.sin(th); Lc = max(Lc, Wx*np.sqrt((Efro(x1-y1, x2-y2)**2).sum()*rho*dth))
    er1 = np.cos(Tg); er2 = np.sin(Tg)
    en = neumann_energy(E11*er1 + E12*er2) + neumann_energy(E12*er1 + E22*er2)
    Lp = Wx*np.sqrt(en)
    return Lf, Lh, Lc, Lp

def polar_int(x1, x2, fn, p, nrho=600, nphi=1600):
    """int over 98<=|y|<=100 of fn(x-y)^p dy, polar grid centred at x (resolves the diagonal singularity)."""
    R = np.hypot(x1, x2); lo = max(1e-7, R - 100.5); hi = R + 100.5
    rho = np.geomspace(lo, hi, nrho) if lo < 1 else np.linspace(lo, hi, nrho)
    ph = np.linspace(-np.pi, np.pi, nphi, endpoint=False)
    if lo >= 1:   # far x: the annulus subtends |phi - (theta_x+pi)| <= asin(100/R); refine there
        c = np.arctan2(x2, x1); hw = np.arcsin(min(1.0, 100.5/R))*1.02
        ph = c + np.linspace(-hw, hw, nphi)   # phi measured for z = x - y, so y = x - z sits in direction theta_x
    dr = np.gradient(rho); dph = (ph[1] - ph[0]); tot = 0.0
    cp, sp = np.cos(ph), np.sin(ph)
    for i0 in range(0, len(rho), 60):          # chunked: memory ~ 60 x nphi
        Rh = rho[i0:i0+60, None]; z1 = Rh*cp; z2 = Rh*sp
        ry = np.hypot(x1 - z1, x2 - z2); ind = (ry >= 98) & (ry <= 100)
        if not ind.any(): continue
        F = np.zeros_like(z1); F[ind] = fn(z1[ind], z2[ind])**p
        tot += (F*(Rh*dr[i0:i0+60, None])).sum()*dph
    return tot

def LG_at(x1, x2):   # G-slot: W ||grad E||_{L^{3/2}(collar)}
    return W(x1, x2)*polar_int(x1, x2, gradEfro, 1.5)**(2/3)

def LR_at(x1, x2):   # residual identity (66 Lemma 3'): W ||E||_{L^2(collar 98<=|y|<=100)}
    return W(x1, x2)*np.sqrt(polar_int(x1, x2, Efro, 2.0))

if __name__ == "__main__":
    t0 = time.time()
    full = len(sys.argv) > 1 and sys.argv[1] == 'full'
    Rs = [100, 100.3, 101, 103, 110, 150, 300, 1e3, 1e4, 1e5]
    # (i) Lambda_R, the residual-identity constant (primary, 66 §3.3), and Lambda_G
    bestR = (0, None); bestG = (0, None)
    for R in Rs:
        ths = np.unique(np.concatenate([np.linspace(0, np.pi, 9), np.linspace(0, min(np.pi, 3*np.sqrt(400/R)), 5),
                                        np.linspace(1.25, 1.55, 16) if R <= 110 else []]))   # ring's own-wake grazing peak
        rowR = rowG = 0
        for t in ths:
            x1, x2 = R*np.cos(t), R*np.sin(t)
            vR = LR_at(x1, x2); rowR = max(rowR, vR)
            if vR > bestR[0]: bestR = (vR, (R, round(t, 4)))
            if R <= 101:
                vG = LG_at(x1, x2); rowG = max(rowG, vG)
                if vG > bestG[0]: bestG = (vG, (R, round(t, 4)))
        print(f"R={R:9.1f}  Lambda_R={rowR:9.3f}  Lambda_G={rowG:9.3f}   ({time.time()-t0:.0f}s)", flush=True)
    print("SUP Lambda_R = %.3f at %s ;  SUP Lambda_G = %.3f at %s" % (bestR[0], bestR[1], bestG[0], bestG[1]))
    # resolution check at the argmax
    (R, t) = bestR[1]; x1, x2 = R*np.cos(t), R*np.sin(t)
    print("resolution check Lambda_R:", [round(W(x1, x2)*np.sqrt(polar_int(x1, x2, Efro, 2.0, n, 3*n)), 3) for n in (600, 900, 1400)])
    if full:
        # (ii) the pressure-slot route constants (superseded by (i); a1_weak_full.log has the 621 s run)
        best = np.zeros(4); arg = [None]*4
        for R in Rs[:-1]:
            ths = np.unique(np.concatenate([np.linspace(0, np.pi, 25), np.linspace(0, min(np.pi, 3*np.sqrt(400/R)), 9)]))
            row = np.zeros(4)
            for t in ths:
                c = consts_at(R*np.cos(t), R*np.sin(t))
                for j in range(4):
                    row[j] = max(row[j], c[j])
                    if c[j] > best[j]: best[j] = c[j]; arg[j] = (R, round(t, 4))
            print(f"R={R:9.1f}  Lf={row[0]:9.3f}  Lh={row[1]:8.3f}  Lc={row[2]:9.3f}  Lp={row[3]:10.3f}   ({time.time()-t0:.0f}s)", flush=True)
        print("SUP  Lf=%.3f  Lh=%.3f  Lc=%.3f  Lp=%.3f" % tuple(best)); print("argmax", arg)
    print("done %.0fs" % (time.time()-t0))
