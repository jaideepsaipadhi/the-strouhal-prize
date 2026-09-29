# 106_PARAMETRIX_NUMBERS: float, INDICATIVE estimates of the parametrix-gluing error E = LP - I (per harmonic k),
#   P = chi1 Lcore^-1 + chi2 Lext^-1,  chi2 = smoothstep((r-R1)/(R2-R1)),  chi1 = 1 - chi2.
# Norms (12 / extnorm_choice.json): X: sup W|v_k|;  Y: flux sup W^2|G| (+) Omega-class sup W|m|,  W = sqrt((1+r)(1+r-x1)).
# Local velocity response at x to unit-Y data supported in a domain D (sum over the two data classes):
#   A(x) = int_D |grad E_k(x-y)|_F / W(y)^2 dy  +  [k != 0] int_D |E_k(x-y)|_F / W(y) dy
# Commutator [L,chi]v = div(-2nu v (x) grad chi) + (nu Lap chi + U.grad chi) v   (flux + Omega-class parts), so
#   (a)/(b)  ||[L,chi]L^-1|| ~ sup_{x in overlap} A(x) * [ 2nu W^2 |chi'| + W (|U||chi'| + nu|Lap chi|) ]
#   (c)      ||chi2 (U-e1).grad Lext^-1|| ~ sup_{r>=R1} chi2 W^2 |U-e1| A(x)   (flux form, div U = 0)
# Kernel: k = 0 EXACT Oseen tensor via  d1 Lap^-1 G0 = Phi + nu G0:
#   E11 = G - d1Phi - nu d1G, E12 = -d2Phi - nu d2G, E22 = d1Phi + nu d1G.
# k != 0: PROXY -- same formula with G -> G_lam and the Leray potential part damped by s_k(r) = min(1, 1/(|lam| r))
#   (drops -lam Lap^-1 G_lam; far field of the true kernel is M0 ddPhi = ddPhi/lam ~ 1/(|lam| r^2)). Calibrated by
#   Plancherel (--calib).  Core inverse: PROXY = whole-plane Oseen restricted to data in 1<=r<=R2 (no wall, no BC at R2).
import sys, json, time, numpy as np
from scipy.special import kve
nu = 2/65; a = 1/(2*nu); Om = 0.42
FLUXONLY = '--fluxonly' in sys.argv
KS = [0, 1, 2, 4, 16, 64] if not FLUXONLY else [1, 2, 4, 16, 64]; R1S = [10, 20, 30, 50]; R2S = [50, 100, 200]
DRAG = 1.36; LIFT = 0.2        # force amplitudes (diameter 2 => F = C * 1): mean drag, k=1 lift (C_L ~ 0.2 at Re 65, plug-in)

def W(y1, y2):
    r = np.hypot(y1, y2); return np.sqrt((1 + r)*(1 + r - y1))

def kern(z1, z2, k):
    """returns |E|_F, |grad E|_F, and E (3 comps) at z (arrays)."""
    lam = 1j*Om*k; q = np.sqrt(a*a + lam/nu + 0j)
    r = np.hypot(z1, z2); c = z1/r; s = z2/r
    w = q*r; ex = np.exp(np.clip(a*z1 - (q*r).real, -700, 0)) * np.exp(-1j*(q*r).imag)
    K0 = kve(0, w)*ex; K1 = kve(1, w)*ex
    G = K0/(2*np.pi*nu); gp = -q*K1/(2*np.pi*nu); gpp = q*q*(K0 + K1/w)/(2*np.pi*nu)
    G1 = a*G + gp*c; G2 = gp*s
    G11 = a*a*G + 2*a*gp*c + gpp*c*c + gp/r*s*s
    G12 = a*gp*s + (gpp - gp/r)*c*s
    G22 = gpp*s*s + gp/r*c*c
    P1 = c/(2*np.pi*r); P2 = s/(2*np.pi*r)
    P11 = (s*s - c*c)/(2*np.pi*r*r); P12 = -2*c*s/(2*np.pi*r*r); P22 = -P11
    if k == 0:
        sk = np.ones_like(r); skp = np.zeros_like(r)
    else:
        L = abs(lam); sk = np.minimum(1.0, 1/(L*r)); skp = np.where(L*r > 1, -1/(L*r*r), 0.0)
    E11 = G - sk*P1 - nu*G1; E12 = -sk*P2 - nu*G2; E22 = sk*P1 + nu*G1
    # derivatives d_l
    d1E11 = G1 - (sk*P11 + skp*c*P1) - nu*G11; d2E11 = G2 - (sk*P12 + skp*s*P1) - nu*G12
    d1E12 = -(sk*P12 + skp*c*P2) - nu*G12;     d2E12 = -(sk*P22 + skp*s*P2) - nu*G22
    d1E22 = (sk*P11 + skp*c*P1) + nu*G11;     d2E22 = (sk*P12 + skp*s*P1) + nu*G12
    nE = np.sqrt(abs(E11)**2 + 2*abs(E12)**2 + abs(E22)**2)
    nG = np.sqrt(abs(d1E11)**2 + abs(d2E11)**2 + 2*(abs(d1E12)**2 + abs(d2E12)**2) + abs(d1E22)**2 + abs(d2E22)**2)
    return nE, nG, (E11, E12, E22)

def quad_grid(nr=260, nu_=288):
    rho_e = np.geomspace(1e-5, 2e5, nr + 1); rho = np.sqrt(rho_e[1:]*rho_e[:-1]); dr = np.diff(rho_e)
    Z1 = []; Z2 = []; WT = []
    u = (np.arange(nu_) + 0.5)/nu_*2 - 1; du = 2/nu_
    for p, d in zip(rho, dr):
        wdt = min(np.pi, 3/np.sqrt(a*p + 1) + 3*np.sqrt(nu/(Om*p*p + 1e-30)) * 0 )
        beta = max(1e-3, np.arcsinh(np.pi/(wdt/20)))  # smallest spacing ~ wdt/20 near theta=0 (the wake of E is along +z1)
        th = np.pi*np.sinh(beta*u)/np.sinh(beta); dth = np.pi*beta*np.cosh(beta*u)/np.sinh(beta)*du
        Z1.append(p*np.cos(th)); Z2.append(p*np.sin(th)); WT.append(p*d*dth)
    return np.concatenate(Z1), np.concatenate(Z2), np.concatenate(WT)

QZ1, QZ2, QW = quad_grid()

def local_A(x1, x2, k, R1s, R2s):
    """A(x) for ext domains r>=R1 and core domains 1<=r<=R2; y = x - z (kernel wake along +z1 = y upstream of x)."""
    nE, nG, _ = kern(QZ1, QZ2, k)
    y1 = x1 - QZ1; y2 = x2 - QZ2; ry = np.hypot(y1, y2); Wy = W(y1, y2)
    fF = nG/Wy**2*QW; fO = (nE/Wy*QW) if (k != 0 and not FLUXONLY) else 0*QW
    f = fF + fO; f = np.where(ry >= 1, f, 0)
    ext = {R1: float(np.sum(f[ry >= R1])) for R1 in R1s}
    core = {R2: float(np.sum(f[ry <= R2])) for R2 in R2s}
    return ext, core

def wake(x1, x2):
    """|U - e1| plug-in: mean Oseen wake of drag DRAG (k=0 exact tensor, column 1); k=1 lift part LIFT*|E_1 col 2|."""
    _, _, (E11, E12, E22) = kern(np.array([x1]), np.array([x2]), 0)
    u0 = DRAG*np.sqrt(abs(E11[0])**2 + abs(E12[0])**2)
    _, _, (F11, F12, F22) = kern(np.array([x1]), np.array([x2]), 1)
    u1 = LIFT*np.sqrt(abs(F12[0])**2 + abs(F22[0])**2)
    return u0, u1

def calib():
    """Plancherel check of the k != 0 proxy: ||E_k||_L2(R^2) exact vs proxy (the proxy's 1/r^2 tail is L2)."""
    from scipy import integrate
    for k in [1, 2, 4, 16, 64]:
        lam = Om*k
        def inner(x1):
            f = lambda x2: 1.0/((nu*(x1*x1 + x2*x2))**2 + (lam + x1)**2)
            return 2*integrate.quad(f, 0, np.inf, limit=400)[0]
        ex = np.sqrt(sum(integrate.quad(inner, A, B, limit=400)[0] for A, B in ((-np.inf, -2*lam), (-2*lam, -lam), (-lam, 0), (0, np.inf)))/(4*np.pi**2))
        nE, _, _ = kern(QZ1, QZ2, k); pr = np.sqrt(np.sum(nE**2*QW))
        g2 = quad_grid(520, 576); nE2, _, _ = kern(g2[0], g2[1], k); pr2 = np.sqrt(np.sum(nE2**2*g2[2]))
        print(f"   (grid x2 refinement: proxy {pr2:9.4f})")
        print(f"calib k={k:3d}  exact ||E_k||_L2 = {ex:9.4f}   proxy = {pr:9.4f}   ratio {pr/ex:6.3f}", flush=True)

def main():
    t0 = time.time()
    radii = sorted(set([10, 12, 15, 20, 25, 30, 40, 50, 60, 75, 100, 125, 150, 175, 200]))
    thetas = np.linspace(0, np.pi, 13)        # symmetric in x2
    axis = [300, 500, 1000, 3000, 1e4]        # downstream wake axis, for (c)/(d)
    pts = [(r*np.cos(t), r*np.sin(t)) for r in radii for t in thetas] + [(X, 0.0) for X in axis]
    res = {}
    for k in KS:
        rows = []
        for (x1, x2) in pts:
            ext, core = local_A(x1, x2, k, R1S, R2S)
            rows.append(dict(x=[x1, x2], ext=ext, core=core))
        res[k] = rows
        print(f"k={k} done {time.time()-t0:.0f}s", flush=True)
    wk = {tuple(p): wake(*p) for p in pts}
    out = {}
    for k in KS:
        for R1 in R1S:
            for R2 in R2S:
                if R2 <= R1: continue
                D = R2 - R1; best = dict(a=(0, None), b=(0, None), c=(0, None), c1=(0, None))
                for row in res[k]:
                    x1, x2 = row['x']; r = np.hypot(x1, x2); Wx = W(x1, x2); u0, u1 = wk[(x1, x2)]
                    Ae = row['ext'][R1]; Ac = row['core'][R2]
                    if R1 <= r <= R2:
                        t = (r - R1)/D; cp = 6*t*(1 - t)/D; cpp = 6*(1 - 2*t)/D**2; lap = abs(cpp + cp/r)
                        coef = 2*nu*Wx**2*cp + Wx*((1 + u0)*cp + nu*lap)
                        for key, A in (('a', Ae), ('b', Ac)):
                            v = coef*A
                            if v > best[key][0]: best[key] = (v, [round(r), round(np.degrees(np.arctan2(x2, x1)))])
                    if r >= R1:
                        t = min(1.0, max(0.0, (r - R1)/D)); ch = 3*t*t - 2*t**3
                        for key, u in (('c', u0), ('c1', u1)):
                            v = ch*Wx**2*u*Ae
                            if v > best[key][0]: best[key] = (v, [round(r), round(np.degrees(np.arctan2(x2, x1)))])
                out[f"{k},{R1},{R2}"] = {kk: [float(vv[0]), vv[1]] for kk, vv in best.items()}
                b = out[f"{k},{R1},{R2}"]
                tot = b['a'][0] + b['b'][0] + b['c'][0] + b['c1'][0]
                print(f"k={k:3d} R1={R1:3d} R2={R2:3d} | (a) {b['a'][0]:9.3g} @{b['a'][1]} | (b) {b['b'][0]:9.3g} @{b['b'][1]}"
                      f" | (c) {b['c'][0]:9.3g} @{b['c'][1]} | (c1) {b['c1'][0]:8.3g} | sum {tot:9.3g}", flush=True)
    # (d): the local response and the pieces along the downstream axis vs upstream, k = 0, R1 = 20
    print("\n(d) profile k=0 ext R1=20: r, theta, W, A(x), W^2 A (flux-commutator scale), W A, |U-e1|, W^2|U-e1|A")
    for row in res[0]:
        x1, x2 = row['x']; r = np.hypot(x1, x2)
        th = round(np.degrees(np.arctan2(x2, x1)))
        if th in (0, 90, 180) and r >= 20:
            Wx = W(x1, x2); A = row['ext'][20]; u0, _ = wk[(x1, x2)]
            print(f"  r={r:7.0f} th={th:4d}  W={Wx:8.2f}  A={A:10.4g}  W2A={Wx*Wx*A:10.4g}  WA={Wx*A:9.4g}  |U-e1|={u0:8.3g}  W2|U-e1|A={Wx*Wx*u0*A:9.3g}")
    json.dump({"res": {str(k): v for k, v in res.items()}, "E": out}, open(__file__.replace('.py', '_flux.json' if FLUXONLY else '.json'), 'w'))
    print(f"total {time.time()-t0:.0f}s")

if __name__ == '__main__':
    calib() if '--calib' in sys.argv else main()
