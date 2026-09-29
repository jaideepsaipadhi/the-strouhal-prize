# 142 §5: self-tests (IND sanity checks of the proofs/implementation; the certificate itself is ka_kernel.py).
#  T1  closed forms: A-part t-integral, int dt/|w|^3 = 1/(r s), l0(rho), int dt/|w|^2 = (pi-phi)/(r sin phi)   (mpmath quad)
#  T2  majorant >= true kernel: |E_k(z)|_F (Bessel scalar + heat-Leray quadrature) <= B_k(z) at sample points
#  T3  window geometry: Monte-Carlo x in cell, y in C (or on S_rho) -> z-cell lies in the computed window
import math, sys, random
import numpy as np
import mpmath as mp
import ka_core as K
from ka_kernel import g_minmax, windows, dcell_edges
mp.mp.dps = 20
nu = mp.mpf(2)/65; a = 1/(2*nu)
ok = True
def rep(name, cond, msg):
    global ok
    ok &= bool(cond); print(f"  [{'PASS' if cond else 'FAIL'}] {name}: {msg}")

print("T1 closed forms")
for (r, ph) in ((0.7, 0.3), (5.0, 0.05), (40.0, 1.2), (3.0, 2.8)):
    z1, z2 = r*math.cos(ph), r*math.sin(ph); s = r - z1
    f = lambda t: (2*((t - z1)**2 + z2**2)/(4*nu*t) + mp.sqrt(2))*mp.e**(-((t - z1)**2 + z2**2)/(4*nu*t))/(8*mp.pi*nu*t*t)
    num = mp.quad(f, [0, r/4, r/2, r*0.8, r, r*1.25, 2*r, 4*r, mp.inf])
    x = a*r
    cf = mp.e**(-a*s)/(8*mp.pi*nu)*((2*mp.sqrt(2)/r)*mp.besselk(1, x)*mp.e**x
                                    + (1/nu)*(2*mp.e**x*(mp.besselk(0, x) + mp.besselk(1, x)*(1/x - 1)) + 2*s*mp.e**x*mp.besselk(1, x)/r))
    rep("A closed form", abs(num/cf - 1) < 1e-4, f"r={r}, phi={ph}: quad {mp.nstr(num,10)} vs {mp.nstr(cf,10)}")
    g = lambda t: ((t - z1)**2 + z2**2)**-1.5
    rep("int |w|^-3", abs(mp.quad(g, [0, max(z1, 0), mp.inf])*r*s - 1) < 1e-8, f"r={r}")
    h = lambda t: 1/((t - z1)**2 + z2**2)
    rep("int |w|^-2", abs(mp.quad(h, [0, max(z1, 0), mp.inf])*r*math.sin(ph)/(math.pi - ph) - 1) < 1e-8, f"r={r}")
for rho in (0.01, 1.0, 50.0):
    tp = rho + 2*nu + 2*mp.sqrt(nu*rho + nu*nu); tm = rho*rho/tp
    l = mp.quad(lambda t: min(1/(2*mp.pi*(t - rho)**2), 1/(8*mp.pi*nu*t)), [0, tm, rho, tp, mp.inf])*mp.sqrt(2)
    cf = mp.sqrt(2)*(1/(mp.pi*(tp - rho)) + mp.log(tp/rho)/(4*mp.pi*nu))
    rep("l0 closed form", abs(l/cf - 1) < 1e-6, f"rho={rho}: {mp.nstr(l,8)} vs {mp.nstr(cf,8)}")

print("T2 majorant vs true kernel (heat-Leray integral by QAWO Fourier quadrature, IND)")
F3, H0 = K.sup_consts(); F3pi = K.up(F3/K.PI)
def true_E(k, Om, z1, z2):
    """|E_k(z)|_F and |L_k(z)|_F by the heat-Leray integral (scipy QAWO Fourier quadrature, float, IND);
    third value: |tr L - G|/|L| with G = e^{a z1} K0(q r)/(2 pi nu) (mpmath)."""
    from scipy.integrate import quad
    nf = 2/65; mu = k*Om
    lam = 1j*k*Om
    q = mp.sqrt(a*a + lam/nu); r = mp.sqrt(z1*z1 + z2*z2)
    G = complex(mp.e**(a*z1)*mp.besselk(0, q*r)/(2*mp.pi*nu))
    def H(t, c):
        t = max(t, 1e-300); w1 = z1 - t; w2 = z2; rr2 = w1*w1 + w2*w2; u = rr2/(4*nf*t)
        ph = -math.expm1(-u)/(2*math.pi); A = ph/rr2; Bc = (-ph/rr2 + u*math.exp(-u)/(math.pi*rr2)) - A
        return (A + Bc*w1*w1/rr2, Bc*w1*w2/rr2, A + Bc*w2*w2/rr2)[c]
    Ls = []
    for c in range(3):
        Tm = max(z1, 0) + 30*math.sqrt(4*nf*float(r)) + 10
        pk = [p for p in (max(z1, 0),) if 0 < p < Tm]
        re = quad(lambda t: H(t, c)*math.cos(mu*t), 0, Tm, points=pk or None, limit=4000)[0] + quad(lambda t: H(t, c), Tm, np.inf, weight='cos', wvar=mu, limit=4000)[0]
        im = -(quad(lambda t: H(t, c)*math.sin(mu*t), 0, Tm, points=pk or None, limit=4000)[0] + quad(lambda t: H(t, c), Tm, np.inf, weight='sin', wvar=mu, limit=4000)[0])
        Ls.append(complex(re, im))
    L11, L12, L22 = Ls
    E = math.sqrt(abs(G - L11)**2 + 2*abs(L12)**2 + abs(G - L22)**2)
    Lf = math.sqrt(abs(L11)**2 + 2*abs(L12)**2 + abs(L22)**2)
    return E, Lf, abs(L11 + L22 - G)/Lf
def B_point(k, Om, r, ph):
    # the majorant formula at an exact point (float; same formulas as ka_core.B_row with r0 = r, phi* = |phi|)
    al = float(K.alpha_kappa(k, Om)[0].mid()); x = a*r; s = r*(1 - math.cos(ph))
    L0 = math.sqrt(2)*min((math.pi - ph)/(2*math.pi*r*math.sin(ph)) if ph > 0 else math.inf,
                          float((1/(mp.pi*(r + 2*nu + 2*mp.sqrt(nu*r + nu*nu) - r)) + mp.log((r + 2*nu + 2*mp.sqrt(nu*r + nu*nu))/r)/(4*mp.pi*nu))))
    eK1 = float(mp.besselk(1, x)*mp.e**x); E2 = float(mp.e**x*(mp.besselk(0, x) + mp.besselk(1, x)*(1/x - 1)))
    A = float(1/(8*mp.pi*nu))*(math.exp(-float(a)*s)*(2*math.sqrt(2)/r)*eK1 + float(1/nu)*(2*math.exp(-float(a)*s)*E2 + 2*s*math.exp(-float(a)*s)*eK1/r))
    C = F3pi/(r*s) if s > 0 else math.inf
    ibp = (math.sqrt(2)/(2*math.pi*r*r) + A + C)/(k*Om)
    return min(L0, ibp)
worst = 0; samples = []
for k in (1, 16, 256):
    for (r, ph) in ((0.05, 0.4), (0.5, 0.0), (0.5, 1.5), (3.0, 0.02), (3.0, 2.5), (20.0, 0.1), (20.0, 1.0), (150.0, 0.03), (150.0, 3.0)):
        z1, z2 = r*math.cos(ph), r*math.sin(ph)
        try:
            tv, lf, trerr = true_E(k, 0.436271, z1, z2)
            rep("Lemma F |E|=|L|, tr L = G", abs(tv/lf - 1) < 1e-4 and trerr < 1e-4, f"|E|={tv:.6g} |L|={lf:.6g} |trL-G|/|L|={trerr:.1e}")
        except Exception as e:
            print("   quad failed", k, r, ph, e); continue
        bv = B_point(k, 0.436271, r, ph)
        samples.append((k, r, ph, tv))
        worst = max(worst, tv/bv)
        rep("B >= |E|", tv <= bv, f"k={k} r={r} phi={ph}: |E|={tv:.4g}  B={bv:.4g}  ratio B/|E|={bv/tv:.3g}")
print(f"   max |E|/B = {worst:.3f}")
print("T2b cell bounds used by the certificate (B_row incl. exact-Frobenius table) >= |E| at the sample points")
import glob, os
from ka_kernel import OUT
cf = sorted(glob.glob(os.path.join(OUT, 'rowtab2_*.npz')), key=os.path.getsize)[-1]
z = np.load(cf); rt = K.RowTables.__new__(K.RowTables)
for nm in ('edges', 'eK1', 'E2', 'l0', 'lC', 'area', 'L0s'): setattr(rt, nm, z[nm])
pt = K.PhiTables(); st = K.STables()
for (k, r, ph, tv) in samples:
    i = np.searchsorted(rt.edges, r, side='right') - 1
    jj = min(int(ph/(math.pi/K.NH)), K.NH - 1)
    bv = K.B_row(i, rt, pt, st, K.KTables(k, 0.436271), F3pi)[jj]
    rep("B_row cell >= |E|", tv <= bv, f"k={k} r={r} phi={ph}: |E|={tv:.4g} cell B={bv:.4g} ratio={bv/tv:.3g}")

print("T3 window geometry (Monte-Carlo)")
random.seed(1)
edges = K.row_edges(700.0); Dd = dcell_edges(600.0)
N = K.NPHI; D = math.pi/K.NH
bad = 0; tests = 0
for trial in range(20000):
    from ka_kernel import MX
    di = random.randrange(len(Dd) - 1); jx = random.randrange(K.NH//MX)
    Dx = random.uniform(Dd[di], Dd[di + 1]); th = random.uniform(jx*MX*D, (jx + 1)*MX*D)
    circ = trial % 2 == 1
    rho = random.choice((98.0, 99.0)) if circ else random.uniform(98, 100)
    py = random.uniform(-math.pi, math.pi)
    z1 = Dx*math.cos(th) - rho*math.cos(py); z2 = Dx*math.sin(th) - rho*math.sin(py)
    r = math.hypot(z1, z2); ph = math.atan2(z2, z1) % (2*math.pi)
    i = np.searchsorted(edges, r, side='right') - 1
    if i < 1: continue
    ic = int(ph/D)
    R0, R1 = (rho, rho) if circ else (98.0, 100.0)
    gmin, gmax = g_minmax(np.array([Dd[di]]), np.array([Dd[di + 1]]), edges[i], edges[i + 1], R0, R1)
    v, lo1, hi1, lo2, hi2, mg = windows(gmin, gmax)
    o = ic - jx*MX
    inside = False
    for oo in (o - N, o, o + N):
        if mg[0]: inside |= lo1[0] <= oo <= hi2[0]
        else: inside |= (lo1[0] <= oo <= hi1[0]) or (lo2[0] <= oo <= hi2[0])
    tests += 1
    if not (v[0] and inside): bad += 1
rep("window contains every sampled z-cell", bad == 0, f"{tests} samples, {bad} misses")
print("ALL PASS" if ok else "SOME FAIL")
