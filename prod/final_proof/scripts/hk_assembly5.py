"""hk_assembly2.py -- 175 v2 (referee 175 fixes).  Exact identity on S1 (Helmholtz, 119-S):
   lam u = grad Phi + E,  Phi = -q_f + q_N - pi,  E = -N u + nu grad^perp omega       (both div-free on S1)
 a_k <= A'(1 + C rho1 + G rho0)            [174-A with core support r <= rho_b' = rho_b + delta: f and 1_{r<=rho_b'} N u]
      + (1.5/l) Pi_S                         [pi piece, 127-P / 172]
      + (1.5/l) (||N u||_{r>rho_b'} + ||E||_{S1})   [outer q_N (crude ring-Poincare) + stream of E; P_l = 1]
      + c_u rho0 + c_g rho1
 ||E||_{S1} (1 - (U1 c/delta + G1)/|lam|) <= U1 ||omega||_{S1'} + (U1 c/delta + G1)||grad Phi||/|lam| + nu ||grad omega||_{S1}
 ||grad Phi||_{S1'} <= (rho_b'/rho_c')(1 + C rho1 + G rho0) + Pi_S   (119-N + Pi_S);  c = 1 (Gaffney-type cutoff constant, IND)
 V: ||omega||, ||grad omega|| on S1' <= 2 rho0^w, 2 rho1^w  x exp(-sigma h) x Src,  h = d - 3 delta (bump height, ramps delta),
    Src = nu(2/delta) rho2 + (nu/delta^2 + U1/delta) rho1,  rho2 = c_A N_k/nu (bootstrap, c_A = 5.693), rho^w := rho (IND)
    sigma: b0 rho0 + b1 rho1 <= 1/2, b0 = sigma C + nu sigma^2 + nu sigma (1/rho_b + 1/delta), b1 = 2 nu sigma
 ||N u||_{r>rho_b'} ~ 3 x (U1 ||grad u|| + G1 ||u||) on the bump region ~ 3 (|lam| ||E||/|lam| ...) -> modelled as 3 ||E|| (IND)."""
import math, numpy as np, mpmath as mp
exec(open('hk_bound.py').read().split('for (ell,gap,lab)')[0])
RB, RCP, RC, R2 = 34.7, 37.0, 50.0, 100.0; ell = math.log(RC/RCP); c1 = 1.5/ell
ths = np.geomspace(1e-3, 1e3, 4000)
def best(A3):
    ph = [max(1, t)*A3(t)**2*max(1, t) for t in ths]; f1 = min(max(1, t)*(1 + 1/t)**2*max(1, t) for t in ths); return f1/min(ph)
def Aprime(rb):
    L = mp.log(RC/RCP); out = 0
    for m in range(1, 6):
        q = lambda r: r**(-m) + R2**(-2*m)*r**m; qt = lambda r: r**(-m) - R2**(-2*m)*r**m; dq = lambda r: -m*r**(-m-1) + m*R2**(-2*m)*r**(m-1)
        num = mp.quad(lambda t: (6*t*(1-t)/L)**2*(q(RCP*mp.e**(L*t))**2 + qt(RCP*mp.e**(L*t))**2)*L, [0, 1])
        den = mp.quad(lambda r: (dq(r)**2 + m*m*q(r)**2/r**2)*r, [rb, RC, R2]); out = max(out, mp.sqrt(num/den))
    return float(out)
def PiS(k, r0, r1):
    N = 1 + k*Om*r0 + Cbar*r1 + Gbar*r0; return (nu*1.0001/RCP + nu*(RC/R2)/math.sqrt(R2 - 1))*math.sqrt(2*r1*5.693*N/nu + r1*r1)
def sig(r0, r1, delta):
    lo, hi = 0.0, 1e4
    for _ in range(200):
        s = (lo + hi)/2; b0 = s*Cbar + nu*s*s + nu*s*(1/RB + 1/delta); b1 = 2*nu*s
        (lo, hi) = (s, hi) if b0*r0 + b1*r1 <= 0.5 else (lo, s)
    return lo
ADIV, AFAR = 6.6976e-02, 8.8209e-03   # ring_div_s.log: A_div(s) = 0.0670 for s up to 36.2 (m-sup to 399); RF = 90
SCUT, WCUT = 36.6, 0.6               # 176 v2: smooth cut chi ramping on [SCUT - WCUT, SCUT]; Nu = div(chi G) + div((1-chi) G)
RF = 90.0   # plateau of the weight out to RF, ramp down to 0 on [RF, RF + 1] (< R2)
for delta in (0.3, 0.5):
    Ap = Aprime(RB + delta); h = (RCP - RB) - 3*delta
    print(f"\n[176 v2 smooth cut s=36.6 w=0.6] delta = {delta}: A' = {Ap:.4f}, bump height h = {h:.2f}, plateau to r = {RF}")
    print("   k   | core-pot  PiS-term  sigma   a      ||Nu||_out  far-edge | a_k new  crude  min")
    rows = []
    for k in (120, 150, 200, 250, 300, 400, 1000, 1e4):
        bk = None
        for i in range(1, 4000):
            s_ = i*0.01; rr = rho(k, s_)
            if rr is None: continue
            r0, r1 = rr; lam = k*Om
            N = 1 + k*Om*r0 + Cbar*r1 + Gbar*r0; rho2 = 5.693*N/nu
            sg = sig(r0, r1, delta); dec = math.exp(-sg*h)
            Src = nu*(2/delta)*rho2 + (nu/delta**2 + U1/delta)*r1
            w0, w1 = 2*r0*dec*Src, 2*r1*dec*Src
            gPhi = ((RB + delta)/RCP)*(1 + Cbar*r1 + Gbar*r0) + PiS(k, r0, r1)
            a = (U1*math.sqrt(2)/delta + G1)/lam
            if 3*a >= 1: continue
            NuO = (U1*w0 + a*gPhi + a*nu*w1)/(1 - 3*a)          # ||N u|| on the plateau region (nested regions, Gaffney sqrt2)
            hout = max(SCUT - WCUT - (RB + delta) - delta, 0.0)  # weight height where the outer datum starts
            decr = math.exp(-sg*hout)/dec                           # w0, w1 carry exp(-sg h); rescale to exp(-sg hout)
            NuO2 = (U1*w0*decr + a*gPhi + a*nu*w1*decr)/(1 - 3*a)   # ||N u|| on r > SCUT - WCUT
            ramp = 2*Cbar*(gPhi + 2*NuO2 + nu*w1*decr)/lam/WCUT       # ||G grad chi|| <= 2 C ||u||_ramp / w,  u = (grad Phi + E)/lam
            E = 2*NuO + nu*w1
            far = AFAR*2*U1*r0                                     # 176: divergence form, G = Ubar(x)u + u(x)Ubar, ||G|| <= 2 U1 ||u||
            pot = Ap + ADIV*2*Cbar*r0; pi = c1*PiS(k, r0, r1)      # 176: core N u in divergence form
            cm = (2*U1*c1 + nu*(4/ell**2 + c1)*3)/RC*r0 + (2 + math.sqrt(2))*nu*c1/RC*r1
            tot = pot + pi + c1*(NuO2 + ramp + E) + far + cm
            if bk is None or tot < bk[0]: bk = (tot, pot, pi, sg, a, NuO, far)
        cr = None
        for i in range(1, 4000):
            s_ = i*0.01; rr = rho(k, s_)
            if rr is None: continue
            r0, r1 = rr
            psi = c1*(k*Om*r0 + (U1*(4/ell**2 + c1) + G1*c1 + nu*8/ell**3)/RC*r0)
            pres = c1*(math.exp(-math.log(RCP/RB)) + Cbar*r1 + Gbar*r0 + PiS(k, r0, r1))
            cm = (2*U1*c1 + nu*(4/ell**2 + c1)*3)/RC*r0 + (2 + math.sqrt(2))*nu*c1/RC*r1
            t = cm + psi + pres
            if cr is None or t < cr: cr = t
        t, pot, pi, sg, a, NuO, far = bk; mn = min(t, cr); rows.append((k, mn))
        print(f"{k:>7} | {pot:7.3f}  {pi:6.3f}   {sg:6.2f} {a:.3f}  {NuO:.3e}  {far:6.3f}  | {t:8.3f} {cr:6.2f} {mn:6.2f}")
    for k1 in (120, 200, 250, 300, 1000):
        y = max(m for k, m in rows if k >= k1)
        print(f"  k1 = {k1:5}: y = sup_(k>=k1) min = {y:.2f} -> R3 loss {best(lambda t: (1 + y) + 1.073/t):.4f}")
