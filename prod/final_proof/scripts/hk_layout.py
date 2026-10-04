"""hk_layout.py -- 177 (item 9 closeout): high-band (|k| >= k1) layout scan.  Per-band ring S1 = [rcp, rc] for the
Dirichlet-edged high band (R2 = 100 edge, rc <= R2/sqrt2 for 127-P's edge term), rho_b = 34.7 fixed (core data support).
Same assembly as hk_assembly5 (176 v2): a_k <= A + 2 A_div C rho0 + c1 Pi_S + c1 (||Nu||_{r>s-w} + 2C||u||_ramp/w + ||E||)
 + 2 A_far U1 rho0 + comm, per-k min with 119-U crude.  NEW vs 176: R3 carries the Dirichlet edge reflection
 rho_R = 0.8 (rc/R2)^2 (126 dipole law, upper fit) and rho_R' = 0.073 (37/rcp)^2 (127-Y potential decay from rho0).
FLOAT, IND (proxy sups; rho^w = rho)."""
import math, sys, numpy as np, mpmath as mp
exec(open('hk_bound.py').read().split('for (ell,gap,lab)')[0])
RB, R2 = 34.7, 100.0
mp.mp.dps = 20
def A174(rb, rcp, rc, M=60):
    rb = mp.mpf(rb); rcp = mp.mpf(rcp); rc = mp.mpf(rc)
    L = mp.log(mp.mpf(rc)/rcp); out = 0
    for m in range(1, M):
        q = lambda r: r**(-m) + R2**(-2*m)*r**m; qt = lambda r: r**(-m) - R2**(-2*m)*r**m; dq = lambda r: -m*r**(-m-1) + m*R2**(-2*m)*r**(m-1)
        num = mp.quad(lambda t: (6*t*(1-t)/L)**2*(q(rcp*mp.e**(L*t))**2 + qt(rcp*mp.e**(L*t))**2)*L, [0, 1])
        den = mp.quad(lambda r: (dq(r)**2 + m*m*q(r)**2/r**2)*r, [rb, rc, R2]); out = max(out, mp.sqrt(num/den))
    return float(out)
def Adiv(s, rcp, rc, M=400):
    s = mp.mpf(s); rcp = mp.mpf(rcp); rc = mp.mpf(rc)
    L = mp.log(mp.mpf(rc)/rcp); out = 0
    for m in range(1, M):
        q = lambda r: r**(-m) + R2**(-2*m)*r**m; qt = lambda r: r**(-m) - R2**(-2*m)*r**m; dq = lambda r: -m*r**(-m-1) + m*R2**(-2*m)*r**(m-1)
        h = lambda r: r**m + r**(-m); dh = lambda r: m*r**(m-1) - m*r**(-m-1)
        W = s*(h(s)*dq(s) - q(s)*dh(s))
        N2 = 2*mp.pi*mp.quad(lambda t: (6*t*(1-t)/L)**2*(q(rcp*mp.e**(L*t))**2 + qt(rcp*mp.e**(L*t))**2)*L, [0, 1])
        H2 = 2*mp.pi*4*mp.quad(lambda r: (m*m*(m-1)**2*r**(2*m-4) + m*m*(m+1)**2*r**(-2*m-4))*r, [1, 2, s])
        v = mp.sqrt(N2*H2)/(2*mp.pi*abs(W)); out = max(out, v)
        if m > 50 and v < 1e-6*out: break
    return float(out)
ths = np.geomspace(1e-3, 1e3, 4000)
def best(A3):
    ph = [max(1, t)*A3(t)**2*max(1, t) for t in ths]; f1 = min(max(1, t)*(1 + 1/t)**2*max(1, t) for t in ths); return f1/min(ph)
def sig(r0, r1, delta):
    lo, hi = 0.0, 1e4
    for _ in range(100):
        s = (lo + hi)/2; b0 = s*Cbar + nu*s*s + nu*s*(1/RB + 1/delta); b1 = 2*nu*s
        (lo, hi) = (s, hi) if b0*r0 + b1*r1 <= 0.5 else (lo, s)
    return lo
def run(rcp, rc, delta=0.3, w=0.6, RF=None, ks=(120, 150, 200, 250, 300, 400, 1000, 1e4)):
    RF = RF or min(90.0, R2 - 5); ell = math.log(rc/rcp); c1 = 1.5/ell; d = rcp - RB
    s = rcp - 0.4; A = A174(RB + delta, rcp, rc); Ad = Adiv(s, rcp, rc); Af = 8.8209e-03*(rc/50.0)   # A_far scaled (IND)
    g = math.sqrt(1 - (rcp/rc)**2)
    rows = []
    for k in ks:
        bk = None; cr = None
        for i in range(1, 4000):
            ss = i*0.01; rr = rho(k, ss)
            if rr is None: continue
            r0, r1 = rr; lam = k*Om; N = 1 + k*Om*r0 + Cbar*r1 + Gbar*r0
            Tr = math.sqrt(2*r1*5.693*N/nu + r1*r1); PiS = (nu*1.0001/rcp + nu*(rc/R2)/math.sqrt(R2 - 1))*Tr
            cm = (2*U1*c1 + nu*(4/ell**2 + c1)*3)/rc*r0 + (2 + math.sqrt(2))*nu*c1/rc*r1
            crude = cm + c1*(k*Om*r0 + (U1*(4/ell**2 + c1) + G1*c1 + nu*8/ell**3)/rc*r0) + c1*(math.exp(-math.log(rcp/RB)) + Cbar*r1 + Gbar*r0 + PiS)
            cr = crude if cr is None else min(cr, crude)
            h = d - 3*delta
            if h <= 0: continue
            rho2 = 5.693*N/nu; sg = sig(r0, r1, delta); dec = math.exp(-sg*h)
            Src = nu*(2/delta)*rho2 + (nu/delta**2 + U1/delta)*r1; w0, w1 = 2*r0*dec*Src, 2*r1*dec*Src
            gPhi = ((RB + delta)/rcp)*(1 + Cbar*r1 + Gbar*r0) + PiS
            a = (U1*math.sqrt(2)/delta + G1)/lam
            if 3*a >= 1: continue
            hout = max(s - w - (RB + delta) - delta, 0.0); decr = math.exp(-sg*hout)/dec
            NuO2 = (U1*w0*decr + a*gPhi + a*nu*w1*decr)/(1 - 3*a)
            E = 2*(U1*w0 + a*gPhi + a*nu*w1)/(1 - 3*a) + nu*w1
            ramp = 2*Cbar*(gPhi + 2*NuO2 + nu*w1*decr)/lam/w
            tot = A + 2*Ad*Cbar*r0 + c1*PiS + c1*(NuO2 + ramp + E) + 2*Af*U1*r0 + cm
            bk = tot if bk is None else min(bk, tot)
        rows.append((k, min(bk if bk is not None else 1e9, cr)))
    rR = 0.8*(rc/R2)**2; rRp = 0.073*(37/rcp)**2
    out = {}
    for k1 in (120, 200, 300, 1000):
        y = max(m for k, m in rows if k >= k1)
        out[k1] = (y, best(lambda t: (1 + y)*(1 + rR) + (1 + rRp)/t))
    return A, Ad, rR, rRp, rows, out
if __name__ == '__main__':
    print("layout [rcp, rc] | A      A_div  rho_R  rho_R' | y, R3 loss at k1 = 120 / 200 / 300 / 1000")
    for rcp, rc in [tuple(map(float, a.split(","))) for a in sys.argv[1:]] or ((37, 50), (37, 60), (37, 70), (40, 70), (42, 70), (45, 70), (40, 60)):
        A, Ad, rR, rRp, rows, out = run(rcp, rc)
        print(f"[{rcp},{rc}] | {A:.3f} {Ad:.4f} {rR:.3f} {rRp:.3f} | " + "  ".join(f"{out[k][0]:.2f}/{out[k][1]:.3f}" for k in (120, 200, 300, 1000)), flush=True)
