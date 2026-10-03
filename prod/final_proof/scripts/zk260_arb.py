"""260: per-mode constants for the Y_e / c-row slots of the K-split leakage z_K (C2 smootherstep partition ramp, CUT=5; CUT=3 for comparison).
Data z in L2 (Leray P z = grad^perp psi, psi(1) = 0, ||z|| >= ||grad psi|| = sqrt(E)); per angular mode m; all norms per 2pi.
Barta / ground-state certificate (249 §1.2, generalised): on [A, B], psi = u f, u > 0 C1 piecewise-cubic Hermite,
   E - mu N = int r u^2 f'^2 + int f^2 (u/r) F + f(B)^2 u(B) [OUT*m u(B) + B u'(B)] + f(A)^2 u(A) [a u(A) - A u'(A) - mu I u(A)],
   F = -r u' - r^2 u'' + m^2 u - mu (w r^2) u,   N = int_A^B w psi^2 r dr + I psi(A)^2,
   E = int_A^B (r psi'^2 + m^2 psi^2/r) + a psi(A)^2 + OUT*m psi(B)^2   (a = m coth(m ln A): harmonic interior [1, A]).
   Left 'clamp' (m = 0 with psi(A) = 0): left bracket void.   F >= 0, u > 0, brackets >= 0  =>  N <= E/mu.
Cases (all with rho_a = 28.9, rho_b = 34.7, t = ln(r/rho_a)/L, chi2 = s(t), chi1 = 1 - s):
  E1  e-row of E_ce^tail (supp z in [20, rho_b]):  [20, rho_b], w = chi2'^2, a(20), I = 0, OUT = 1;  m = 0: clamp (psi(20) = 0), no outer term.
Closed forms (exact, arb): c_out(m) = sqrt(2/((50/rho_b)^{2m} - 1)) (optimal radial eta on [rho_b, 50]);
  c-row of data supported in r >= rho_b (rank one): c_ee(m) = dist_{L2(1,100)}(chi1 h_m, span r^{+-m}) / sqrt(a(rho_b)) h_m(rho_b), h_m = r^m - r^-m;
  e-row ramp piece of the same data: e_out(m)^2 = (2/L) int_0^1 s'(t)^2 (r^{2m} + r^{-2m}) dt / (a(rho_b) h_m(rho_b)^2).
usage: OMP_NUM_THREADS=1 CUT=5 python3 zk260_arb.py [npieces=600] [Mb=6] [Mx=30]"""
import sys, os, numpy as np
from scipy.integrate import solve_ivp, quad
from flint import arb, arb_mat, ctx
ctx.prec = 120
CUT = int(os.environ.get('CUT', '5'))
NP = int(sys.argv[1]) if len(sys.argv) > 1 else 600
MB = int(sys.argv[2]) if len(sys.argv) > 2 else 6
MX = int(sys.argv[3]) if len(sys.argv) > 3 else 30
ra_f, rb_f = 28.9, 34.7; Lf = np.log(rb_f/ra_f)
RA, RB = arb('28.9'), arb('34.7'); LA = (RB/RA).log(); RC = arb(50); R2 = arb(100)
if CUT == 3:
    Sc = [0, 0, 3, -2]; S1SUP = arb(3)/2
else:
    Sc = [0, 0, 0, 10, -15, 6]; S1SUP = arb(15)/8
Spc = [k*Sc[k] for k in range(1, len(Sc))]
def pv(c, x):
    v = 0*x
    for a in reversed(c): v = v*x + a
    return v
def tclip_f(r): return np.clip(np.log(r/ra_f)/Lf, 0, 1)
def tball(r):
    t = (r/RA).log()/LA; lo, hi = t.lower(), t.upper()
    lo = arb(0) if lo < 0 else (arb(1) if lo > 1 else lo); hi = arb(0) if hi < 0 else (arb(1) if hi > 1 else hi)
    return lo, hi
# weights: return (float function of r for w*r^2) and (arb enclosure of w*r^2 on ball r)
def w_chi1_f(r): return (1 - pv(Sc, tclip_f(r)))**2*r*r
def w_chi1_a(r):
    lo, hi = tball(r); S = pv([arb(x) for x in Sc], lo).union(pv([arb(x) for x in Sc], hi))   # s monotone
    return (1 - S)**2*r*r
def w_dchi2_f(r):
    t = np.log(r/ra_f)/Lf; return np.where((t > 0) & (t < 1), pv(Spc, np.clip(t, 0, 1))**2/Lf**2, 0.0)
def w_dchi2_a(r):
    lo, hi = tball(r)
    if hi <= 0 or lo >= 1: return arb(0)
    t = lo.union(hi); sp = pv([arb(x) for x in Spc], t)
    return sp**2/LA**2
def a_arb(A, m):
    if m == 0: return arb(0)
    e = (A.log()*2*m).exp(); return arb(m)*(e + 1)/(e - 1)
def I_arb(A, m):
    if m == 0: return arb(0)
    d = A**m - A**(-m)
    if m == 1: J = (A**4 - 1)/4 - (A**2 - 1) + A.log()
    else: J = (A**(2*m+2) - 1)/(2*m+2) - (A**2 - 1) + (A**(2-2*m) - 1)/(2-2*m)
    return J/d**2
def certify(m, A, B, wf, wa, use_I, out, clamp, dl=0.02):
    Af, Bf = float(A.mid()), float(B.mid())
    af = float(a_arb(A, m).mid()); If = float(I_arb(A, m).mid()) if use_I else 0.0
    def shoot(mu):
        u0, du0 = (1e-3, 1.0) if clamp else (1.0, (af*(1 - 1e-4) - mu*If*(1 + dl))/Af)
        rhs = lambda r, y: [y[1], (-y[1] + m*m*y[0]/r - mu*(wf(r)/(r*r) + dl)*r*y[0])/r]
        return solve_ivp(rhs, (Af, Bf), [u0, du0], rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.05)
    def ok_f(sol):
        u, du = sol.y[0, -1], sol.y[1, -1]
        return (out*m*u + Bf*du > 0) and sol.y[0].min() > 0
    lo, hi = 1e-7, 10.0
    for _ in range(55):
        mid = np.sqrt(lo*hi); lo, hi = (mid, hi) if ok_f(shoot(mid)) else (lo, mid)
    mu = lo*0.995; sol = shoot(mu)
    xs = np.linspace(Af, Bf, NP + 1); Y = sol.sol(xs); U, DU = Y[0], Y[1]
    muA = arb(mu); good = True; worst = None
    for i in range(NP):
        a = A if i == 0 else arb(xs[i]); b = B if i == NP - 1 else arb(xs[i+1]); h = b - a
        ua, ub, da, db = arb(U[i]), arb(U[i+1]), arb(DU[i])*h, arb(DU[i+1])*h
        c0, c1 = ua, da; c2 = 3*(ub - ua) - 2*da - db; c3 = 2*(ua - ub) + da + db
        stack = [(arb(0), arb(1))]
        while stack:
            s0, s1 = stack.pop()
            s = (s0 + s1)/2 + arb(0, ((s1 - s0)/2).upper()); r = a + h*s
            u = c0 + s*(c1 + s*(c2 + s*c3)); up = (c1 + s*(2*c2 + 3*s*c3))/h; upp = (2*c2 + 6*s*c3)/h**2
            F = -r*up - r*r*upp + m*m*u - muA*wa(r)*u
            if F > 0 and u > 0:
                lb = F.lower(); worst = lb if worst is None or lb < worst else worst; continue
            if (s1 - s0) < arb(2)**-24: good = False; stack = []; break
            stack += [(s0, (s0 + s1)/2), ((s0 + s1)/2, s1)]
        if not good: break
    # endpoint data: node values are the Hermite values exactly (as arb of the stored floats)
    uL, duL, uR, duR = arb(U[0]), arb(DU[0]), arb(U[-1]), arb(DU[-1])
    bR = out*m*uR + B*duR
    bL = arb(1) if clamp else a_arb(A, m)*uL - A*duL - muA*(I_arb(A, m) if use_I else 0)*uL
    good = good and bR >= 0 and bL >= 0
    return good, mu, 1/muA, worst, bL, bR          # returns N/E <= 1/mu
def ub(x): return arb(x.upper())
def gmax(b, c):
    """max_{s in [0,1]} (1-c^2)s^2 + 2bs + b^2 + c^2 (arb, rigorous upper): candidates s = 0, 1, s* = b/(c^2-1) if in (0,1)."""
    vals = [b*b + c*c, (1 + b)**2]
    if c > 1:
        ss = b/(c*c - 1)
        if ss < 1: vals.append((1 - c*c)*ss*ss + 2*b*ss + b*b + c*c)
    v = vals[0]
    for x in vals[1:]: v = arb(max(v.upper(), x.upper()))
    return ub(v)
def c_out(m): return (2/((RC/RB)**(2*m) - 1)).sqrt()
# ---- poly-exp integrals on the ramp: int_0^1 P(t) e^{c t} dt exact
def IP(P, c):
    P = [arb(x) for x in P]
    if c == 0: return sum((P[k]/(k+1) for k in range(len(P))), arb(0))
    def anti(x):
        sm, D, sg, ck = arb(0), P, 1, c
        while D and any(d != 0 for d in D):
            sm += sg*pv(D, x)/ck; D = [k*D[k] for k in range(1, len(D))]; sg = -sg; ck = ck*c
        return (c*x).exp()*sm
    return anti(arb(1)) - anti(arb(0))
def pmul(P, Q):
    o = [0]*(len(P) + len(Q) - 1)
    for i, p in enumerate(P):
        for j, q in enumerate(Q): o[i+j] += p*q
    return o
S1m = [1 - Sc[0]] + [-x for x in Sc[1:]]              # chi1 = 1 - s
def ramp(P, k):   # int_{ra}^{rb} P(t) r^k dr = L ra^{k+1} int P e^{(k+1) L t} dt
    return LA*RA**(k+1)*IP(P, (k+1)*LA)
def pint(k, lo, hi): return (hi/lo).log() if k == -1 else (hi**(k+1) - lo**(k+1))/(k+1)
def c_ee_exact(m):
    """rank-one c-row for data supported in r >= rho_b: exact dist / sqrt(a) h(rho_b)."""
    # f = chi1*(r^m - r^-m) on [1, rb], 0 beyond; inner products in L2(r dr) on (1, 100)
    def fint(k):   # int f r^k r dr
        return (pint(m + k + 1, arb(1), RA) - pint(-m + k + 1, arb(1), RA) + ramp(S1m, m + k + 1) - ramp(S1m, -m + k + 1))
    S1sq = pmul(S1m, S1m)
    ff = (pint(2*m + 1, arb(1), RA) - 2*pint(1, arb(1), RA) + pint(1 - 2*m, arb(1), RA)
          + ramp(S1sq, 2*m + 1) - 2*ramp(S1sq, 1) + ramp(S1sq, 1 - 2*m))
    bp, bm = fint(m), fint(-m)
    G = arb_mat([[pint(2*m + 1, arb(1), R2), pint(1, arb(1), R2)], [pint(1, arb(1), R2), pint(1 - 2*m, arb(1), R2)]])
    sol = G.solve(arb_mat([[bp], [bm]])); d2 = ff - (bp*sol[0, 0] + bm*sol[1, 0])
    den = a_arb(RB, m)*(RB**m - RB**(-m))**2
    return (d2/den).sqrt(), (ff/den).sqrt()
def e_out_exact(m):
    SP2 = pmul(Spc, Spc)
    I = IP(SP2, 2*m*LA)*RA**(2*m) + IP(SP2, -2*m*LA)*RA**(-2*m)
    return ((2/LA)*I/(a_arb(RB, m)*(RB**m - RB**(-m))**2)).sqrt()
if __name__ == '__main__':
    print(f"CUT={CUT} pieces={NP}  sup s' = {float(S1SUP.mid())}")
    rows = {}
    print("== E1: e-row of E_ce^tail (supp [20, rho_b]); b = mu^-1/2 bounds ||chi2' psi||/sqrt(E) ==")
    for m in range(0, MB + 1):
        ok, mu, iN, w, bL, bR = certify(m, arb(20), RB, w_dchi2_f, w_dchi2_a, False, 1 if m else 0, m == 0)
        b = iN.sqrt()
        if m == 0: e = ub(1 + b)
        else: c = 1 + c_out(m); e = gmax(b, c).sqrt()
        rows[m] = e
        print(f" m={m}: certified={ok} mu={mu:.6g} b<={float(b.upper()):.5f} c_out={float(c_out(m).upper()) if m else 0:.4f} "
              f"e_m<={float(e.upper()):.5f}  minF {w.str(3, radius=False) if w is not None else '-'} bL {bL.str(3, radius=False)} bR {bR.str(3, radius=False)}", flush=True)
    mt = MB + 1; bt = S1SUP/(mt*LA); et = gmax(bt, 1 + c_out(mt)).sqrt()
    print(f" tail m>={mt}: b <= s1/(mL) = {float(bt.upper()):.4f}, e_m <= {float(et.upper()):.5f} (increasing in b, c; both decrease in m)")
    ez = max(float(v.upper()) for v in list(rows.values()) + [et]); print(f" ==> e_z = sup_m e_m <= {ez:.5f}")
    print("== data in r >= rho_b: c-row c_ee(m) (exact rank one) and e-row ramp piece e_out(m) ==")
    ce = eo = 0.0
    for m in range(1, MX + 1):
        d, crude = c_ee_exact(m); e2 = e_out_exact(m)
        ce = max(ce, float(d.upper())); eo = max(eo, float(e2.upper()))
        if m <= 5 or m % 10 == 0: print(f" m={m}: c_ee = {d.str(8, radius=False)} (no-dist {crude.str(6, radius=False)})  e_out = {e2.str(8, radius=False)}")
    mt = MX + 1
    tce = RB/arb(2*mt*(mt + 1)).sqrt(); teo = ((2/LA)*S1SUP**2*(RB**(2*mt) + RB**(-2*mt))/(arb(mt)*(RB**mt - RB**(-mt))**2)).sqrt()
    print(f" tail m>={mt}: c_ee <= rho_b/sqrt(2m(m+1)) = {float(tce.upper()):.4f}; e_out <= {float(teo.upper()):.4f} (decreasing)")
    print(f" m=0: c_ee = 0, e_out = 0 (psi_0 == 0 on [1, rho_b])")
    print(f" ==> c_ee = {max(ce, float(tce.upper())):.5f}, e_out = {max(eo, float(teo.upper())):.5f}")
