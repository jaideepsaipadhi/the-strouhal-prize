"""agrp_r8a.py -- Round 8a (A1-A3). mpmath iv on closed forms; mpmath quad (float, dps 30) for
kernel-slice and Gaussian-multiplier constants (marked [Q]). < 60 s.
A1: repaired data weight e = 1/min(W^4, What^5 V^2); 7c.1/7c.2 redone; half-plane Oseen-Poisson
    correction constants.  A2: D1 constants.  A3: nu N f0 window-L2 + [N,T0] commutator + updated window W."""
import os as _os
_NU=_os.environ.get('PPL_NU','0.04'); _D=_os.environ.get('PPL_D','1.52')
# [253] D may be a point 'x', an arb ball '[m +/- r]', or an interval 'lo,hi' (arb union).
def _Dparse(s):
    from flint import arb as _a
    if ',' in s:
        lo, hi = s.split(','); return _a(lo).union(_a(hi))
    return _a(s)
_DHI = _D.split(',')[-1]   # mpmath paths: upper endpoint (worst case; monotone increasing in D, see doc 253 §2)

import time, mpmath as mp
from mpmath import iv
t0 = time.time(); iv.dps = 30; mp.mp.dps = 15
nu = iv.mpf(_NU); R0 = iv.mpf(200); a = 1/(2*nu); pi = iv.pi; e = iv.e
c4 = 1/iv.sqrt(4*pi*nu); Cs = pi/iv.sqrt(2)
def up(v): return mp.mpf(v._mpi_[1])
def P(n, v): print(f"{n:44s} [{mp.nstr(mp.mpf(v._mpi_[0]), 9)}, {mp.nstr(up(v), 9)}]")
# ---------------- A1.a  data weight: e <= W^-4 + c_e (1+r)^-3 1{d > sqrt(1+r)-1}
d_min = iv.sqrt(1+R0) - 1
c_e = iv.mpf(2)**iv.mpf(-2.5)*(1 + 3*iv.exp(-2*d_min))          # (1+tanh d)^-5/2 on that set
Mold = iv.mpf('0.315118')                                         # 7c interval value (W^-4 part, upper)
Mex = c_e*2*pi/(1+R0)                                             # int_{r>=R0} c_e (1+r)^-3 (closed form)
M = Mold + Mex
P("c_e", c_e); P("extra mass (closed form)", Mex); P("M_tot' ", M)
X = R0
f_far = iv.sqrt(2)*c4*M; f_near = 1/iv.sqrt(X); f_down = nu*X**iv.mpf(-1.5)
M0 = f_far + f_near + f_down
d_far = (1/(iv.sqrt(nu)*iv.sqrt(2*pi*e)))*(1 + 1/(a*X))*M
d_near = 16/iv.sqrt(2)/iv.sqrt(4*pi)/iv.sqrt(X); d_down = iv.sqrt(nu)/X
M1 = d_far + d_near + d_down
P("7c.1' sup|f0_wp| = M0'", M0); P("7c.1' sup|d_eta f0_wp| = M1'", M1)
# 7c.2 extra: region F and N for c_e(1+r)^-3 data
FW = c_e*iv.sqrt(1+1/R0)/iv.sqrt(2*pi*nu)*4*pi*iv.sqrt(2)/iv.sqrt(1+R0)
beta = a - iv.mpf('0.5'); kap = 2*(iv.sqrt(2)-1)
def diskint(L):
    return 4*pi/3 + iv.sqrt(2*pi/beta)*L + kap*iv.sqrt(pi)*(2*beta)**iv.mpf(-1.5)*iv.log(L) + pi*(iv.sqrt(pi)/2)*beta**iv.mpf(-1.5)
S2 = iv.mpf(0)
for j in range(0, 80):
    S2 += (1+iv.mpf(2)**(j-1)*R0)**(-2)*diskint((1+iv.mpf(2)**j)*R0)
S2 += iv.mpf('1e-20')
NW = 2*c_e*c4*S2
CWold = iv.mpf('2.2434')
CW = CWold + FW + NW
P("7c.2 extra: region F", FW); P("7c.2 extra: region N", NW); P("C_W' = sup_{|x|>=R0} W|u0_wp|", CW)
# data mass along the line x1=R0 for L_f(wp), weighted H for L_d
Lf_wp = M/iv.sqrt(nu)
He = c_e*iv.sqrt(2)*2*pi*2/iv.sqrt(1+R0)
H7 = iv.mpf('0.4050')
P("L_f(wp) = ||f_wp(tau0)||_L1(deta) <=", Lf_wp); P("int sqrt(1+d) e  (H + H_e)", H7 + He)
# ---------------- A1.b  half-plane Oseen-Poisson kernel constants
am = mp.mpf(1)/(2*mp.mpf(_NU)); num = mp.mpf(_NU)
def Kc(t, s):
    r = mp.sqrt(t*t+s*s); return (am*t/mp.pi)*mp.exp(-am*(r-t))*(mp.besselk(1, am*r)*mp.exp(am*r))/r
def Phi(t, s):
    r = mp.sqrt(t*t+s*s); return (am/mp.pi)*mp.exp(-am*(r-t))*(mp.besselk(0, am*r)*mp.exp(am*r))
def slice_int(fun, t, w):
    # integrand even in s; breakpoints scaled to the kernel width
    wd = max(abs(t), mp.mpf('1e-6')); sc = mp.sqrt(num*abs(t)) if t > 0 else 0
    pts = sorted(set([0, wd/10, wd, 4*wd, sc, 3*sc, 10*sc, 30*sc+10*wd, 100*sc+100*wd+5, mp.inf]))
    return 2*mp.quad(lambda s: fun(t, s)*w(t, s), pts)
wsq = lambda t, s: mp.sqrt(1 + mp.sqrt(t*t+s*s) - t)
one = lambda t, s: 1
kc = []; kp = []
for t in [mp.mpf(x) for x in ['1e-3', '0.1', '10', '1000', '1e5']]:
    kc.append((t, slice_int(Kc, t, one), slice_int(Kc, t, wsq)))
for t in [mp.mpf(x) for x in ['-1', '-1e-2', '-1e-4', '1e-6', '1e-4', '1e-2', '0.1', '10', '1e3', '1e5']]:
    kp.append((t, slice_int(Phi, t, wsq)))
print("[Q] Poisson kernel: t, mass (should be 1), kappa_c(t) = int K_c sqrt(1+d):")
for t, m0, m1 in kc: print("     %9s  %.8f  %.8f" % (mp.nstr(t, 3), m0, m1))
kap_c = max(m1 for _, _, m1 in kc)
print("[Q] kappa_Phi(t) = int Phi sqrt(1+d):", ", ".join("%s:%.5f" % (mp.nstr(t, 3), v) for t, v in kp))
kap_P = max(v for _, v in kp)
c2 = 1 + mp.mpf(15)/(8*am*200) + mp.mpf(105)/(128*(am*200)**2)
cf1 = mp.sqrt(2); cf2 = (1+num/200)/mp.sqrt(2*mp.pi)
cp1 = 2; cp2 = c2/mp.sqrt(2*mp.pi*mp.e)
cw1 = mp.sqrt(2)*kap_c; cw2 = mp.sqrt(am/(2*mp.pi))*(1+num)
print("Poisson: sup|f_c| <= max(%.4f S_f, %.5f L_f); sup|phi_c| <= max(%.1f S_phi, %.5f L_f)" % (cf1, cf2, cp1, cp2))
print("Poisson: sup_{H+} W|u_c| <= %.4f T_W + %.4f L_d   (kappa_c* = %.6f)" % (cw1, cw2, kap_c))
print("L_d(wp) <= kappa_Phi* (H+H_e) = %.4f  (kappa_Phi* = %.6f)" % (kap_P*up(H7+He), kap_P))
# ---------------- A2  D1 constants
D1c = iv.sqrt(nu)*iv.sqrt(2*iv.sqrt(pi))            # chi_1
D1c34 = iv.sqrt(nu)*iv.sqrt(iv.sqrt(16*pi/3))       # chi_{3/4}
P("D1 <= (.) ||curl g||_e   [chi_1]", D1c); P("D1 <= (.) ||curl g||_e   [chi_3/4]", D1c34)
P("D1 <= (.) C_RS [product wt (1+r)^-3]", D1c/(1+R0))
# ---------------- A3  nu N f0 : window-L2 (MR constant 1, Plancherel)
def mass2(S): return Cs*iv.mpf('0.4')*S**iv.mpf(-2.5) + c_e**2*pi/2*(1+S)**(-4)
def nA2(xJ, dp): return iv.sqrt(1/nu)*e**iv.mpf(1.5)*xJ**iv.mpf(1.5)*mass2((1-dp)*xJ)
def nB2(xJ, dp): return iv.sqrt(nu)*e**iv.mpf(2.5)*xJ**iv.mpf(2.5)*mass2((1-dp)*xJ)
def nBrs2(xJ, dp): S = (1-dp)*xJ; return iv.sqrt(nu)*e**iv.mpf(2.5)*xJ**iv.mpf(2.5)*pi/2*(1+S)**(-4)
h4 = mp.mpf(3); h5 = max(abs(mp.hermite(5, z/mp.sqrt(2))*2**mp.mpf(-2.5)*mp.exp(-z*z/2)) for z in mp.linspace(0, 6, 3001))
def d11Phi(t, s): return mp.diff(lambda tt: Phi(tt, s), t, 2)
def heat(t, s): return mp.exp(-s*s/(4*num*t))/mp.sqrt(4*mp.pi*num*t)
dl = max(abs(d11Phi(mp.mpf(T), mp.mpf(S)))/abs(mp.diff(lambda tt: heat(tt, mp.mpf(S)), mp.mpf(T), 2)) - 1
         for T, S in [(40, 0), (100, 0), (300, 0)])
delta = mp.mpf('0.01')
print("[Q] exact/heat d11 ratio - 1 at t=40,100,300 (s=0): %.2e  (use delta = 0.01)" % dl)
Mf = up(M); sq = mp.sqrt
def nAf(dp): return (1+delta)*sq(num)*mp.mpf(0.75)*dp**mp.mpf(-2.5)/sq(4*mp.pi)*Mf/200*sq(2*sq(2*mp.pi))
def nBf(dp): return (1+delta)*sq(num)*2**mp.mpf(-2.5)/sq(4*mp.pi)*dp**(-3)*h5*Mf/200*sq(2*sq(mp.pi))
bestA = min((up(iv.sqrt(nA2(R0, iv.mpf(k)/100))) + nAf(mp.mpf(k)/100), k) for k in range(3, 91))
bestB = min((up(iv.sqrt(nB2(R0, iv.mpf(k)/100))) + nBf(mp.mpf(k)/100), k) for k in range(3, 91))
nA, kA = bestA; nB, kB = bestB
dA, dB = iv.mpf(kA)/100, iv.mpf(kB)/100
nA_near = iv.sqrt(nA2(R0, dA)); nB_near = iv.sqrt(nB2(R0, dB)); nB_rs = iv.sqrt(nBrs2(R0, dB))
nA_far = nAf(mp.mpf(kA)/100); nB_far = nBf(mp.mpf(kB)/100)
print("near/far split delta' = %.2f (A), %.2f (B)" % (kA/100, kB/100))
P("n_A near (window-L2 chi_1/2 nu N f0), x_J=R0", nA_near); print("  n_A far %.2e  -> n_A = %.5f ||g||" % (nA_far, nA))
P("n_B near (chi<=1, nu N_phi phi0) / ||curl||_e", nB_near); print("  n_B far %.2e (h5=%.4f) -> n_B = %.5f" % (nB_far, h5, nB))
P("n_B near, RS product weight / C_RS", nB_rs)
# ---------------- A3  Gaussian multiplier constants [Q]
import sympy as sp
E = sp.symbols('eta', real=True); G = sp.exp(-E**2/4)
d = lambda f: sp.diff(f, E)
DG = (E**2/4)*G; DGp = -(E/2)*d(d(G))
m1 = (E/2)*(d(G)/2 + (E/2)*d(d(G))) + E*d(G)
m2 = (E/2)*(d(d(G))/2 + (E/2)*d(d(d(G)))) + E*d(d(G))
lam = lambda f: sp.lambdify(E, f, 'mpmath')
def Hn(f):  g = lam(f); return sq(mp.quad(lambda x: g(x)**2*mp.exp(x*x/4), [-mp.inf, 0, mp.inf]))
def sb(f, b):
    g = lam(f); return max(abs(g(x))*mp.exp(x*x/8*(1+b)) for x in mp.linspace(0, 20, 1001))*mp.mpf('1.0005')
def cI(f):
    g = lam(f); return sq(mp.quad(lambda x: g(x)**2*mp.exp(x*x/4)*sq(2*mp.pi)*mp.erfi(abs(x)/(2*sq(2))), [-mp.inf, 0, mp.inf]))
Gp, Gpp = d(G), d(d(G))
cIGp, cIGpp, cIDGpp = cI(Gp), cI(Gpp), cI(d(DGp))
print("[Q] c_I(G')=%.4f c_I(G'')=%.4f c_I((DG')')=%.4f" % (cIGp, cIGpp, cIDGpp))
# ---- window inputs (|J| = 1), units ||g|| = ||curl g||_e = 1
m0 = up(M0); mm1 = up(M1); sg = 1/sq(200); I2 = 2*sq(2*mp.pi)
def AL(L, n):
    return mm1**2*I2 + 2*(L*(mm1**2*I2 + 2*mm1*sg) + (sg*sq(I2*L) + sq(L)*n)**2/2 + mp.mpf('1.1195')*mm1*L*n)
eps0 = mp.mpf(_DHI)/mp.sqrt(4*mp.pi*mp.mpf(_NU))/sq(200)
aG, gG = mp.mpf('0.533'), mp.mpf('0.9078'); rr = (1-aG)*gG
D1 = up(D1c); D134 = up(D1c34)
Ksup = mm1*mp.mpf('1.6306') + 2*m0*mp.mpf('2.1050') + (mm1*mp.mpf('1.8828') + m0*mp.mpf('4.2101'))/2
for lab, n_a, n_b, dd in [("7a (no nuN, D1=0, 7c'-M0/M1)", 0, 0, 0), ("+D1 (curl hyp)", 0, 0, 1), ("+D1 +nuN f0 (A3)", nA, nB, 1)]:
    A1, A2 = AL(1, n_a), AL(2, n_a*sq(2))
    S1 = sq(2)*(dd*D1 + n_b)
    B = 2*(A1 + mp.mpf('1.2131')*A2 + S1**2/2 + sq(mp.mpf('0.7358')*A2)*S1)
    lead = n_b + cIGpp*n_a
    Wwin = (sq(B) + sq(mp.mpf('0.7358')*A1) + Ksup + lead)**2
    print("%-34s A1=%.3f A2=%.3f B=%.2f Ksup=%.3f lead=%.3f W=%.2f D_f0=%.4f supQ^1/2=%.3f" %
          (lab, A1, A2, B, Ksup, lead, Wwin, eps0*sq(Wwin), eps0*sq(Wwin/((1-aG)*(1-mp.e**(-rr))))))
# ---- commutator [N,T0] (phi level), Step B at b = 3/4
A1, A2 = AL(1, nA), AL(2, nA*sq(2)); Sb = sq(2)*(D134 + nB)
B34 = 2*(A1 + mp.mpf('1.4479')*A2 + Sb**2/2 + sq(mp.mpf('0.8277')*A2)*Sb)
Xf = sq(A1) + (m0/2 + sg)*sq(I2) + nA
Xp = sq(B34) + mm1*mp.mpf('2.0232') + D134 + nB
tw = 2*mm1
Cphi = (2*sb(d(DG), .5)*Xf + 2*sb(DG, .75)*Xp + Hn(DG)*mm1
        + Hn(d(m1))*m0 + Hn(m1)*mm1
        + 2*(Hn(d(DGp))*tw + Hn(E*d(DGp))*sg + cIDGpp*nA) + 2*sb(DGp, .5)*Xf + Hn(DGp)*m0
        + Hn(E*d(m2))*m0 + Hn(m2)*m0
        + (mp.mpf(3)/4*m0 + sg)*Hn(E*Gpp) + tw*Hn(Gpp) + cIGpp*nA + mp.mpf(5)/4*Hn(Gp)*m0 + sb(Gp, .5)*Xf)
print("Step B (b=3/4): B34=%.2f  X_f=%.3f  X_phi=%.3f  Comm_phi=%.2f  -> eps0 (nu/R0) Comm_phi = %.2e" %
      (B34, Xf, Xp, Cphi, eps0*num/200*Cphi))
print("f_c nuN (trace H^3): window-L2 <= %.2e ||f_tau'''|| + %.2e ||f_tau||_{H^3/2}" %
      (sq(sq(2)/2*num**2/200**2), sq(sq(2)*mp.mpf('0.2350')*num**2/200**2)))
print("total %.1f s" % (time.time()-t0))
