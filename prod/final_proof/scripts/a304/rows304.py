# 304: level-3 rows (route (c) of 303), python-flint arb.  Run:
#   OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 rows304.py
# Energy X^2 = ||w||_w^2, w = Lk, L = d^2 + (eta/2)d + 1 (pure OU, r8c weight w = e^{2m}, R = 7, lam0 = 0.98).
# Proved identities used (304 sections 1-2):
#  (P)  <L f, w>_w = -<f',w'>_w + <2s f', w>_{w,tail} + <f, w>_w            (IBP; e^{2m} is C^0, no point terms)
#  (W)  ||w'||_w^2 <= Q(w) + ||w||_w^2                                          (tail term <2s w',w> <= 0)
#  (E)  ||u''||^2 + int_tail eta s u'^2 e^{2m} <= ||Lu - u||^2 + ||u'||^2/2     (any odd decaying u)
#  (K)  L T~ phi = T~ psi - T~ phi/2 + 2 B~ phi,  psi = L phi                    (agrp_phi identity, sympy-checked there)
import os, sys, io, contextlib, types
from flint import arb, acb, ctx
ctx.prec = 120
M = types.ModuleType('r8c'); M.__file__ = '/root/cyl/prod/re65/agrp_r8c_Dint.py'
src = open(M.__file__).read().replace('R0 = arb(200)', 'R0 = arb(_os.environ.get("R0V","300"))')
sys_argv = sys.argv; sys.argv = [sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, M.__file__, 'exec'), M.__dict__)
sys.argv = sys_argv
up = lambda x: float(arb(x.upper()).mid())
o = M.config('0.98', 7, verbose=False)
g = arb(o['g'].lower()); gform = arb(o['gform'].lower()); R = o['R']; c = o['c']
e0 = M.e0; nu = M.nu; R0 = M.R0; T = o['TbW']; CL = o['CLW']; Z = o['ZbW']
lk = M.leakc*M.lT1*o['lfac']; l_ = lk/(1-e0*T)
kap = 1 + e0*(CL + e0*l_)/(1 - e0*CL)                    # 282 Lemma K: ||L phi|| <= kap ||L k||
s1g = (1/g + 1/g**2).sqrt()
Cmax = o['C1z'] if o['C1z'] > o['C2z'] else o['C2z']
G, G1, G2, G3, E4 = M.G, M.G1, M.G2, M.G3, M.E4
G4 = lambda z: (z**4/16 - 3*z*z/4 + arb(3)/4)*G(z)       # G''''
Gs = [G, G1, G2, G3, G4]
def Hfull(f): return arb(2).sqrt()*M.Hh(f)               # full-line H-norm >= w-norm (w <= e^{eta^2/4})
def supall(f): return M.supabs(f, 0, 40, 2000) + arb(0, arb(10)**-30)   # |G^(j)| on [40,inf) < e^{-390}
s_ = lambda z: (z*z/16 - c).sqrt()
def suptail(f): return M.supabs(lambda z: 2*s_(z)*f(z), R, 40, 2000) + arb(0, arb(10)**-30)
J0 = (M.Gm(R) + o['JR'])                                  # int_0^inf 1/w
dJ = (J0/2).sqrt()                                        # |d^{-1}y(eta)| <= dJ ||y||_w (y odd);  |Phi_y| <= |eta| dJ ||y||
# coefficient tables
sG = [supall(f) for f in Gs]; tG = [suptail(f) for f in Gs]
nG = [Hfull(f) for f in Gs]; neG = [Hfull(lambda z, f=f: z*f(z)) for f in Gs]
def tailnorm(f): return arb(2).sqrt()*M.Hh(lambda z: z/2*f(z), R, 40)   # ||2s f||_{w,tail} <= ||(eta/2) f||_{H,tail}
tnG = [tailnorm(f) for f in Gs]; tneG = [tailnorm(lambda z, f=f: z*f(z)) for f in Gs]
# ---------- readouts in units of sqrt(Q(w)) ----------
cw = (1 + 1/g).sqrt()                       # ||w'|| <= cw sqrt Q
iw = 1/g.sqrt()                             # ||w||  <= iw sqrt Q
B = kap*iw                                  # ||psi|| <= kap ||w||
p0 = B/g; p1 = s1g*B                        # ||phi||, ||phi'||   (gap on phi: odd, flux-free)
p2 = ((1 + 1/g)**2 + p1**2/(2*B**2)).sqrt()*B   # (E) with u = phi: ||phi''||^2 <= ||psi - phi||^2 + ||phi'||^2/2
# ---------- T~y, B~y, Z phi pieces: returns (norm, deriv-norm, tail 2s*deriv) as linear forms in (|y|,|y'|,|y''|) ----------
def Tt(y0, y1):    # T~y = G y - G'' Phi_y ; (T~y)' = G'y + G y' - G''' Phi_y - G'' d^{-1}y
    n = sG[0]*y0 + neG[2]*dJ*y0
    d = sG[1]*y0 + sG[0]*y1 + neG[3]*dJ*y0 + nG[2]*dJ*y0
    t = tG[1]*y0 + tG[0]*y1 + tneG[3]*dJ*y0 + tnG[2]*dJ*y0
    return n, d, t
def Bt(y0, y1, y2):  # B~y = G'y' - G''' d^{-1}y ; (B~y)' = G''y' + G'y'' - G'''' d^{-1}y - G''' y
    n = sG[1]*y1 + nG[3]*dJ*y0
    d = sG[2]*y1 + sG[1]*y2 + nG[4]*dJ*y0 + sG[3]*y0
    t = tG[2]*y1 + tG[1]*y2 + tnG[4]*dJ*y0 + tG[3]*y0
    return n, d, t
def Zt(y0, y1):    # Z y = -G y/2 - G'' Phi/2 - G' d^{-1}y ; (Zy)' = -3/2 G'y - G y'/2 - G''' Phi/2 - 3/2 G'' d^{-1}y
    n = sG[0]*y0/2 + neG[2]*dJ*y0/2 + nG[1]*dJ*y0
    d = 3*sG[1]*y0/2 + sG[0]*y1/2 + neG[3]*dJ*y0/2 + 3*nG[2]*dJ*y0/2
    t = 3*tG[1]*y0/2 + tG[0]*y1/2 + tneG[3]*dJ*y0/2 + 3*tnG[2]*dJ*y0/2
    return n, d, t
# K psi = T~psi - T~phi/2 + 2 B~phi.  psi' enters only via G psi' (coefficient sup|G| = 1): Neumann for A = ||psi'||.
def Kforms(A):
    a = Tt(B, A); b = Tt(p0, p1); cc = Bt(p0, p1, p2)
    return [a[i] + b[i]/2 + 2*cc[i] for i in range(3)]
# A <= cw + e0 * ||(K psi)'||  (A appears linearly with coefficient sG[0])
d_noA = Kforms(arb(0))[1]
A = (cw + e0*d_noA)/(1 - e0*sG[0])
Kn, Kd, Kt = Kforms(A)
Zn, Zd, Zt_ = Zt(p0, p1)
def N3(n, d, t): return cw*d + (n + t)*iw          # (P)+(W): |<L f,w>| <= N3 * sqrt(Q(w))  per unit sqrt Q(w)
a3K = e0*N3(Kn, Kd, Kt); a3Z = e0*N3(Zn, Zd, Zt_)
# ---------- nu d_x^2 at level 3: -(2nu/x) d_eta^2 (D+p)k paired with w ----------
gs = arb('1.328237'); sgs = arb('1.744216')        # 288 Lemma F: ||k|| <= (1/g*) X, ||k'|| <= s1g* X  (static)
k0 = gs*iw; k1 = sgs*iw                             # per sqrt Q(w) (X <= iw sqrt Q)
k2 = ((iw + k0)**2 + k1**2/2).sqrt()                # (E), u = k
k3 = ((cw + 3*k1/2)**2 + k2**2/2).sqrt()            # (E), u = k':  L(k') - k' = w' - (3/2)k'
ek2 = (cw + 3*k1/2) + k3                            # ||(eta/2) k''|| <= ||Lu-u|| + ||u''||
Pd = e0*(Kd + Zd)                                   # ||(Pk)'|| (AG part; M part OPEN), per sqrt Q
p = 1
dD = cw + Pd + (arb(1)/2 + p)*k1 + ek2              # ||d_eta (D+p) k|| per sqrt Q  (+ ||S'|| to the source row)
d3 = 2*(nu/R0)*dD*(cw + 2*(R/4)*iw)
aC = Cmax/gform
a3 = aC + a3K + a3Z + d3
print('R0 %s D %s | e0 %.6f g %.6f gform %.6f kap %.6f | CL^w %.5f T^w %.5f Z^w %.5f' % (os.environ.get('R0V'), os.environ.get('PPL_D'), up(e0), float(g.mid()), float(gform.mid()), up(kap), up(CL), up(T), up(Z)))
print('sup|G^(j)| j=0..4:', ['%.5f' % up(x) for x in sG]); print('tail sup|2s G^(j)|:', ['%.3e' % up(x) for x in tG])
print('||G^(j)||_H:', ['%.5f' % up(x) for x in nG], ' ||eta G^(j)||_H:', ['%.5f' % up(x) for x in neG], ' dJ %.5f' % up(dJ))
print('readouts per sqrt Q(w): cw %.5f iw %.5f ||psi|| %.5f ||psi\'|| A %.5f ||phi|| %.5f ||phi\'|| %.5f ||phi\'\'|| %.5f' % tuple(up(x) for x in (cw, iw, B, A, p0, p1, p2)))
print('K-row: |f|,|f\'|,tail = %.5f %.5f %.3e  -> a3_conv(e0) = %.5f' % (up(Kn), up(Kd), up(Kt), up(a3K)))
print('Z-row: |f|,|f\'|,tail = %.5f %.5f %.3e  -> a3_Z(e0)    = %.5f' % (up(Zn), up(Zd), up(Zt_), up(a3Z)))
print('nu-row: k-readouts k0 %.4f k1 %.4f k2 %.4f k3 %.4f |(eta/2)k\'\'| %.4f ; |d(D+p)k| %.4f -> d3 = %.3e ; Cmax/gform = %.3e' % tuple(up(x) for x in (k0, k1, k2, k3, ek2, dD, d3, aC)))
print('a3(tau0) [AG + nu, M rows OPEN] = %.5f   (margin for M rows: %.5f)' % (up(a3), 1 - up(a3)))
# eps-profile: a3_AG(eps) for the Gronwall (A, kap depend on eps; recompute exactly)
def a3_of(ee):
    global A
    kk = 1 + ee*(CL + ee*l_)/(1 - ee*CL); Bq = kk*iw; q0 = Bq/g; q1 = s1g*Bq; q2 = ((1 + 1/g)**2 + q1**2/(2*Bq**2)).sqrt()*Bq
    def KF(Aq):
        a = Tt(Bq, Aq); b = Tt(q0, q1); cc = Bt(q0, q1, q2); return [a[i] + b[i]/2 + 2*cc[i] for i in range(3)]
    Aq = (cw + ee*KF(arb(0))[1])/(1 - ee*sG[0]); kn, kd, kt = KF(Aq); zn, zd, zt = Zt(q0, q1)
    return ee*(N3(kn, kd, kt) + N3(zn, zd, zt))
for fr in ['1', '0.75', '0.5', '0.25']:
    print('  eps = %s e0: a3_AG = %.5f' % (fr, up(a3_of(e0*arb(fr)))))
# ---------- item 6: Lemma 300 with level-3 readouts: N1/N0 = g s1g (independent of sup X) ----------
eb = arb('4.85'); pi = arb.pi()
kG = (8*pi)**arb(-0.25); kGp = (2*pi)**arb(0.25)/(4*pi.sqrt())
duh = kG + kG*arb(4)/3*(pi**2/18) + kGp*8*(pi/6)
def supdr(L, N=3000):
    s = arb(0)
    for i in range(N):
        e = L + arb(3)*arb(i).union(arb(i+1))/N
        v = (e/2)*(pi/6)*abs((pi*(e-L)/3).sin())
        if v.upper() > s.upper(): s = arb(v.upper())
    return s
cmv = (duh + kG*arb(4)/3*supdr(eb))*arb(1.25).exp()
rat = g*s1g                                         # N1/N0 = (s1g Lam)/(Lam/g)
cag = (-(eb*eb)/8).exp()*rat.sqrt()
print('item 6: N1/N0 = g*s1g = %.5f (Lemma 300 tolerates 3.2e4); C_ag = %.6f, C_mv(4.85) = %.5f, C_ag/C_mv = %.6f' % (up(rat), up(cag), up(cmv), up(cag/cmv)))
