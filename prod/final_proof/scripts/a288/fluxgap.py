# 288: flux-gap repair of d2 (arb).  L = L_phi (pure OU, agrp_phi l.8): L_phi G' = 0 (flux mode, eigenvalue 0).
# k = (I - eps T0) phi, phi odd flux-free.  Split k = k_perp + alpha G', alpha = f(k)/f(G'), f(v) = int_R eta v.
#   L k_perp = L k exactly  =>  ||k_perp'|| <= s1g ||Lk||, ||k_perp|| <= ||Lk||/g   (gap on odd flux-free class)
#   f(k) = -eps f(T0 phi);  |f(v)| <= 2 sqrt(psn) ||v||_w (half-line, psn = int_0^inf eta^2/w);  f(G') = -2 sqrt(pi)
#   ||T0 phi|| <= T^w ||phi||_w <= T^w (kappa/g) ||Lk||   (282 Lemma K)
#   => |alpha| <= ahat ||Lk||, ahat = eps0 T^w kappa sqrt(psn)/(g sqrt(pi))
#   ||k'|| <= (s1g + ahat ||G''||_w) ||Lk||,  ||k|| <= (1/g + ahat ||G'||_w) ||Lk||.
# Prints the repaired constants and d2 = 2(nu/R0)((1+a_g) + s1g* + 1/g*)^2/g.
# Run: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=0.001,1.47 R0V=300 python3 fluxgap.py
import os, io, contextlib, types
from flint import arb, ctx
ctx.prec = 120
M = types.ModuleType('r8c'); M.__file__ = '/root/cyl/prod/re65/agrp_r8c_Dint.py'
src = open(M.__file__).read(); assert 'R0 = arb(200)' in src
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src.replace('R0 = arb(200)', 'R0 = arb(_os.environ.get("R0V","200"))'), M.__file__, 'exec'), M.__dict__)
o = M.config('0.98', float(os.environ.get('RC', '7')), verbose=False)
T, CL, Z, lk, g, R = o['TbW'], o['CLW'], o['ZbW'], M.leakc*M.lT1*o['lfac'], o['g'], o['R']
e0 = M.e0; nu = M.nu; R0 = M.R0; l = lk/(1-e0*T)
kap = 1 + e0*(CL+e0*l)/(1-e0*CL)
s1g = (1/g+1/g**2).sqrt()
psn = M.I2(R) + o['J2R']
# w-weight half-line norms of G', G'' (core e^{eta^2/4} on [0,R], exact w beyond R via outer-type integral)
lam0 = arb('0.98'); c = lam0 + arb(3)/4
Fm = lambda t: ((t/2)*(t*t - 16*c).sqrt() - 8*c*(t + (t*t - 16*c).sqrt()).log())/4
wex = lambda z: (2*(R*R/8 + (z*z - R*R)/8 - (Fm(z) - Fm(R)))).exp()
outer = lambda f: M.integ(lambda z: f(z)*wex(z), R, R+30) + arb(0, arb(10)**-40)
nG1 = (M.Hh(M.G1, 0, R)**2 + outer(lambda z: M.G1(z)**2)).sqrt()
nG2 = (M.Hh(M.G2, 0, R)**2 + outer(lambda z: M.G2(z)**2)).sqrt()
ahat = e0*T*kap*psn.sqrt()/(g*M.spi)
s1gs = s1g + ahat*nG2; ig = 1/g; igs = ig + ahat*nG1
ag0 = e0*((CL+e0*l)/(1-e0*CL)+Z/(g*(1-e0*T)))
d2o = 2*(nu/R0)*((1+ag0)+s1g+ig)**2/g; d2n = 2*(nu/R0)*((1+ag0)+s1gs+igs)**2/g
f = lambda x: '%.6f' % float(arb(x.upper()).mid())
print('R0 %s D %s | eps0 %s kappa %s psn %s ||G\'||_w %s ||G\'\'||_w %s | ahat %s | s1g %s -> %s | 1/g %s -> %s | d2 %s -> %s | D2FAC %s'
      % (os.environ['R0V'], os.environ['PPL_D'], f(e0), f(kap), f(psn), f(nG1), f(nG2), f(ahat), f(s1g), f(s1gs), f(ig), f(igs), f(d2o), f(d2n), f(d2n/d2o)))
