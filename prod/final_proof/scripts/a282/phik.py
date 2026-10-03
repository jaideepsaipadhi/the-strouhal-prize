# 282: rigorous phi->k factor  kappa(eps) = 1 + eps(C_L + eps l)/(1 - eps C_L),  l = lk/(1 - eps0 T)   (w-weight, arb)
# from the r8c CLOSED inequality  ||eps L T0 phi||_w <= eps(C_L + eps l)/(1 - eps C_L) ||L k||_w   (A_ROUND4 l.101-105; agrp_r8c l.249),
# hence ||L phi||_w <= kappa ||L k||_w, so c_0^phi <= kappa/g, c_d^phi <= kappa*s1g (phi flux-free, odd).
# PPL_D may be an interval 'lo,hi' (arb union): then kappa is enclosed over the whole range (Lemma M, extended).
# Run: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=0.001,1.47 R0V=300 python3 phik.py
import os, io, contextlib, types
from flint import arb, ctx
ctx.prec = 120
M = types.ModuleType('r8c'); M.__file__ = '/root/cyl/prod/re65/agrp_r8c_Dint.py'
src = open(M.__file__).read(); assert 'R0 = arb(200)' in src
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src.replace('R0 = arb(200)', 'R0 = arb(_os.environ.get("R0V","200"))'), M.__file__, 'exec'), M.__dict__)
o = M.config('0.98', float(os.environ.get('RC', '7')), verbose=False)
T, CL, lk, g = o['TbW'], o['CLW'], M.leakc*M.lT1*o['lfac'], o['g']
e0 = M.e0; l = lk/(1-e0*T)
assert (1-e0*CL) > 0 and (1-e0*T) > 0
kap = 1 + e0*(CL+e0*l)/(1-e0*CL)
s1g = (1/g+1/g**2).sqrt()
f = lambda x: '%.6f' % float(arb(x.upper()).mid())
print('R0 %s D %s | eps0 %s  C_L^w %s  T^w %s  lk %s  g %s | kappa <= %s | c_0^phi <= %s (pure 1/g %s) | c_d^phi <= %s (pure %s)'
      % (os.environ['R0V'], os.environ['PPL_D'], e0, f(CL), f(T), f(lk), f(g), f(kap), f(kap/g), f(1/g), f(kap*s1g), f(s1g)))
