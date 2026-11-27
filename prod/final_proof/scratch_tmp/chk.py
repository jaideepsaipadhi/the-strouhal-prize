import os, sys, numpy as np, scipy.linalg as sla
__file__ = '/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ5.py'
sys.argv = ['integ5.py', '/tmp/R48_1/orbit.npz', '6,10,128,10,G8:2:24:3,Z8:96', 'none']
src = open('integ5.py').read().split("if __name__ == '__main__':")[0]
exec(compile(src, 'integ5.py', 'exec'))
for m in (1, 2, 5, 20, 60):
    T_, Mr, Ar = TT[m]; ev = sla.eigvals(-nu * Ar, Mr); print('m=%d  max Re(lambda) of -nu A_eff (viscous part) = %.3e ; min %.3e' % (m, ev.real.max(), ev.real.min()))
