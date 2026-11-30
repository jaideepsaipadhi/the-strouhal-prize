import numpy as np, sys, os
exec(open('cert.py').read().split("# estimate sigma_min")[0])
A=abs(Bw); n1=A.sum(0).max(); ninf=A.sum(1).max(); eps=2**-53
# each entry: product of <=4 float ops (weights, stencil coeff, base-flow value, scaling) -> relative error <= 8 eps (generous)
dB=8*eps*np.sqrt(n1*ninf)
print('k=%d  || |B_w| ||_1=%.3e  ||_inf=%.3e  -> ||Delta B||_2 <= %.3e'%(k,n1,ninf,dB))
