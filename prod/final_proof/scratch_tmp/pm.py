import numpy as np, gal_newton as gn, gal_core as gc
S='6,10,136,10,G8:2:24:3:48:4,Z8.0:96'
x=gn.load_checkpoint('/tmp/Lm136_seed.npz')[0]; r=gc.residual(x,S); C=gc._core_for(S); K,M=C.K,C.M
a=abs(np.asarray(C.zone.unpack(np.asarray(r[:-1])))); mm=np.arange(-M,M+1)
print('per m:',' '.join('%d:%.1e'%(m,np.sqrt((a[:,mm==m]**2).sum()+(a[:,mm==-m]**2).sum())) for m in (100,127,128,129,130,131,136)))
