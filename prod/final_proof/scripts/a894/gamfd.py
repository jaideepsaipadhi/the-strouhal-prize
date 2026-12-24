import numpy as np,sys
T,eps,X=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]);M=272;am=np.maximum(abs(np.arange(-M,M+1)),1);a,b=np.load('/tmp/cpl7/g.npz'),np.load('/tmp/cpl%s/g.npz'%T);d=[(b[n]-a[n])/eps/X for n in('gA','gB')]
print('Gamma on mode %s (unit X-norm): gain-weighted gA %.3f gB %.3f ; unweighted %.2e %.2e'%(T,np.linalg.norm(d[0]*10/am),np.linalg.norm(d[1]*2600/am),np.linalg.norm(d[0]),np.linalg.norm(d[1])))
for k in range(3): print(' k=%d gA'%k,' '.join('%.0e'%abs(d[0][10+k,M+m]) for m in (0,1,2,3,5,8,16,40)),' gB',' '.join('%.0e'%abs(d[1][10+k,M+m]) for m in (0,1,2,3,5,8,16,40)))
np.savez('/tmp/gamma_%s.npz'%T,gA=d[0],gB=d[1])
