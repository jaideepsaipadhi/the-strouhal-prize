"""usage: mixg.py OUT in1 out1 in2 out2 ... : Anderson mix of closure data; weights = measured gains (895): gA ~ 10/|m|, gB ~ 2.6e3/|m|.  Prints residual sizes."""
import sys,numpy as np
o,f=sys.argv[1],sys.argv[2:];K,M=10,240
def ld(p):
    z=np.load(p);k,m=int(z['K']),int(z['M']);a=[]
    for n in ('gA','gB'): c=np.zeros((2*K+1,2*M+1),complex);q=min(m,M);c[K-min(k,K):K+min(k,K)+1,M-q:M+q+1]=z[n][:, m-q:m+q+1] if k<=K else z[n][k-K:k+K+1,m-q:m+q+1];a.append(c)
    return np.array(a),float(z['Om']),float(z['D'])
X=[ld(p) for p in f[0::2]];Y=[ld(p) for p in f[1::2]];am=np.maximum(abs(np.arange(-M,M+1)),1);w=np.stack([np.tile(10/am,(2*K+1,1)),np.tile(2.6e3/am,(2*K+1,1))]);R=[(y[0]-x[0]) for x,y in zip(X,Y)];n=lambda r:np.linalg.norm(r*w)
for i,r in enumerate(R): print('round %d: weighted residual %.3e  (gA part %.2e, gB part %.2e)'%(i,n(r),np.linalg.norm(r[0]*w[0]),np.linalg.norm(r[1]*w[1])))
h=len(R);G=Y[-1][0];al=[]
if h>1:
    v=lambda r:np.concatenate([(r*w).real.ravel(),(r*w).imag.ravel()]);dR=np.array([v(R[i]-R[-1]) for i in range(h-1)]).T;al=np.linalg.lstsq(dR,-v(R[-1]),rcond=1e-3)[0];G=Y[-1][0]+sum(a*(Y[i][0]-Y[-1][0]) for i,a in enumerate(al));print('mix',np.round(al,3),'predicted residual %.3e'%np.linalg.norm(v(R[-1])+dR@al))
np.savez(o,gA=G[0],gB=G[1],K=K,M=M,Om=Y[-1][1],D=Y[-1][2])
