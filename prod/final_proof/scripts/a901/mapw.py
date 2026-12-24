import numpy as np,sys
L0=[]
def load(p):
    z=np.load(p,allow_pickle=True);ne=len(z['eta']);xf=z['xf'].reshape(-1,ne)[:,0];s=np.array(z['s1']).ravel();s=s if len(s)==len(xf) else s.reshape(-1,ne)[:,0];L0.append((xf,s));F={k:z[k].reshape(-1,ne) for k in ('phi','Wv','a1','ps1','a2','ps2','a3','ps3')};return xf,z['eta'],F,np.array(z['XE'],float)
def bary(xn,xe):
    n=len(xn);w=np.array([1/np.prod((xn[j]-np.delete(xn,j))*4/(xn.max()-xn.min())) for j in range(n)]);d=xe[:,None]-xn[None];ex=np.abs(d)<1e-13;d[ex]=1;M=w/d;M/=M.sum(1,keepdims=True);r=ex.any(1);M[r]=ex[r];return M
def ev(L,d,xs,es):
    xf,eta,F,XE=L;s=np.where(np.isfinite(xf))[0]
    # domain nodes: rows between XE[d], XE[d+1]; duplicated interface rows
    a=np.where(abs(xf-XE[d])<1e-9)[0][-1];b=np.where(abs(xf-XE[d+1])<1e-9)[0][0];A,B=bary(np.log(xf[a:b+1]),np.log(xs)),bary(eta,es);return {k:A@F[k][a:b+1]@B.T for k in F}
P=[load('/tmp/cplH_%s/w.npz'%n) for n in ('a16','a20','a22')];XE=P[0][3];print('XE',XE);es=np.linspace(-7.9,7.9,60)
print('max over domain |16-22| , |20-22|')
for d in range(min(len(XE)-1,20)):
    xs=np.linspace(XE[d],XE[d+1],23)[1:-1];v=[ev(L,d,xs,es) for L in P]
    print('[%5.0f,%5.0f]'%(XE[d],XE[d+1]),' '.join('%s %.0e %.0e |'%(k,abs(v[0][k]-v[2][k]).max(),abs(v[1][k]-v[2][k]).max()) for k in v[0]))
