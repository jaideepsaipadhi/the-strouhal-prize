import numpy as np
nu=.04;NT=1024;th=2*np.pi*np.arange(NT)/NT;s=np.linspace(-1,1,9);dr=.5*np.cos(np.pi*np.arange(9)/8)[::-1]
def load(d): return np.load('/tmp/%s/w.npz'%d,allow_pickle=True),np.load('/tmp/%s/wgrid.npz'%d)
def ev(d,key):
    Z,g=load(d);s1,first,last,XE,NE=Z['s1'],Z['first'],Z['last'],Z['XE'],int(Z['NE']);ne=NE+1;F=Z[key].reshape(-1,ne);Ph=g['Phi1'].reshape(-1,ne)[:,0];BM=float(Z['EMAP']);EM=float(Z['EM']);te=Z['te'];out=np.zeros((9,NT),complex)
    for i in range(9):
        x,y=(48+dr[i])*np.cos(th),(48+dr[i])*np.sin(th)
        for j in np.where((x>36)&(abs(y)/np.sqrt(nu*np.maximum(x,1))<7.95))[0]:
            q=min(max(np.searchsorted(XE,x[j])-1,0),len(XE)-1);ix=np.arange(first[q],last[q]+1);sd=s1[ix];N=len(ix)-1;t=2*(np.log(x[j]/36)-sd[0])/(sd[-1]-sd[0])-1;tn=-np.cos(np.pi*np.arange(N+1)/N);w=np.r_[.5,np.ones(N-1),.5]*(-1.)**np.arange(N+1);dd=t-tn;dd[abs(dd)<1e-13]=1e-13;a=w/dd;a/=a.sum()
            et=y[j]/np.sqrt(nu*x[j]);tq=np.arcsinh(et*np.sinh(BM)/EM)/BM if BM>0 else et/EM;w2=np.r_[.5,np.ones(NE-1),.5]*(-1.)**np.arange(NE+1);d2=tq-te;d2[abs(d2)<1e-13]=1e-13;b=w2/d2;b/=b.sum();out[i,j]=(a@F[ix]@b)*np.exp(1j*(a@Ph[ix]))
    return out
for key in ('ps1','a1'):
    A,B=ev('cplB_b20',key),ev('cplB_b22',key);D=B-A;V=np.polynomial.chebyshev.chebfit(dr/.5,D,8);d1=np.polynomial.chebyshev.chebval(0,np.polynomial.chebyshev.chebder(V))/.5
    print(key,'max diff %.1e at theta %.3f ; max d/dr diff %.1e'%(abs(D).max(),th[abs(D).max(0).argmax()],abs(d1).max()));o=np.argsort(-abs(d1))[:14];print('  largest d/dr at theta, eta:',[(round((th[j]+np.pi)%(2*np.pi)-np.pi,3),round(48*np.sin(th[j])/np.sqrt(nu*48*np.cos(th[j])),2),'%.1e'%abs(d1[j])) for j in o])
