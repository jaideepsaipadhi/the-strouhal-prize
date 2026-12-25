"""907: read the outer (wake-strip) solution s7: mean flow U, its derivatives, and the street amplitudes at stations x in [36,2000]."""
import os,numpy as np
_h=os.path.dirname(os.path.abspath(__file__));_f=_h+'/../../data/session_894/coupling/s7_w.npz';z=np.load(_f);nu=.04;Om=.383160401
os.environ.update(INFLOW='1',OMEGA=repr(Om),X0='36',XE=','.join(repr(float(v)) for v in z['XE']),ND='20',NDL='20',NE='40',EM='8',KW='6')
_src=open(_h+'/../a412/w_s3.py').read().split("if os.environ.get('GRID_ONLY')")[0].replace('__file__','_h+"/../a412/w_s3.py"');G={'_h':_h};exec(_src,G)
Dx,Dy,xf,yv,ef,ns,ne,fin=G['Dx'],G['Dy'],G['xf'],G['yv'],G['ef'],G['ns'],G['ne'],G['fin'];Phi1=z['Phi1']
sh=lambda v:np.asarray(v).reshape(ns,ne)
X=sh(xf)[:,0];Y=sh(yv);E=sh(ef);phi=z['phi']
U1=1+sh(Dy@phi);U2=-sh(Dx@phi);W=sh(z['Wv']/np.where(fin,xf,1))
def wave(k):                                       # complex amplitude fields psi_k, om_k = a e^{i Phi_k}: return u1,u2 amplitudes (phase factored)
    p=z['ps%d'%k];dP=np.zeros_like(p);q=np.exp(1j*k*Phi1);f=p*q
    return sh(Dy@p),-sh(Dx@p+1j*k*sh_k1*p),sh(p)
kap1=-Om/(1-.0245*np.sqrt(130./np.where(fin,xf,36)));sh_k1=kap1
if __name__=='__main__':
    ok=np.isfinite(X)&(X<=2000.1)
    print('check: om_mean vs -(lap phi) max rel err (x<2000): %.2e'%(abs(sh(-(Dx@(Dx@phi)+Dy@(Dy@phi)))-W)[ok].max()/abs(W[ok]).max()))
    print('%7s %8s %8s %8s %8s | %8s %8s %8s | %9s'%('x','1-U1(0)','A=d*sqrtx','max|U1y|','x*max','|u|k=1','k=2','k=3','rms street'))
    A=[wave(k) for k in range(1,7)]
    for x0 in (37,42,48,56,64,83,114,156,215,295,400,559,800,1057,1500,2000):
        i=np.argmin(abs(np.where(np.isfinite(X),X,1e99)-x0));u1y=sh(Dy@(Dy@phi))[i]
        am=[np.sqrt(abs(a[0][i])**2+abs(a[1][i])**2).max() for a in A];r=np.sqrt(sum(2*(abs(a[0][i])**2+abs(a[1][i])**2) for a in A)).max()
        print('%7.1f %8.4f %8.3f %8.4f %8.3f | %8.5f %8.5f %8.5f | %9.5f'%(X[i],1-U1[i].min(),(1-U1[i].min())*X[i]**.5,abs(u1y).max(),abs(u1y).max()*X[i],am[0],am[1],am[2],r))
