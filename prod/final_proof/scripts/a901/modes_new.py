"""902: slow modes U,V (g5, K=10) in the new norm.
 X0 = max(3|v|_6, 4|v2|_3, |grad v|_2, |d1 v|_{6/5}, |lap v|_2) for k=0;  X_k = (|v|^2+|om|^2+|lap|^2)^{1/2} for k!=0;  N = sum over k.
 force norm: sum_{k!=0}|f_k|_2 + max(|f_0|_2, be |f_0|_{6/5}), be=0.54.   Time average convention: fields per harmonic, two-sided."""
import sys;sys.path.insert(0,'../a894')
from space import *
K=10;be=.54;S=Space(K);C=S.C;M=S.M;rq,wq=np.asarray(C.rq),np.asarray(C.wq);NH=1024;ms=np.arange(-M,M+1);th=2*np.pi*np.arange(NH)/NH;ct,st=np.cos(th)[:,None],np.sin(th)[:,None]
W=2*np.pi*rq*wq/NH;E=[np.asarray(C.basis.eval(rq,d)).T for d in range(4)];m=ms[:,None];ir=1/rq
def g(H): Z=np.zeros((NH,H.shape[1]),complex);Z[ms%NH]=H;return np.fft.ifft(Z,axis=0)*NH
L=lambda f,p:((np.abs(f)**p*W).sum())**(1/p)
def fld(c0,mean):
    p=[c0@e for e in E];ur=1j*m*p[0]*ir;ut=-p[1];z=-(p[2]+p[1]*ir-m*m*p[0]*ir**2);z1=-(p[3]+p[2]*ir-p[1]*ir**2-m*m*(p[1]*ir**2-2*p[0]*ir**3));zt=1j*m*z*ir
    d=dict(ur=g(ur),ut=g(ut),z=g(z));d['sp']=np.sqrt(abs(d['ur'])**2+abs(d['ut'])**2);d['lap']=np.sqrt(abs(g(z1))**2+abs(g(zt))**2)
    if mean:
        rr=1j*m*(p[1]*ir-p[0]*ir**2);tr=-p[2];rt=(1j*m*ur-ut)*ir;tt=(1j*m*ut+ur)*ir;rr,tr,rt,tt=map(g,(rr,tr,rt,tt))
        d['d1']=np.hypot(abs(ct*rr-st*rt),abs(ct*tr-st*tt));d['u2']=abs(d['ur']*st+d['ut']*ct);d['gu']=np.sqrt(sum(abs(v)**2 for v in (rr,tr,rt,tt)))
    return d
F={}
for T in 'UV':
    c=np.load('/tmp/mode%s_g5.npz'%T)['c'];k0=(len(c)-1)//2;print(T,c.shape);F[T]=f=[fld(c[k0+k],k==0) for k in range(K+1)]
    x0=(3*L(f[0]['sp'],6),4*L(f[0]['u2'],3),L(f[0]['gu'],2),L(f[0]['d1'],1.2),L(f[0]['lap'],2));o=[np.sqrt(L(f[k]['sp'],2)**2+L(f[k]['z'],2)**2+L(f[k]['lap'],2)**2) for k in range(K+1)]
    print('  mean: old X %.0f ; new parts 3|v|6 %.0f 4|v2|3 %.0f |gv| %.0f |d1v|6/5 %.0f |lap| %.0f -> X0 %.0f'%((o[0],)+x0+(max(x0),)))
    tw=2.;print('  k>=1 X_k:',' '.join('%.0f'%v for v in o[1:]),'; N new %.0f, N old %.0f'%(max(x0)+tw*sum(o[1:]),o[0]+tw*sum(o[1:])))
    sup=f[0]['sp'].max()+2*sum(f[k]['sp'].max() for k in range(1,K+1));so=f[0]['z'].__abs__().max()+2*sum(abs(f[k]['z']).max() for k in range(1,K+1))
    l3=2*sum(L(f[k]['sp'],3) for k in range(1,K+1));o3=2*sum(L(f[k]['z'],3) for k in range(1,K+1));print('  l1 sup|u| %.0f, l1 sup|om| %.0f, be*sum|u_k|_3 (k!=0) %.0f, be*sum|om_k|_3 %.0f ; |u|_2 l1 %.0f |om|_2 l1 %.0f'%(sup,so,be*l3,be*o3,L(f[0]['sp'],2)+2*sum(L(f[k]['sp'],2) for k in range(1,K+1)),L(f[0]['z'],2)+2*sum(L(f[k]['z'],2) for k in range(1,K+1))),flush=True)
def G(f,k,n): return f[k][n] if k>=0 else np.conj(f[-k][n])
def prod(A,B):                                                              # om_A x u_B + om_B x u_A
    out=[]
    for k in range(0,7):
        a=b=0
        for j in range(max(-K,k-K),min(K,k+K)+1):
            a=a-G(A,j,'z')*G(B,k-j,'ut');b=b+G(A,j,'z')*G(B,k-j,'ur')
            if A is not B: a=a-G(B,j,'z')*G(A,k-j,'ut');b=b+G(B,j,'z')*G(A,k-j,'ur')
        q=np.sqrt(abs(a)**2+abs(b)**2);out.append((L(q,2),L(q,1.2)))
    f0=max(out[0][0],be*out[0][1]);return f0+2*sum(v[0] for v in out[1:]),out[0][0]+2*sum(v[0] for v in out[1:]),out[0][0],be*out[0][1]
for a,b in ('UU','UV','VV'): print('product %s%s: new force norm %.3e | l1 L2 %.3e | mean part L2 %.3e, be*L6/5 %.3e'%((a,b)+prod(F[a],F[b])),flush=True)
