"""909/911: a stronger test norm for residuals.  Condition (A) holds with the full reserve
   |z|_+^2 = eta nu |grad z|^2 + C0 |z~|^2 + DEL int eps |curl D_t T psi|^2 + DEL int eps0 |curl D_t P0 psi|^2 ,
 so every norm below |z|_+ may be used as test norm.  Here: one block per harmonic, with the steady part of the flow in the transport term,
   |z|_s^2 = sum_k int (1-s) [ eta nu |grad z_k|^2 + C0 |z_k|^2 (k>0) ] + w_k(r) |curl( i k Om psi_k + U0.grad psi_k )|^2 ,
   w_0 = DEL (th0 eps + eps0) ,  w_k = DEL th1 eps tau_k^2 .
 The oscillating part of the flow is absorbed by Young's inequality |a+b|^2 >= th |a|^2 - th/(1-th) |b|^2 :  th/(1-th) DEL eps 2 (A^2 |grad z|^2 + B^2 |z|^2) <= s ( eta nu |grad z|^2 + C0 |z~|^2 ),
 A, B = amplitudes of the oscillating velocity and velocity gradient (table), s = 0.15 for r > 170 and 0 for r < 130 ; the term B^2 |z_0|^2 is paid by 5 % of the viscous part (int_{r<800} |z_0|^2 <= 4.9e5 |z|_+^2).
 usage in certres4.py / baseres.py / nl35.py: STRONG=1"""
import os,sys;import numpy as np
A9=os.path.dirname(os.path.abspath(__file__))+'/../a909'
R_=np.log([100,130,170,220,300,400,600,1000]);A_=np.log([1e-1,7.2e-2,4.2e-2,2.1e-2,7.7e-3,2.4e-3,2.9e-4,7e-6]);B_=np.log([5e-2,3.5e-2,2.1e-2,1.15e-2,4e-3,1.2e-3,1.4e-4,3.3e-6])
nu,ETA,C0,DEL,Om0=.04,.3,.002,.2,.38316
def weights(r):
    sys.path.insert(0,A9);cw=os.getcwd()
    from form import eps,eps2
    os.chdir(cw);x=np.log(r);e=eps(r,0*r)[0];e0=eps2(r,0*r)[0];sl=lambda T:np.exp(np.where(x<R_[-1],np.interp(x,R_,T),T[-1]+(T[-1]-T[-2])/(R_[-1]-R_[-2])*(x-R_[-1])));A,B=sl(A_),sl(B_)
    y=np.clip((r-130)/40,0,1);s=.15*y*y*(3-2*y);q0=np.minimum(100,s/2*np.minimum(ETA*nu/(2*DEL*e*A*A),C0/(2*DEL*e*B*B)));y=np.clip((r-400)/20,0,1);q1=np.minimum(q0,1e-7/(2*DEL*e*B*B))*y
    return s,DEL*(q0/(1+q0)*e+e0),DEL*q1/(1+q1)*e
TAU=[1,1,1,1,.7,.35,0,0,0,0,0,0]
class Strong:
    def __init__(s,G,PD,NQ):
        s.G,s.PD,s.NQ=G,PD,NQ;os.environ.setdefault('RWK','1000');kb_=os.environ.get('KB');os.environ['KB']='1';s.s,s.w0,s.w1=weights(G.r[:,0]);cw=os.getcwd();import flow;os.chdir(cw);os.environ['KB']=kb_ or '8';r=G.r[:,0];n=len(r);s.B=np.zeros((5,)+G.th.shape,np.float32)
        far=np.where(r>120)[0]                                              # the transport term is switched on only for r > 130
        for a in range(0,len(far),256): j=far[a:a+256];flow_b=flow.base(r[j],G.th[j]);s.B[:,j]=flow_b[:5,0].real
        s.geo=G.geo(G.rho,G.xi)
    def mat(s,k):
        """lower band of the matrix of |.|_s^2 for the harmonic k (half plane, factor 2 included): real for k = 0, complex Hermitian for k > 0"""
        G,PD,NQ=s.G,s.PD,s.NQ;kl=PD*G.nx+PD;nxi=G.nxi;NE=G.nend[k];jm=G.je if k%2==0 else G.jo;n=G.NRk[k]*G.nx;out=np.zeros((kl+1,n),complex if k else float);CH=8;r,th,tx,txx,tr,trx,trr=s.geo
        for e0 in range(0,NE,CH):
            e1=min(NE,e0+CH);m=e1-e0;sl=slice(e0*NQ,e1*NQ);sh=lambda a:np.broadcast_to(a,G.th.shape)[sl].reshape(m,NQ,nxi,NQ).transpose(0,2,1,3)[...,None,None];Bk=G.Bk[k][:,e0:e1];T=lambda a,b:np.einsum('mqi,nsj->mnqsij',Bk[a],G.C[b],optimize=True)
            t=1/sh(tx);tr_,txx_,trx_,trr_=sh(tr),sh(txx),sh(trx),sh(trr);R=sh(r);P10,P01,P20,P11,P02=T(1,0),T(0,1),T(2,0),T(1,1),T(0,2)
            pr=P10-tr_*t*P01;pt=t*P01;prr=P20-2*tr_*t*P11+tr_**2*t**2*P02+(-tr_**2*t**3*txx_+(2*tr_*t*trx_-trr_)*t)*P01;prt=t*P11-tr_*t**2*P02+(-t**2*trx_+tr_*t**3*txx_)*P01;ptt=t*t*P02-t**3*txx_*P01
            hrr,hrt,htt=(prr-pr)/R**2,(prt-pt)/R**2,(ptt+pr)/R**2;pr,pt=pr/R,pt/R;w=sh(G.dA)*2;ss=sh(s.s[:,None]);q=(PD+1)**2;fl=lambda a:a.reshape(m*nxi,NQ*NQ,q);Tt=lambda a:a.transpose(0,2,1)
            cn=.95 if k==0 else 1.;W1=fl(w*(1-ss)*ETA*nu*cn*np.ones_like(pr));Me=0.
            for a,c in ((hrr,1.),(hrt,2.),(htt,1.)): a=fl(a);Me=Me+c*(Tt(a)@(W1*a))
            if k:
                W2=fl(w*(1-ss)*C0*np.ones_like(pr))
                for a in (pr,pt): a_=fl(a);Me=Me+Tt(a_)@(W2*a_)
            wk=s.w0 if k==0 else s.w1*TAU[k]**2
            if wk[sl].max()>0:
                b0,b1,b2,b3,b4=[sh(s.B[i]) for i in range(5)];io=1j*k*Om0 if k else 0.;fr=io*pr+b3*pr+b1*hrr-b2*pt-b0*hrt;ft=io*pt+b4*pr+b1*hrt-b3*pt-b0*htt;W3=fl(w*sh(wk[:,None])*np.ones_like(hrr))
                for a in (fr,ft): a_=fl(a);Me=Me+Tt(a_.conj())@(W3*a_)
            E,J,i,j=np.meshgrid(np.arange(e0,e1),np.arange(nxi),np.arange(PD+1),np.arange(PD+1),indexing='ij');gj=jm[J+j];g=np.where(gj>=0,(E+i)*G.nx+gj,-1).reshape(m*nxi,q);ro=np.repeat(g[:,:,None],q,2);co=np.repeat(g[:,None,:],q,1);ok=(ro>=0)&(co>=0)&(ro>=co);c0=e0*G.nx;c1=min(n,(e1+PD+1)*G.nx);nc=c1-c0;ix=((ro-co)*nc+co-c0)[ok];v=Me[ok];f=lambda v:np.bincount(ix,v,(kl+1)*nc).reshape(kl+1,nc);out[:,c0:c1]+=f(v.real)+1j*f(v.imag) if k else f(v)
        return kl,out
def bandmul(kl,A,x):
    """A (Hermitian, lower band) times x"""
    y=A[0].real*x
    for q in range(1,kl+1): n=A.shape[1]-q;y=y+0j if np.iscomplexobj(A) else y;y[q:]+=A[q,:n]*x[:n];y[:n]+=A[q,:n].conj()*x[q:]
    return y
