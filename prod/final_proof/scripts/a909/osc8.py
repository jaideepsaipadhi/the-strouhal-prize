"""916, Lemma 8: for r > 2600 the form is positive at every point on each oscillating harmonic of the test field.
 (i) price of the oscillating tails of the flow (replacing the orbit by its steady part), relative to the reserve ; (ii) with the steady flow the harmonics of z decouple, and the coefficient of |z_k|^2 is at least L_k > 0.
 usage: as the cells of the last stage (cell3.py):  python3 osc8.py r0 [r1]"""
import sys;from cell3 import *
import form
KA=.05                                                                              # (1-DEL)|D|^2 - 2(|S|+DEL|grad U|)|D||z| >= (1-DEL-KA)|D|^2 - (|S|+DEL|grad U|)^2/KA |z|^2
NX,NY=144,128
def maxima0(cf,x0,h1):
    """bounds of |U|, |S|, |S|+|W|/2 on 12 x 16 patches of a cell for the steady polynomials cf (7,n,n): Cells3.tailmax without time"""
    n=cf.shape[-1];ch=lambda N:np.cos(np.pi*(np.arange(N)+.5)/N);y=ch(NX);A,B_=legvander(y,n-1),legvander(ch(NY),n-1);R=np.exp(x0+h1*(y+1)/2);f=np.einsum('qi,sj,fij->fqs',A,B_,cf[:5],optimize=True);f[:2]*=R[:,None];S=np.sqrt(f[3]**2+.25*(f[4]-f[2])**2);V=np.stack([np.hypot(f[0],f[1]),S,S+.5*abs(f[2]+f[4])])
    F=V.max((1,2))*(1+1e-6)/np.cos(np.pi*(n+5)/(2*NX))/np.cos(np.pi*(n-1)/(2*NY));add=F*(1e-6+((np.pi*(n+5)/NX)**2+(np.pi*(n-1)/NY)**2)/8);return np.stack([np.stack([V[:,max(p-1,0):p+13,max(r_-1,0):r_+9].max((1,2)) for r_ in range(0,NY,8)],1) for p in range(0,NX,12)],1).reshape(3,-1)+add[:,None]
k_=np.arange(41);tau=np.array([float(v) for v in form.table('TAU',form.TAU0,40)]) if hasattr(form,'table') else None;gam_=np.minimum(form.GS*k_,form.GX)*np.clip((k_-form.GL)/form.GW,0,1)
def margins(U,S,D,G,eps,k):
    """lower bound L_k of the coefficient of |z_k|^2 ; G: bound of |grad W|"""
    t2=tau[k]**2;g=gam_[k];A=nu*(1-ETA-eps*t2*(4*S+.7072*G));c1=.7072*nu*eps*t2*G;c2=eps*t2*((S+DEL*D)**2/KA+DEL*D*D+D*D);B=(1-DEL-KA)*eps*t2;A_=A/2 if g>0 and t2>0 else A;L=(A_*B/(A_+B*U*U)*(k*Om)**2 if t2>0 else 0.)-C0-S-c1-c2
    if g>0: L=L+g*((1-form.CH)*k*Om-D)-g*g*U*U/((2 if t2>0 else 4)*A)
    return L
if __name__=='__main__':
    np.set_printoptions(precision=3,linewidth=200);r0=float(sys.argv[1]);r1=float(sys.argv[2]) if len(sys.argv)>2 else 1e99;assert E_('EPS0R',400)<2600;rk,thg,A=setup(3,E_('RA',1),E_('RB',1));print('Omega %.6f eta %g C0 %g delta %g ; gamma_k %s ; tau_k %s'%(Om,ETA,C0,DEL,gam_[:8],tau[:7]));tot=None;mu=np.zeros(4);mr=np.zeros(4);mp_=0.;t0=time.time();nT=0;assert sorted(gam_[33:])==list(gam_[33:]) and abs(gam_[33:]-form.GX).max()<1e-12
    for j in range(len(rk)-1):
        ra,rb=rk[j],rk[j+1]
        if ra<r0*.999 or ra>r1: continue
        th=thg[j];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;nc=len(th)-1;pw=np.array([-1.,-1,0,0,0,1,1]);nf=14;g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2)
        BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];c=A.coef(BF);oc=np.sqrt((abs(c[:,:,1:]).sum((3,4))**2).sum(2))*2**.5;c[:,:,1:]=0;e,v=A.FE0(x0,x1,th,c);ep_=epsbound(x0,x1,0.);eps=ep_[0]
        if j%7==0 or ra<7300: ef=A.FE(x0,x1,th,A.coef(BF))[0];df=abs(A.FE.raw[0]-A.FE0.raw[0]).max()
        if ra<7300:                                                                 # the orbit has oscillating parts only up to r = 7100
            osc=oc+ef;ep=z30((ep_[0],ep_[1],0.,ep_[2]));ep2=z30((ep_[3],ep_[4],0.,ep_[5]))
            for n in range(nc):
                dg=th[n+1]-th[n];cap=np.r_[np.full(3,ETA*nu/rb**2),ETA*nu/rb**2/(gq(4)**2*h1*h1),ETA*nu/rb**2/(gq(4)**2*dg*dg),1.];E=form_err(v[n],osc[n],ra,ep,1e-3*C0,ep2,comm=True);p=((E@np.sqrt(1/cap))*np.sqrt(1/cap))[:5].max();mp_=max(mp_,p)
            nT+=1
        else: assert oc.max()==0
        for n in range(nc):
            U,S,D=maxima0(c[n,:,0],x0,h1);U=U+rb*(e[n,0]+e[n,1]);S=S+e[n,3]+.5*(e[n,2]+e[n,4]);D=D+e[n,3]+e[n,2]+e[n,4];G=np.hypot(v[n,5],v[n,6])/ra
            L=np.array([margins(U,S,D,G,eps,k).min() for k in range(1,41)]);v_=np.array([U.max(),S.max(),D.max(),G]);mu=np.maximum(mu,v_);mr=np.maximum(mr,v_*[1,rb,rb,rb]);w=n if tot is None or L[0]<tot[0] else None;tot=L if tot is None else np.minimum(tot,L)
        if j%24==0: print('r=%.4g  |U| <= %.4f |S| <= %.2e |grad U| <= %.2e |grad W| <= %.1e ; smallest L_1..L_6: %s ; %.0fs'%(ra,*mu,tot[:6],time.time()-t0),flush=True);mu[:]=0
    print('largest |U| %.4f , r|S| %.4f , r|grad U| %.4f , r|grad W| %.4f'%tuple(mr));print('smallest margins L_k, k=1..40:',tot);print('price of the oscillating tails of the flow: at most %.2e of the viscous reserve (%d strips, to r=%.5g)'%(mp_,nT,rb))
