"""917, Lemma 12: guaranteed bound of zeta |d_y U_2| (steady flow, zeta = 1 - A(x) B(y) of section 6) on every cell of cell3.py.   usage: as oscb.py (environment of cells.sh):  dyu2.py s hfac OUT"""
import sys;from cell3 import *;from oscb import patchmax
sd,hf,OUT=int(sys.argv[1]),float(sys.argv[2]),sys.argv[3];rk,thg,CE=setup(sd,E_('RA',1),E_('RB',48),hf);t0=time.time();out=[];nf=max(NFS);g=leggauss(nf)[0];pw=np.array([-1.,-1,0,0,0,1,1]);NX=NY=64;ch=lambda N:np.cos(np.pi*(np.arange(N)+.5)/N);X_,Y_=ch(NX),ch(NY);RR=[float(v) for v in os.environ.get('RR','0,1e99').split(',')];LX,LY=legvander(X_,nf-1),legvander(Y_,nf-1)
P,Q,S,T=100.,300.,20.,200.;s5=lambda t:(lambda u:u**3*(10-15*u+6*u*u))(np.clip(t,0,1))
for j in range(len(rk)-1):
    ra,rb,th=rk[j],rk[j+1],thg[j]
    if not RR[0]<=ra<RR[1] or rb<=S or ra>E_('RTOP',1.3e4): continue
    x0,h1=np.log(ra),np.log(rb/ra);nc=len(th)-1;rF=np.exp(x0+h1*(g+1)/2);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];cf=CE.coef(BF);er,_=CE.FE(x0,x0+h1,th,cf)
    for n in range(nc):
        m=np.einsum('qi,sj,fij->fqs',LX,LY,cf[n][:5,0],optimize=True);e=er[n];tt=th[n]+(th[n+1]-th[n])*(Y_+1)/2;c,s=np.cos(tt),np.sin(tt);v=c*s*(m[2]-m[4])+(c*c-s*s)*m[3];b=patchmax(abs(v)[None],nf+5,nf+9,NX,NY)[0]*(1+1e-6)+np.sqrt(e[2]**2+e[4]**2+2*e[3]**2)+1e-12
        mx=max(abs(r*np.cos(a)) for r in (ra,rb) for a in th[n:n+2]);y1=rb*(1. if th[n]<=np.pi/2<=th[n+1] else max(np.sin(th[n]),np.sin(th[n+1])));z=1-(1-s5((mx-P)/(Q-P)))*(1-s5(np.log(max(y1,1e-9)/S)/np.log(T/S)));out.append([ra,rb,th[n],th[n+1],b,z*b])
o=np.array(out).reshape(-1,6);i=o[:,5].argmax();print('r %.4g - %.4g: %d cells ; zeta |d_y U_2| <= %.3e at r = %.4g , theta = %.3f ; r^(3/2) zeta |d_y U_2| <= %.3f  (%.0fs)'%(o[0,0],o[-1,1],len(o),o[i,5],o[i,0],o[i,2],(o[:,1]**1.5*o[:,5]).max(),time.time()-t0));np.savez(OUT,t=o)
