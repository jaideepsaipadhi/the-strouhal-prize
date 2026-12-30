"""915: removes the short radial waves from the steady part (harmonic 0) of the approximate solutions far out, and ends the spline part where the explicit wake has taken over.
 From r_a on the coefficient functions of the angular splines are replaced by their least squares fit with splines on a coarser radial mesh (transition over the factor e^.8), and between r_c and 4 r_c the spline part is switched off.
 This only changes the approximate solution ; its residual is bounded afterwards (rigc.py).    usage: smooth0.py IN OUT ra rc 'r:h,r:h,...'  (mesh width h of the fit up to the radius r) , or none: only the end"""
import sys,numpy as np;from scipy.interpolate import BSpline;from scipy.linalg import solveh_banded
q=dict(np.load(sys.argv[1]));ra,rc=float(sys.argv[3]),float(sys.argv[4]);sch=[tuple(float(v) for v in p.split(':')) for p in sys.argv[5].split(',')] if sys.argv[5]!='none' else [(1e99,.2)]
PD=int(q['PD']);kr=np.log(q['rk']);t=np.r_[[kr[0]]*PD,kr,[kr[-1]]*PD];c=q['c'][:,:,:,0].astype(float);n,NR,NX=c.shape;ja=int(np.searchsorted(kr,np.log(ra)));k=kr[ja:];g,w=np.polynomial.legendre.leggauss(PD+1);rho=(k[:-1,None]+np.diff(k)[:,None]*(1+g)/2).ravel();W=(np.diff(k)[:,None]*w/2).ravel()
S=lambda u:(lambda u:u**6*(462-1980*u+3465*u**2-3080*u**3+1386*u**4-252*u**5))(np.clip(u,0,1));re_=min(4*rc,np.exp(k[-1]))
kk=[k[0]]
while np.exp(kk[-1])<re_*.999: h=next((h for r,h in sch if np.exp(kk[-1])<r*.999),sch[-1][1]);kk.append(min(kk[-1]+h,np.log(re_)))
kk=np.array(kk);kk=np.delete(kk,-2) if kk[-1]-kk[-2]<.5*(kk[-2]-kk[-3]) else kk;tt=np.r_[[kk[0]]*PD,kk,[kk[-1]]*PD];inn=rho<kk[-1]
def lsq(tk,x,wt,F):
    """least squares in the splines with the knots tk"""
    B=BSpline.design_matrix(x,tk,PD).tocsr();wB=B.multiply(np.sqrt(wt)[:,None]).tocsr();A=(wB.T@wB).tocoo();N=A.shape[0];ab=np.zeros((PD+1,N));m=(A.row>=A.col)&(A.row-A.col<=PD);ab[(A.row-A.col)[m],A.col[m]]=A.data[m];ab[0]+=1e-13*ab[0].max()*0+1e-300
    r=np.asarray(wB.T@(np.sqrt(wt)[:,None]*F));x_=solveh_banded(ab,r,lower=True);return x_+solveh_banded(ab,r-np.asarray(A@x_),lower=True)
Bf=BSpline.design_matrix(rho,t,PD).tocsr();V=np.asarray(Bf@c.transpose(1,0,2).reshape(NR,-1));q_=lsq(tt,rho[inn],W[inn],V[inn]);F=np.zeros_like(V);F[inn]=np.asarray(BSpline.design_matrix(rho[inn],tt,PD).tocsr()@q_);b=S((rho-k[0])/.8)[:,None]*(sys.argv[5]!='none');d=V-F
rep=lambda f:' '.join('%.0e:%.0e'%(R,np.sqrt((f[(rho>=np.log(R))&(rho<np.log(R)+1.15)]**2).mean())) for R in 10.**np.arange(np.ceil(np.log10(ra)*2)/2,np.log10(re_),.5));print('size of the coefficients (rms over all solutions) %s ; what is removed %s'%(rep(V),rep(d)))
F=(V+b*(F-V))*(1-S((rho-np.log(rc))/np.log(re_/rc)))[:,None]
J0=ja+PD;Ke=int(np.searchsorted(kr,np.log(re_)*(1-1e-12)));assert np.exp(kr[Ke])>=re_*(1-1e-9);JE=Ke if Ke<len(kr)-1 else NR-2                                   # the splines J0..JE-1 end at the knot Ke or before ; the others are exactly zero
fix=c.transpose(1,0,2).reshape(NR,-1).copy();fix[J0:]=0;G=F-np.asarray(Bf@fix)                                        # splines with a support that begins before r_a keep their coefficients
B1=Bf[:,J0:JE];wB=B1.multiply(np.sqrt(W)[:,None]).tocsr();A=(wB.T@wB).tocoo();N=A.shape[0];ab=np.zeros((PD+1,N));m=(A.row>=A.col)&(A.row-A.col<=PD);ab[(A.row-A.col)[m],A.col[m]]=A.data[m];r=np.asarray(wB.T@(np.sqrt(W)[:,None]*G));x=solveh_banded(ab,r,lower=True);x+=solveh_banded(ab,r-np.asarray(A@x),lower=True)
fix[J0:]=0;fix[J0:JE]=x;print('spline part zero beyond r = %.12g'%np.exp(kr[Ke]));e=F-np.asarray(Bf@fix);print('error of the new splines',rep(e));cn=fix.reshape(NR,n,NX).transpose(1,0,2);q['c'][:,:,:,0]=cn;np.savez(sys.argv[2],**q)
