"""923: the 35 approximate solutions at the circles r = R_k , k = 1..5 , where the splines that represent their potential tails end and the exact potentials begin: terms on the circle from the jump of the vorticity.
 As circles.py , for the unit tails (r/rm)^-n cos/sin(n theta) , weighted with (sum_i beta_i |coefficient_i|^2)^(1/2) and added.  (The spline parts of the solutions themselves are smooth there, see the first line of the output.)
 usage: joinx.py ws28.npz tails28.npz beta916.npz tA.npz tF.npz tD.npz tE.npz"""
import sys,os;H=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[H+'/../a919',H+'/../a908']
import numpy as np,flow2
from numpy import longdouble as LD
from flow2 import PI
z=np.load(sys.argv[1]);T=np.load(sys.argv[2],allow_pickle=True)['T'];be=np.load(sys.argv[3])['beta'][:35];CF=[np.load(f) for f in sys.argv[4:]];nu=LD(4)/100;Tc=(.002*.012)**-.25
TCF=np.zeros((35,len(z['tk'])),complex)
for q in CF:
    if 'tc' in q.files: TCF[:len(q['tc'])]+=q['tc'][:35]
ENDS={1:2600.,2:1100.,3:700.,4:470.,5:355.};m=16;g=np.polynomial.legendre.leggauss(m)[0].astype(LD)
from check_residual import legendre
for _ in range(3): q_=legendre(m,g,1);g=g-q_[0,:,m]/q_[1,:,m]
w=2/((1-g*g)*legendre(m,g,1)[1,:,m]**2);W_=np.array([1/np.prod(g[a]-np.delete(g,a)) for a in range(m)],LD);DM=np.array([[W_[b]/W_[a]/(g[a]-g[b]) if a!=b else LD(0) for b in range(m)] for a in range(m)],LD);DM-=np.diag(DM.sum(1));lv=(legendre(m-1,[LD(1)],0)[0]@((2*np.arange(m)+LD(1))[:,None]/2*legendre(m-1,g,0)[0].T*w))[0]
def angle(r,x):
    C=flow2.angle_scale(r);K=(PI/C-(1-LD(flow2.D)))/LD(flow2.D);c=np.maximum(np.log(2*K)+np.log(np.maximum(np.log(2*K),1)),LD(.5))
    for _ in range(60): c=c-(c+np.log1p(-np.exp(-2*c))-np.log(LD(2))-np.log(c)-np.log(K))/(1/np.tanh(c)-1/c)
    return C[:,None]*((1-LD(flow2.D))*x+LD(flow2.D)*np.sinh(c[:,None]*x)/c[:,None]),C[:,None]*((1-LD(flow2.D))+LD(flow2.D)*np.cosh(c[:,None]*x))
tot=0
for k in range(1,6):
    f=next(q for q in CF if k in q['ks']);rk=np.asarray(f['rk'],float);nx=int(f['nxi']);i=int(np.argmin(abs(rk-ENDS[k])));R=rk[i];kr=np.log(rk)
    cols=[(int(a),c) for a in f['ks'] for c in ((0,) if a==0 else (0,1))];own=[t for t,(a,c) in enumerate(cols) if a==k];c=f['c'][:35];last=max(int(np.nonzero(abs(c[:,:,:,t]).max((0,2)))[0].max()) for t in own)+1
    h=LD(kr[i])-LD(kr[i-1]);rho=LD(kr[i-1])+h*(1+g)/2;r=np.exp(rho);x=((np.arange(nx)[:,None]+(1+g)/2)/nx).ravel();th,tx=angle(r,x);Xs=0.
    for t in range(len(z['tk'])):
        if int(z['tk'][t])!=k: continue
        n,rm=int(z['tn'][t]),float(z['trm'][t]);a=float(np.sqrt((be*abs(TCF[:,t])**2).sum()))
        if a==0: continue
        S=flow2.Spline(T[t][None,:,:,None],rk,nx,int(f['PD']) if 'PD' in f.files else 11,[k]);V=S.values(np.minimum(r,LD(rk[-1])),th[0],np.repeat(x[None],m,0))[0][0]
        E=np.exp(-n*(rho-np.log(LD(rm))))[:,None]*(np.cos(n*th) if k%2 else np.sin(n*th));d=V/np.sqrt(LD(2))-E;tq=angle(np.array([LD(R)]),x)[1][0];ax=lambda f:(f.reshape(-1,nx,m)@DM.T).reshape(f.shape)*2*nx;W=np.tile(w,nx)/(2*nx)*tq;N=lambda f:float((abs(f)**2*W).sum())**.5
        D1=DM@d;D2=DM@D1;D3=DM@D2;f0,f1,f2,f3=lv@d,lv@D1*2/h,lv@D2*4/h**2,lv@D3*8/h**3
        C1=[N(q) for q in (f0,ax(f0),ax(ax(f0)),ax(ax(ax(f0))))];hm=1.;q=2*(1+hm);F1=[N(v) for v in (f1,ax(f1),ax(ax(f1)))];F2=[N(v) for v in (f2,ax(f2))]                        # |Theta_rho/Theta_x| <= 1
        N2=F2[0]+q*(F1[1]+C1[1]+C1[2]);N3=N(f3)+q**2*(F2[1]+F1[1]+F1[2]+C1[1]+C1[2]+C1[3]);T0t=N(ax(f0)/tq);T0=N(ax(ax(f0)/tq)/tq);T1=N(ax(ax(f1)/tq)/tq)+q*N(ax(ax(ax(f0)/tq)/tq));N1=F1[0]+hm*C1[1];Xs+=a*(1.5*(N2+T0+T0t+N1)+5*T0t+k*.38316073*R*N1+float(nu)/R*(3*(N2+T0)+N3+T1))
    v=2*Tc/R**.5*Xs;tot+=v;print('harmonic %d , R = %.3f : the splines of the solutions end at r = %.3f ; sizes of the tails %s ; contribution to R from the jumps at most %.1e'%(k,R,rk[min(last,len(rk)-1)],' '.join('n=%d:%.1e'%(z['tn'][t],np.sqrt((be*abs(TCF[:,t])**2).sum())*(R/z['trm'][t])**-float(z['tn'][t])) for t in range(len(z['tk'])) if z['tk'][t]==k),v),flush=True)
print('sum %.1e'%tot)
