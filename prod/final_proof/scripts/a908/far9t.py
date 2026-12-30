"""915: the approximate solutions beyond the mesh.  There only the explicit part of the steady harmonic is left: par x T , T = derivative of the explicit wake with respect to p_0 .  Its residual is the linearisation of the vorticity equation at the wake W :
      E = A_W (om_T)_s + A_T (om_W)_s - B_W (om_T)_t - B_T (om_W)_t - nu Lap(om_T) , in the notation of far9.py ; estimated for all r > R as there (914, Lemma 4).     usage: far9t.py WAKE R   -> bound for the coefficient 1"""
import sys;from far9 import *
import wakeorb
from scipy.integrate import quad
def parts(z,W=None,p0=None):
    W,p0,Lf,Ps,Pt,big=build(z,W=W,p0=p0);D=lambda f,n:f if n==0 else D(f.ds(),n-1)
    H0=Ser({(2+2*i,0):LD((-1)**i)/4*tg**(2*i) for i in range(TM//2+1)});H1=Ser({(2+2*i,0):LD((-1)**i)/4*(2*i)*tg**(2*i-1) for i in range(1,TM//2+1)});H2=Ser({(2+2*i,0):LD((-1)**i)/4*(2*i)*(2*i-1)*tg**(2*i-2) for i in range(1,TM//2+1)})
    Q=[D(Lf[q],2)+Lf[q+2] for q in range(3)];om=-(H0*Q[0]);omt=-(H0*Q[1]+H1*Q[0]);omtt=-(H0*Q[2]+H1*Q[1]*LD(2)+H2*Q[0]);oms=om.ds();return dict(om=om,oms=oms,omt=omt,lap=oms.ds()+omtt,A=Pt+Lf[1],B=Ps+Lf[0].ds())
def anti(v):
    """int_t^end v dt on the grid"""
    c=coef(v);b=np.zeros(NG+2,LD);cc=np.r_[c,0,0];b[1]=cc[0]-cc[2]/2
    for k in range(2,NG+1): b[k]=(cc[k-1]-cc[k+1])/(2*k)
    w=cval(b[:NG+1],xg);return (w[-1]-w)*Z*sq/2
if __name__=='__main__':
    z=dict(np.load(sys.argv[1]));R=float(sys.argv[2]);sR=np.sqrt(R);lnR=np.log(sR);w=parts(z);T0=wakeorb._tangent_objects(z)[0];t=parts(z,T0,1.);one=np.ones(NG+1,LD);A=Ser({(-1,0):2*one})+w['A'];B=Ser({(0,0):2*tg})+w['B']
    E=A*t['oms']+t['A']*w['oms']-B*t['omt']-t['B']*w['omt']-t['lap']*nu;om=t['om'];chk=A*w['oms']-B*w['omt']-w['lap']*nu
    print('order 2 (exactly zero in theory): %.1e (tangent), %.1e (wake)'%tuple(max([float(abs(v).max()) for (a,j),v in e.d.items() if a==2]+[0]) for e in (E,chk)))
    T={}
    for (a,j),v in sorted(E.d.items()):
        if a==2: continue
        Q_=anti(v);Rh=anti(Q_);T[a,j]=(float(Rh[0]+nu*(om.d[a,j][0] if (a,j) in om.d else 0)),float(anti(Rh**2)[0])**.5,float(abs(v).max()))
    I=lambda p,q:quad(lambda y:np.exp(-p*y)*(y+lnR)**q,0,np.inf)[0]*sR**(-p)
    ax=sum(2*1.523*abs(m)*(10*I(2*a-4,2*j+2))**.5 for (a,j),(m,_,_) in T.items());tr=sum(2*2**-.5*(4*(1+1e-3)*I(2*a-3,2*j)*q**2)**.5 for (a,j),(_,q,_) in T.items());ho=sum(2*2**-.5*2*2*((1+1e-3)*I(2*a-3,2*j+2)*1.25*q**2)**.5 for (a,j),(_,q,_) in T.items());c=1/(.3*.04)**.5
    print('r > %g: residual of T_0 : axis force %.2e , transverse part %.2e , lower order %.2e ; sum %.2e'%(R,ax*c,tr*c,ho*c,(ax+tr+ho)*c))
    print('largest terms: '+' ; '.join('%d,%d: %.1e %.1e %.1e'%(a,j,*[T[a,j][q]*sR**-a*lnR**j for q in range(3)]) for a,j in sorted(T,key=lambda k:-T[k][1]*sR**-k[0]*lnR**k[1])[:8]))
