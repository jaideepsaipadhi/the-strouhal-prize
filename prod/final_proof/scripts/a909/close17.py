"""917: the closing inequality with crude constants.  Explicit part: Lemma N of 908 only (L^4 norm z4 of the 35 solutions, and |delta| C0^(-1/2) |d_tau X c| <= Dd |c|^2).  Abstract part: the formulas of far912.py, all constants of the quadratic forms multiplied by FAC.
 usage: close17.py LOG z4 Dd R [FAC ...]"""
import sys;from far912 import *
def closing(c,z4,Dd,R,fac,nm='b10',p=700,j2=36.,show=False):
    c={k:v*fac for k,v in c.items()};mu2,m_,E,Ce=6.65*fac**2,120**.5*fac,6.9*fac,4.6*fac;cN=(4*eta*nu)**-.5;cg=.1709**.5;c_=.95*.85*eta*nu;La=1.
    d=box(c,nm);osc=2*2**.5*j2*.02;rc=reach(d,p);Na,Nb,Da,Db=[c['%s %s %d'%(a,e,p)] for a,e in (('a','eta'),('b','eta'),('a','deta'),('b','deta'))];x=np.geomspace(p,1e9,4000);I=2*np.trapezoid(w0(x)**-2,x)+2*p*w0(p)**-2;N13=(c['a r<170']**2+c['b r<170']**2)**.5;best=None
    for y in np.linspace(.02,1,99):
        s=np.sqrt(y*(1-y));g=La+2*E*s;X=mu2*y*y
        for _ in range(300): X=mu2*y*y+La*np.sqrt(eta*X+C0*(j2*y)**2)+2*s*Ce*y
        G=np.sqrt(X/nu);sup=np.sqrt((j2*y)**2+2*T_*(m_*y*G+g*np.sqrt(eta*X+C0*(j2*y)**2)));v4=(.1709*sup**2*G**2)**.25
        mu,ST,f1,f2=far(d,G/y,(eta*nu)**.5*g/y,osc);S=rc*(f1+f2)+ST;Qf=mu*S*y*y;ga=np.linspace(0,1,41);Qn=cg*np.sqrt(Na*Nb*(ga*G+Da*y)*(np.sqrt(1-ga**2)*G+Db*y)).max()*y;near=.5*cg*N13*y*G;T11=1.16*((cg*Na*y*(G+Da*y))**2/w0(170.)+(mu*y)**3*G*I**.5)**.5;D=((near**2+(Qn+Qf)**2)/c_+T11**2)**.5
        v0=(cg*(Na**2+Nb**2)**.5*y*(G+Da*y))**.5;cross=2*cN*(v0*v4+(mu*y)*(j2*y*G)**.5);dl=6.43*2*s/Om*(g+(eta*nu)**-.5*(j2*y+nu*G+2*1.41*1.1*j2*y))
        r=np.array([4*cN*z4**2*s*s,4*Dd*s*s,2*cN*2*z4*s*(v4+v0),D,cross,cN*v4**2,dl]);b=r.sum()/(1-R)**2
        if best is None or b>best[0]: best=(b,y,r,G,v4,v0,mu,S)
    return best
if __name__=='__main__':
    c=read(sys.argv[1]);z4,Dd,R=[float(v) for v in sys.argv[2:5]]
    for f in [float(v) for v in sys.argv[5:]] or [1.,1.5,2.,2.5,3.]:
        b,y,r,G,v4,v0,mu,S=closing(c,z4,Dd,R,f);print('constants of the abstract part x %.2g: b = %.3e , allowed |F| = %.2e  at y = %.2f:  XX %.1e  delta %.1e  X v %.1e  v0v0 %.1e  v0v~ %.1e  v~v~ %.1e  delta v %.1e ;  |grad v| %.0f |v~|_4 %.0f |v0|_4 %.0f sections %.0f sup %.0f'%(f,b,1/(4*b),y,*r,G,v4,v0,mu,S))
