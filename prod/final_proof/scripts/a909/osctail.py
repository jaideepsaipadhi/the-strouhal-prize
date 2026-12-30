"""916, Lemma 9 (i): the oscillating part of the flow for r > 2600 is a potential flow U~ = sum of the tails of the harmonics 1-3.  Bound of what it changes in the form of (A), in the norm |.|_+ and in the form M of 917,
 by  p ( eta nu |grad z|^2 + C0 |z~|^2 ).  Every term that is linear in U~ connects different harmonics of z, so it contains z~ .   For z_0: int |z_0|^2/h^2 <= int |grad z_0|^2 , h = 2 r (1 + ln r) .
 usage: osctail.py WAKE     r|S_0| <= 2.4 and r|grad U_0| <= 4.8 : osc8.py """
import sys,numpy as np
nu,eta,C0,dl,Om=.04,.3,.002,.2,.38316070181439055;z=np.load(sys.argv[1]);eps,gm,kO,KS=4.25,.7,5*Om,.028           # eps = const for r > 121 ; |gamma_k| <= 0.7 ; tau_k = 0 for k > 5 ; kappa_S
def tails(r):
    """|U~| <= a , |grad U~| <= b : a term  c (r_m/r)^n sin(n th) e^{i k t} + cc  has the velocity 2 |c| n (r_m/r)^n / r and the gradient (n+1)/r times this"""
    q=2*abs(z['tc'])*z['tn']*(z['trm']/r)**z['tn']/r;return q.sum(),(q*(z['tn']+1)).sum()/r
def eps0(r): q=r/400;return 20*(q**.8-1-.8*np.log(q)),16*(q**.8-1)/r,12.8*q**.8/r**2
def price(r,S,g,u=1.04):
    """S >= r |S_0| , g >= r |grad U_0| , u >= |U_0| for all radii > r"""
    a,b=tails(r);h=2*r*(1+np.log(r));e,e1,e2=eps0(r);s,g=S/r,g/r;d=a+b*h;xx=xy=yy=0.                          # d: |U~.grad z_0| + |grad U~||z_0| in terms of |grad z_0|
    def bil(c,A,B):
        """c (A.x |grad z| + A.0 |z_0| + A.t |z~|)(B.x ... ) with at least one oscillating factor: the products of the steady parts are left out"""
        nonlocal xx,xy,yy;(ax,a0,at),(bx,b0,bt)=A,B;xx+=c*((ax+a0*h)*bx+ax*(bx+b0*h));xy+=c*((ax+a0*h)*bt+ax*bt+at*(bx+b0*h)+at*bx);yy+=c*at*bt
    def quad(c): nonlocal xx,yy;xx+=3*c*(a*a+(b*h)**2);yy+=3*c*b*b
    D=(a,b,b);G=(u,s,s+kO);L=(u,g,g+kO)
    xy+=2*b*h;yy+=b                                                                                                # z.S~z
    xy+=gm*(a+b*h);yy+=gm*b                                                                                        # <-U~.grad z + (grad U~)^T z , H z>
    bil(2*eps,G,D);quad(eps)                                                                                       # eps |G|^2 , G = D_t z_T - S z_T
    xx+=2*2**.5*eps*nu*b                                                                                           # viscous part ; grad eps = 0 , W~ = 0
    bil(eps,D,L);quad(2*eps)                                                                                       # commutator with T
    xx+=a*(e*(u+g*h)+e1*u*h);xy+=b*(e*(u+g*h)+e1*u*h);xx+=2*e*(a*a+(b*h)**2)+.5*e2*(a*h)**2+d*(e*d+e1*a*h)          # eps_0: commutator with P_0 , quadratic terms
    bil(2*dl*eps,L,D);quad(dl*eps);xx+=2*dl*e*(a*a+(b*h)**2)                                                       # the norm itself
    # the strain term of 917: kappa_S v.S v , v = z + H z - T curl(eps phi) - curl(eps_0 phi_0)
    V=((eps+e)*u,1+(eps+e)*g+e1*u,1+gm+eps*(g+kO));dv=eps
    bil(KS*2*s*dv,V,D);quad(KS*s*dv**2)
    def bv(c): nonlocal xx,xy,yy;x,z0,t=V;x_=x+z0*h;xy+=2*c*x_*t;yy+=c*t*t;xx+=2*c*x_*eps*u                         # v.S~v ; the oscillating part of v also contains eps u |grad z~|
    bv(KS*b);w=(eta*nu*C0)**.5;return np.linalg.eigvalsh(np.array([[xx/(eta*nu),xy/2/w],[xy/2/w,yy/C0]]))[1],a,b,xx,xy,yy
if __name__=='__main__':
    for r in (2600.,5000.,1e4,1e5,1e6,1e8,1e10,1e12): p,a,b,xx,xy,yy=price(r,2.4,4.8);print('r=%.4g: |U~| <= %.2e , |grad U~| <= %.2e ; coefficients %.2e %.2e %.2e ; p <= %.2e'%(r,a,b,xx,xy,yy,p))
