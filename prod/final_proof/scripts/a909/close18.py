"""917: the closing inequality with guaranteed constants.   All quantities per unit ||f|| = 1 ; y = |z|_+ , s = sqrt(y(1-y)) , |c| <= s.
 Input (environment T, 'name:value,...'): the numbers t_j for which  q_j(v) <= t_j |z|_+^2  is proved with the cells (w917.py, cellm.py), and the constants found by hand or from the explicit fields:
   KS (1/mu^2), j2, E, Ce, z4 (L^4 norm of the explicit part), Dd (its term with the frequency), R, Xt, MX (|Xc| times the oscillating / steady abstract part), umax = max |U - e1| , ...
 The test field s has the independent parts  (eta nu)^(1/2)|grad s_steady| , (eta nu)^(1/2)|grad s~| , C0^(1/2)|s~| and the strong norm of its steady part ;  the terms are paired with these parts, so
     b = [ (A1 + ((AW + lam^(1/2) aa)^2 + cross^2)^(1/2))^2 + aa^2 + (delta-term)^2 ]^(1/2) + (delta v) ,  A1 = tensors with the explicit part and v~ x v~ ,  AW = v0 x v0 without a^2 , aa = the term a^2 (strong norm, which contains the part lam of the viscous one).
 prints the largest b and the allowed error 1/(4b)."""
import sys,os;import numpy as np
from far912 import S5,hardy,eps0
eta,nu,C0,delta,Om=.3,.04,.002,.2,.3831607264698;T_=2*np.pi/Om;cN=(4*eta*nu)**-.5;cW=(eta*nu)**-.5;GN=.17093**.5                              # 2/|Q|_2^2 = 0.170927, rounded up
D0=dict(KS=.028,C3=.17,j2=32.2,fa=1.25,fb=.05,Ta=1.94,Tb=1.44,E=8.75,Ce=12.,z4=205.,Dd=1.87e5,D=6.43,R=.05,Xt=2200.,MX=6e6,umax=1.25,A2=60.,uz=.2,u2z=.02,oscT=.05,oscF=.02,s0=.05,lam=.1,R2=209999.,
        end=4600.,f2=20.,side1=7.,side2=5.,yA2=.5,T11=21000.,T12=15.,T11y=150.,a=2.3e6,b=5.3e5,da=32.,db=5.4,Rt=.015,nuT=.5,a1=1.5e6,b1=1e5,d1=600.,R700=700.,p1=.75,r1=250.,ca=1.42,H=0.,CA=17.5,CB=2.,CA2=44.,CB2=103.,NA=1.7,rX=12441.,rY=1.9e8)
def cut(p=100.,q=300.,s=20.,t=200.):
    """box of 912: norms of the cut-off function zeta = 1 - A(x) B(y)"""
    L=np.log(t/s);yy=np.geomspace(s*.999,t*1.001,4000);b,b1,b2=S5(np.log(yy/s)/L);B1,B2=b1/L/yy,abs(b2/L**2-b1/L)/yy**2;x=np.linspace(p,q,2001);a,a1,a2=S5((x-p)/(q-p));A,A1,A2=1-a,a1/(q-p),abs(a2)/(q-p)**2;i=lambda f:2*np.trapezoid(f,x);m1,m2=B1.max(),(yy*B2).max()
    dz=(i((A1+A*m1)**2)+2*p*m1**2)**.5;dd=(i((t*A2+2*t*A1*m1+A*m2)**2)+2*p*m2**2)**.5;return dict(p=p,q=q,s=s,t=t,dz=dz,dd=dd,H=hardy(s,t))
def phi(r,p): return np.sqrt(1-np.cos(np.pi/2*S5(np.log(np.maximum(r,1e-9)/p)/np.log(3.))[0])**4)                 # (1 - eta^4)^(1/2)
def reach(d,p):
    """( int sup_y [phi |V2|]^2 dx )^(1/2) for V2 driven by forces of norm 1 (in L^1_x L^2_y) inside the box |x|<q, |y|<t (Lemma 1.4 of 912): |V2| <= (2t)^(1/2)/(pi d) for |x| >= q + d , and <= (2t)^(1/2)/(2 pi dist) outside the wake"""
    x=np.geomspace(p*.02,p*1e4,6000);rb=np.hypot(d['q'],d['t']);r=np.geomspace(p,p*1e4,6000);h=phi(r,p)/np.maximum(r-rb,1e-9);h=np.maximum.accumulate(h[::-1])[::-1];o=np.interp(x,r,h)/(2*np.pi);w=phi(x,p)/np.maximum(x-d['q'],1e-9)/np.pi
    return (2*d['t']*(np.trapezoid(np.maximum(o,w)**2,x)+np.trapezoid(o**2,x)+2*x[0]*o[0]**2))**.5
def total(c,y,parts=False,s=None):
    """the bound b for given y ; it is nondecreasing in y and in s (s = sqrt(y(1-y)) unless given)"""
    d=cut();s=np.sqrt(y*(1-y)) if s is None else s;g=1+2*c['E']*s;mu2=1/c['KS']+c['C3'];j2=c['j2'];X=mu2*y*y
    for _ in range(400): X=mu2*y*y+np.sqrt(eta*X+C0*(j2*y)**2)+2*s*c['Ce']*y+c['H']*y                      # energy identity ; H: the pairing of the far part d_1(a^2) of the force with v
    G=np.sqrt(X/nu);vW=np.sqrt(eta*X+C0*(j2*y)**2);m=(c['umax']*j2+c['A2']**.5)*y;sup=np.sqrt((j2*y)**2+2*T_*(m*G+g*vW));v4=(GN**2*sup**2*G**2)**.25
    # steady part beyond the box
    r=lambda k:c[k]**.5*y;Tg=(eta*nu)**.5*g;osc=2**.5*c['oscT']*j2*y;oscF=c['oscF']*j2*y
    f1=2**.5*r('end')+(d['p']+d['q'])**.5*(r('side1')+d['H']*r('side2'))+2*(2*(d['q']-d['p']))**.5*r('yA2')+2*2**.5*(2*d['q'])**.5*r('Rt')+Tg*(2*d['dz']+2*d['dd'])+2*2**.5*oscF+2*nu*G*(d['dz']+d['dd'])
    f2=(2*(d['q']-d['p']))**.5*r('f2')+2*(2*d['q'])**.5*r('Rt')+Tg*2*d['dz']+2*oscF+2*nu*G*d['dz']
    fa=c['fa']*y;Ta=c['Ta']*y;Tay=.1*(G+9.2*y)                      # the wake term beyond R2: force and tensor (Lemma 9A)
    f1+=fa;f2+=c['fb']*y;t11=r('T11')+Ta;t11y=2*(c['uz']+c['u2z'])*G+r('T11y')+Tay+2*r('Rt');k=(2*nu)**-.5;TT=r('T12')+c['Tb']*y+2**.5*r('nuT')+Tg+osc;mu=f1+.5*f2+k*TT+.5*(t11*t11y)**.5
    ST=k*TT+.5*(t11*t11y)**.5;p=c['R700'];S=reach(d,p)*(f1+f2)+ST;secb=.5*(f1+f2)+k*TT+.5*(t11*t11y)**.5
    # v0 x v0 , tested with the steady part of s:  1 = t1 + t2 + t3 , t1 = eta1^4 (r < 1.32 r1), t2 = eta^4 - t1 , t3 = 1 - eta^4 ;  |sum t_i T|^2 <= sum t_i |T|^2.   a^2 d_1 s_1 outside t1: strong norm ; everything else: |grad s|
    Na,Nb,Da,Db=r('a'),r('b'),r('da'),r('db');L4=lambda N,D_:(GN*N*(G+D_))**.5;w0=lambda x:delta*(4.25*c['p1']+eps0(x))
    x=np.geomspace(p,1e9,4000);I=2*np.trapezoid(w0(x)**-2,x)+2*p*w0(p)**-2+2*w0(1e9)**-2*1e9/.58       # convex integrand: the trapezoidal sum is an upper bound ; last term: beyond 1e9, where w0 grows at least like x^0.79
    N17=(c['a1']+c['b1'])**.5*y;D17=c['d1']**.5*y;near=.5*GN*N17*(G+D17)*cW;mid=(L4(Na,Da)*L4(Nb,Db)+.5*L4(Nb,Db)**2)*cW;far=(mu+.5*secb)*S*cW
    aa=c['ca']*((L4(Na,Da)**4/w0(c['r1']))+(mu**3*G*I**.5))**.5
    # Lemma 17: steady products with the explicit part for r > rX (CA, CB: r^(1/2)|X_s| , r|B| ; the second pair of constants for r > rY ; NA: norm on vertical lines)
    I1=lambda a:2/w0(a)+2*np.trapezoid(1/w0(np.geomspace(a,a*1e8,2000)),np.log(np.geomspace(a,a*1e8,2000)))+2/(.79*w0(a*1e8));aX=4*c['ca']*s*mu*(c['CA']**2*I1(c['rX'])+c['CA2']**2*I1(c['rY']))**.5;XF=2*cW*s*((mu+secb)*2*(c['CB']*c['rX']**-.5+c['CB2']*c['rY']**-.5)+S*c['NA']);aa=aa+aX
    v0=(L4(Na,Da)**2+L4(Nb,Db)**2)**.5;cross=2*cN*(v0**2*v4**2+(mu**2+S**2)*(j2*y*G))**.5
    dl=2*c['D']*s/Om*(g+cW*(nu*G+j2*y+m));q=np.array([4*cN*c['z4']**2*s*s,4*c['Dd']*s*s,4*cN*s*(c['Xt']+c['MX']**.5)*y+XF,cN*v4**2,dl,(((near**2+mid**2+far**2)**.5+c['lam']**.5*aa)**2+cross**2)**.5]);b=(((q.sum()-q[1]-q[4])**2+aa**2+q[1]**2)**.5+q[4])/(1-c['s0'])**.5/(1-c['R'])**2;q=np.r_[q,near,mid,far,aa,cross,aX,XF]
    return (b,q,dict(G=G,v4=v4,v0=v0,mu=mu,S=S,f1=f1,f2=f2,sup=sup,TT=TT,t11=t11,t11y=t11y)) if parts else b
def sup_b(c,n=500):
    """upper bound for all y in [0,1]: on [y_i, y_(i+1)] the value at y_(i+1) with the largest s of the interval"""
    Y=np.linspace(0,1,n+1);return max((total(c,b,s=.5 if a<=.5<=b else max(np.sqrt(a*(1-a)),np.sqrt(b*(1-b)))),b) for a,b in zip(Y[:-1],Y[1:]))
if __name__=='__main__':
    c=dict(D0);c.update({k:float(v) for k,v in (p.split(':') for p in os.environ.get('T','').split(',') if p)});Y=np.linspace(.02,1,99);B=[total(c,y) for y in Y];i=int(np.argmax(B));b,q,o=total(c,Y[i],True)
    print('b = %.4g , allowed |F| = %.3g  at y = %.2f'%(b,1/(4*b),Y[i]))
    if os.environ.get('SUP'): B_,y_=sup_b(c);print('for all y: b <= %.5g  (interval ending at y = %.3f) , allowed |F| = %.4g'%(B_,y_,1/(4*B_)))
    print('  '+'  '.join('%s %.2e'%(n,v) for n,v in zip(('XX','delta','Xv','osc^2','delta v','v0v0 + v0v~','(near','mid','far','a^2','v0v~)','far X: strong','other'),q)));print('  '+'  '.join('%s %.3g'%kv for kv in o.items()))
    if len(sys.argv)>1:
        for k in D0:
            o=[]
            for f in (1.5,3.): c2=dict(c);c2[k]*=f;o.append('%.3g'%(1/4/max(total(c2,y) for y in Y[::4])))
            print('   %-6s %-9.4g x 1.5, 3: %s'%(k,c[k],' '.join(o)))
