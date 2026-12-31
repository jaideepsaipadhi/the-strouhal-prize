"""922: the last inequality.  From the constants of the quadratic forms (917 section 4, 920), of the explicit part (917 section 3) and of the wake beyond R2 (farwake22.py) to the bound b of the quadratic term.
 Written from the statements of 922 and not from close18.py.  All quantities are for a force of norm 1 ; y = bound of |z|_+ , s = bound of |c| = (y (1-y))^(1/2).  Everything is nondecreasing in y and in s.
 usage: last.py"""
import numpy as np
eta,nu,C0,delta,Om=.3,.04,.002,.2,.3831607264698
T_=2*np.pi/Om; cW=(eta*nu)**-.5; GN=.17093; sig0=.05; lam=.03; c14=1.6
p,q,s_,t_=100.,300.,20.,200.; R1=1400.; r1=250.; rX,rY=12441.,1.9e8
S5=lambda t:np.clip(t,0,1)**3*(10-15*np.clip(t,0,1)+6*np.clip(t,0,1)**2)
S5a=lambda t:30*np.clip(t,0,1)**2*(1-np.clip(t,0,1))**2
S5b=lambda t:60*np.clip(t,0,1)*(1-np.clip(t,0,1))*(1-2*np.clip(t,0,1))
eps0=lambda r:20*(np.maximum(r/400,1)**.8-1-.8*np.log(np.maximum(r/400,1)))
w0=lambda r:delta*(4.25*.676+eps0(np.asarray(r,float)))                                      # .676 <= p of Lemma 5 for r > 250
UP=1+1e-5                                                                                    # for maxima that are taken on fine grids

def hardy(L):
    """best constant in |int_y^inf g| <= C |y g| for g supported in (s, s e^L):  1/C^2 = 1/4 + om^2 , tan(om L) = 4 om/(4 om^2 - 1)"""
    f=lambda o:np.cos(o*L)+(1/(4*o)-o)*np.sin(o*L);a,b=1e-6,np.pi/L                          # the first zero
    g=np.linspace(a,b,100001);v=f(g);i=int(np.argmax(v<0));a,b=g[i-1],g[i]
    for _ in range(80): m=.5*(a+b);a,b=(m,b) if f(m)>0 else (a,m)
    return (.25+a*a)**-.5

def cutoff():
    """zeta = 1 - A(x) B(y):  ( int sup_y |grad zeta|^2 dx )^(1/2) and ( int sup_y (y |second derivatives|)^2 dx )^(1/2) (upper bounds: suprema of the factors)"""
    L=np.log(t_/s_);v=np.linspace(0,1,200001);y=s_*np.exp(L*v);B1=(S5a(v)/L/y).max()*UP;yB1=(S5a(v)/L).max()*UP;yB2=(abs(S5b(v)/L**2-S5a(v)/L)/y).max()*UP
    u=(np.arange(20000)+.5)/20000;h=(q-p)/20000;A,A1,A2=1-S5(u),S5a(u)/(q-p),abs(S5b(u))/(q-p)**2;two=lambda f0,f:(2*UP*(p*f0**2+(f*f).sum()*h))**.5
    return two(B1,np.hypot(A1,A*B1)),two(yB2,t_*A2+2*A1*yB1+A*yB2)

def reach(c=.25):
    """rho: ( int sup_y theta |V2|^2 dx )^(1/2) <= rho (|f1| + |f2|) for forces inside the box |x| < q, |y| < t ; theta = 1 - eta^4.   |V2| <= (2t)^(1/2)/(pi (|x| - q)) everywhere, and half of (2t)^(1/2)/(pi d) for |y| > c x (d: distance to the box)"""
    e=lambda r:np.cos(np.pi/2*S5(np.log(np.maximum(r,1e-9)/R1)/np.log(3.)));phi=lambda r:np.sqrt(1-e(r)**4);rb=np.hypot(q,t_)
    r=np.geomspace(R1,R1*1e6,40001);o=phi(r)/(2*np.pi*(r-rb));o=np.maximum.accumulate(o[::-1])[::-1]*(1+1e-3)      # sup over the points farther out
    x=np.geomspace(1.,R1*1e6,40001);O=np.interp(x,r,o);W=np.where(x>q,phi(x*(1+c*c)**.5)/(np.pi*np.maximum(x-q,1e-9)),0);W[x*(1+c*c)**.5<R1]=0
    dx=np.diff(x);up=lambda f:(np.maximum(f[1:],f[:-1])*dx).sum()+f[-1]*x[-1]*1.01;return (2*t_*(up(np.maximum(O,W)**2)+up(O**2)+2*O[0]**2))**.5

def constants(**kw):
    """the constants of the paper (Propositions 4.1 - 4.5, Table 1, Lemma 6.4): upper bounds that contain all losses.
    They come from 917, sections 3 and 4:  t_j of the cells x (factor of the group)^2 x 1.012 , rounded up ; 1.012/.028 for the strain ; 1.004 for the others"""
    c=dict(t1=811.,t2=5.54,t3=5.37,t4=4.87,t5=.153,t6=.060,t7=10.2,t8=2.34,t9=25020.,t10=277.,a=1.115e7,b=5.17e5,da=22.3,db=1.45,a1=1.55e6,b1=1.11e5,d1=553.,A2=829.,MX=5.70e7)
    c.update(kap=36.15+.2,j2=32.5,E=12.1,Ce=22.2,z4=228.7,D=6.72,D2=3480.,Xt=32.5*90.1,R=.1374)
    c.update(oT=.0123,oF=.0037,uz=.135,u2z=.0027,umax=2.31,CA=18.7,CB=2.07,CA2=44.,CB2=103.,NA=1.7)      # flow outside the box ; explicit part far out
    c.update(Ta=2.,Tb=1.7,F1=1.26,F2=.06,Sf=1.4,cw=1.02,h3=.007,h4=.005,h5=.01);c.update(kw);return c
def table917(P=.004):
    """the same constants from the numbers of 917 without rounding, for comparison"""
    f=1+3*P;g=lambda fac,**d:{k:fac**2*f*v for k,v in d.items()};c={}
    for q in (g(1.0446,a1=1.4e6,b1=1e5,d1=500.,A2=750.,MX=4.8e7*1.0752),g(1.0005,t1=800.,t3=5.3,t8=2.3),g(1.0569,t2=4.9,t4=4.3,t5=.135,t6=.053,t7=9.),g(1.0004,t9=24700.,t10=273.,a=1.1e7,b=5.1e5,da=22.,db=1.43)): c.update(q)
    c.update(kap=f/.028+.2,j2=32.3*(1+P),E=12.05*(1+P),Ce=22.1*(1+P),z4=228.2*(1+P/2),D=6.69*(1+P),D2=3466.*(1+P),Xt=2905.5*(1+P),R=.1371*(1+P/2));return c
CH=hardy(np.log(t_/s_));DZ,DDZ=cutoff();RHO=reach()

def parts(c,y,s):
    """all terms of the last inequality ; y stands for mu"""
    r=lambda k:c[k]**.5*y;g=c['cw']+2*c['E']*s;j=c['j2']*y;Tg=(eta*nu)**.5*g;gn=GN**.5
    def sections(G):
        F1=(2**.5*r('t1')+(p+q)**.5*(r('t3')+CH*r('t4'))+2*(2*(q-p))**.5*r('t5')+4*q**.5*r('t6')+8**.5*c['oF']*j+2*(Tg+nu*G)*(DZ+DDZ))
        F2=((2*(q-p))**.5*r('t2')+2*(2*q)**.5*r('t6')+2*c['oF']*j+2*(Tg+nu*G)*DZ)
        T0=r('t7')+c['Tb']*y+2**.5*r('t8')+Tg+2**.5*c['oT']*j;T11=r('t9')+c['Ta']*y;T11y=2*(c['uz']+c['u2z'])*G+r('t10')+2*r('t6')+y+.01*G
        L=(2*nu)**-.5*T0+.5*(T11*T11y)**.5+3*(c['h3']*c['h4'])**.5+.7*(2*nu)**-.5*c['h4'];Fa,Fb=F1+c['F1']*y,F2+c['F2']*y
        return dict(F1=F1,F2=F2,T0=T0,T11=T11,T11y=T11y,M1=Fa+.5*Fb+L,M2=.5*(Fa+Fb)+L,S=RHO*(F1+F2)+L+c['Sf']*y)
    X=c['kap']*y*y                                                                            # energy inequality: smallest fixed point, from below
    for _ in range(400): VW=(eta*X+C0*j*j)**.5;X=c['kap']*y*y+c['cw']*VW+2*s*c['Ce']*y+c['h5']*sections((X/nu)**.5)['S']+3e-4*(X/nu)**.5
    X*=1+1e-9;G=(X/nu)**.5;o=sections(G);M1,M2,S=o['M1'],o['M2'],o['S']
    m=c['umax']*j+r('A2');sup2=j*j+2*T_*(m*G+g*VW);v4=(GN*sup2)**.5*G                          # v4 = |v~|_4^2
    Na,Nb,Da,Db=r('a'),r('b'),r('da'),r('db');La,Lb=gn*Na*(G+Da),gn*Nb*(G+Db)                    # |k a|_4^2 , |k b|_4^2
    Lab=gn*(Na*Nb*(G*G/2+G*np.hypot(Da,Db)+Da*Db))**.5                                         # |k a|_4 |k b|_4 :  |grad a| |grad b| <= G^2/2
    near=.5*cW*gn*(c['a1']+c['b1'])**.5*y*(G+r('d1'));mid=cW*(Lab+.5*Lb);far=cW*(M1+.5*M2)*S
    aa=(c14*(La**2/w0(r1)+M1**3*G*IW**.5))**.5;aX=4*c14**.5*s*M1*(c['CA']**2*I1(rX)+c['CA2']**2*I1(rY))**.5
    XF=2*cW*s*(2*(M1+M2)*(c['CB']*rX**-.5+c['CB2']*rY**-.5)+S*c['NA']);cross=cW*((La+Lb)*v4+(M1*M1+S*S)*j*G)**.5
    XX=2*cW*c['z4']**2*s*s;Xv=2*cW*s*(c['Xt']+c['MX']**.5)*y;oo=.5*cW*v4;fr=4*c['D2']*C0**-.5*s*s;dv=2*c['D']*s/Om*(g+cW*(nu*G+j+m))
    A=aa+aX;V=XX+Xv+XF+oo+np.hypot((near**2+mid**2+far**2)**.5+lam**.5*A,cross);N=((V*V+A*A+fr*fr)**.5+dv)/(1-sig0)**.5
    # the same without the part H, in the weaker norm
    XH=2*cW*c['CA']*s*M1*(2*(1+np.log(3.)))**.5;Vw=XX+Xv+XF+XH+oo+(near**2+(.5*cW*(La+Lb))**2+far**2+cross**2)**.5;Nw=(Vw**2+fr**2)**.5+dv
    # norms of the new H:  k_4 a^2 + 4 k' a A
    a6=(M1*M1*G)**(1/3);A6=((c['NA']*s)**2*(5*s))**(1/3);eA=4*(np.pi/2*1.875/np.log(3.))/R1*Na;dA=4*1.875/np.log(3.)/rX*(6*rX)**.5*c['NA']*s
    H3=a6**2+4*a6*A6;H4=2*a6*G+a6*eA+4*(a6*5*s+A6*G)+a6*dA;H5=(2*M1*G+M1*eA)+4*(M1*5*s+c['NA']*s*G)+M1*dA
    o.update(N=N,Nw=Nw,G=G,X=X,VW=VW,sup=sup2**.5,v4=v4**.5,near=near,mid=mid,far=far,a2=aa,aX=aX,XF=XF,cross=cross,XX=XX,Xv=Xv,oo=oo,fr=fr,dv=dv,H3=H3,H4=H4,H5=H5,La=La,Lb=Lb,Lab=Lab);return o

def _I():
    x=np.geomspace(R1,1e12,200001);f=w0(x)**-2;return 2*(f[:-1]*np.diff(x)).sum()+2*R1*w0(R1)**-2+2*f[-1]*x[-1]/.5
IW=_I()                                                                                       # int w0(max(|x|,R1))^-2 dx
def I1(a):
    """2/w0(a) + 2 int_a^inf dx/(x w0(x))"""
    x=np.geomspace(a,a*1e12,200001);f=1/w0(x);return 2/w0(a)+2*(f[:-1]*np.diff(np.log(x))).sum()+2*f[-1]/.7

def sup(c,key='N',n=500):
    """upper bound for all y in [0,1]: on every interval the right end of y and the largest s"""
    Y=np.linspace(0,1,n+1);best=(0,0)
    for a,b in zip(Y[:-1],Y[1:]): s=.5 if a<=.5<=b else max((a*(1-a))**.5,(b*(1-b))**.5);best=max(best,(float(parts(c,b,s)[key]),float(b)))
    return best
if __name__=='__main__':
    F=2.04e-7;c=constants();bad=[k for k,v in table917().items() if v>c[k]*(1+1e-12)];print('constants of 917 (with P = .004) that exceed the rounded ones:',bad)
    print('Hardy constant %.5f ; zeta: %.5f , %.5f ; rho %.5f ; int w0^-2 %.5g'%(CH,DZ,DDZ,RHO,IW));q1=1-c['R']
    b,yb=sup(c);bw=sup(c,'Nw')[0]/q1**2;b/=q1**2;phi=(1-(1-4*b*F)**.5)/(2*b);print('b <= %.5g (mu = %.3f) ; weaker norm %.5g ; 4 b F = %.4f , allowed F = %.4g ; radius phi = %.4g'%(b,yb,bw,4*b*F,1/(4*b),phi))
    print('the set of forces is mapped into itself if these numbers are at most 1:  %s'%' '.join('%.3f'%v for v in ((1+max(bw-b,0)*phi)/c['cw'],*[sup(c,k)[0]*phi/q1/c[n] for k,n in (('H3','h3'),('H4','h4'),('H5','h5'))])))
    o=parts(c,yb,(yb*(1-yb))**.5);print('  '+'  '.join('%s %.4g'%kv for kv in o.items()));o=parts(c,1.,0.);print('mu = 1: '+'  '.join('%s %.4g'%kv for kv in o.items()));print({k:float(v) for k,v in c.items()})
