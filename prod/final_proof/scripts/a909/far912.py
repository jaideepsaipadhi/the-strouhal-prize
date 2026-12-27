"""912: the steady abstract part v0 = (a,b) = steady part of J z0 beyond a box |x|<q, |y|<t, from quadratic-form constants (const912.py) and Lemma 1 (Oseen flow driven by forces in L^1_x L^2_y and tensors in L^2),
 and the closing inequality of 911 with these bounds.   All lengths of v0 are given per unit y = |z0|_+ ; y itself enters through the gradient G and the force T_g only.
 usage: far912.py LOG [bXX R La Ce]      LOG = output of const912.py (w8.sh).   Tries all boxes and all radii p of the partition eta(r)^2 + (1-eta(r)^2) found in LOG (eta = 1 for r<p, 0 for r>3p)."""
import sys,re,numpy as np,scipy.linalg as sl
eta,nu,C0,delta,Om=.3,.04,.002,.2,.38316;T_=2*np.pi/Om
BOXES={'b6':(200,600,40,400),'b7':(150,450,30,300),'b9':(60,180,15,150),'b10':(100,300,20,200),'b11':(100,300,20,400),'b12':(150,450,20,400)}
def S5(t): t=np.clip(t,0,1);return t**3*(10-15*t+6*t*t),30*t*t*(1-t)**2,60*t*(1-t)*(1-2*t)
def read(f): return {m[1].strip():float(m[2])**.5 for m in re.finditer(r'^(.*?): largest ratio (\S+) ,',open(f,errors='replace').read(),re.M)}
def hardy(s,t,n=1500):
    """best constant C in  | int_y^inf g |_2 <= C | y g |_2  for g supported in (s,t)  =  sup | chi/y |_(s,t) / | chi' |_(0,t) , chi(0)=0"""
    L=np.log(t/s);y=np.r_[np.linspace(0,s,200)[:-1],s*np.exp(np.linspace(0,L,n))];h=np.diff(y);ym=(y[1:]+y[:-1])/2;N=len(y);K=np.zeros((2,N));K[0,:-1]+=1/h;K[0,1:]+=1/h;K[1,:-1]=-1/h;M=np.zeros((2,N))
    for g in (-3**-.5,3**-.5): p=ym+g*h/2;w=h/2*(p>s)/p**2;a=(y[1:]-p)/h;c=1-a;M[0,:-1]+=w*a*a;M[0,1:]+=w*c*c;M[1,:-1]+=w*a*c
    K,M=K[:,1:],M[:,1:];c=sl.cholesky_banded(np.vstack([np.r_[0,K[1,:-1]],K[0]]));x=y[1:]**.5
    for _ in range(400): z=M[0]*x;z[:-1]+=M[1,:-1]*x[1:];z[1:]+=M[1,:-1]*x[:-1];x=sl.cho_solve_banded((c,False),z);x/=abs(x).max()
    z=M[0]*x;z[:-1]+=M[1,:-1]*x[1:];z[1:]+=M[1,:-1]*x[:-1];k=K[0]*x;k[:-1]+=K[1,:-1]*x[1:];k[1:]+=K[1,:-1]*x[:-1];return (x@z/(x@k))**.5
def eps0(r): q=np.maximum(r/400,1.);return 20*(q**.8-1-.8*np.log(q))
def w0(r): return delta*(.98*4.25+eps0(r))                                              # weight of |curl(U0.grad psi)|^2 in the test norm, r > 170 ; |d_1 s_1| <= 1.16 |curl(U0.grad sigma)|_1 up to small terms, since U0 >= 0.86 there
def etas(r,p): return np.cos(np.pi/2*S5(np.log(np.maximum(r,1e-9)/p)/np.log(3.))[0])
def box(c,n):
    p,q,s,t=BOXES[n];L=np.log(t/s);g=lambda k:c[n+' '+k];y=np.geomspace(s*.999,t*1.001,4000);b,b1,b2=S5(np.log(y/s)/L);B1,B2=b1/L/y,abs(b2/L**2-b1/L)/y**2;x=np.linspace(p,q,2001);a,a1,a2=S5((x-p)/(q-p));A,A1,A2=1-a,a1/(q-p),abs(a2)/(q-p)**2;i=lambda f:2*(np.trapezoid(f,x));m1,m2=B1.max(),(y*B2).max()
    dz=(i((A1+A*m1)**2)+2*p*m1**2)**.5;dd=(i((t*A2+A*m2)**2)+2*p*m2**2)**.5                    # (int sup_y |grad zeta|^2 dx)^(1/2) , (int sup_y (y |second derivatives|)^2 dx)^(1/2)
    f1=2**.5*g('end')+(p+q)**.5*(g("side 2bB'")+hardy(s,t)*g("side ybB''"))+2*(2*(q-p))**.5*g("yA''Bb")+(2*q)**.5*(g('R1')+2*g('R3'));f2=(2*(q-p))**.5*g('f2')+(2*q)**.5*g('R2')
    return dict(p=p,q=q,s=s,t=t,f1=f1,f2=f2,dz=dz,dd=dd,t11=g('T11'),t12=g('T12'),t11y=g('T11y'),nu=g('nu'))
def reach(d,p):
    """( int sup_y [(1-eta^2) |V2|]^2 dx )^(1/2) for V2 driven by forces of norm 1 in the box: |V2| <= (2t)^(1/2)/(pi d) in the wake at distance d = x - q, <= (2t)^(1/2)/(2 pi dist) elsewhere"""
    x=np.geomspace(p*.02,p*1e4,6000);rb=np.hypot(d['q'],d['t']);r=np.geomspace(p,p*1e4,6000);h=(1-etas(r,p)**2)/np.maximum(r-rb,1e-9);h=np.maximum.accumulate(h[::-1])[::-1];o=np.interp(x,r,h)/(2*np.pi);w=(1-etas(x,p)**2)/np.maximum(x-d['q'],1e-9)/np.pi
    return (2*d['t']*(np.trapezoid(np.maximum(o,w)**2,x)+np.trapezoid(o**2,x)+2*x[0]*o[0]**2))**.5
def far(d,G,Tg,osc):
    """bounds per unit y (G, Tg also per unit y): section norm mu of V1, part of | sup_y |V2| |_(L^2_x) due to tensors, forces f1, f2"""
    Ta=8.;fa=3.;k=(2*nu)**-.5;t12=d['t12']+2**.5*d['nu']+Tg+osc;u1max=2/d['p']**.5              # Ta, fa: section 5
    f1=d['f1']+fa+Tg*(2*d['dz']+2*d['dd'])+2*nu*G*(d['dz']+d['dd']);f2=d['f2']+Tg*2*d['dz']+2*nu*G*d['dz'];t11=d['t11']+Ta;t1y=2*u1max*G/2**.5+d['t11y']+.5;return f1+.5*f2+k*t12+.5*(t11*t1y)**.5,.5*(t11*t1y)**.5+k*t12,f1,f2
if __name__=='__main__':
    c=read(sys.argv[1]);bXX,R,La,Ce=[float(v) for v in (sys.argv[2:]+['1.49e5','.033','2','4.6'][len(sys.argv)-2:])];mu2,j2,m_,cX,E=6.65,264**.5,120**.5,1664.,6.9;cN=(4*eta*nu)**-.5;cg=.1709**.5;c_=.95*.85*eta*nu
    def grad(y):
        """G = |grad v|_2 (all harmonics, steady part included) from the energy identity ; L^4 norm of the oscillating part (Lemma V)"""
        s=np.sqrt(y*(1-y));g=La+2*E*s;X=mu2*y*y
        for _ in range(300): X=mu2*y*y+La*np.sqrt(eta*X+C0*(j2*y)**2)+2*s*Ce*y
        dv=np.sqrt(X/nu);sup=np.sqrt((j2*y)**2+2*T_*(m_*y*dv+g*np.sqrt(eta*X+C0*(j2*y)**2)));return dv,(.1709*sup**2*dv**2)**.25,g
    Y=np.linspace(.02,1,99);GR=[grad(y) for y in Y];best=[]
    N13=(c['a r<170']**2+c['b r<170']**2)**.5                                         # r < 170: the weight w0 is not used there
    for n in BOXES:
        if n+' end' not in c: continue
        d=box(c,n);osc=2*2**.5*j2*{'b9':.045,'b10':.02,'b11':.02}.get(n,.004)
        for p in sorted({int(k.split()[-1]) for k in c if k.startswith('a eta')}):
            if p<1.5*d['q']: continue
            rc=reach(d,p);Na,Nb,Da,Db=[c['%s %s %d'%(a,e,p)] for a,e in (('a','eta'),('b','eta'),('a','deta'),('b','deta'))];x=np.geomspace(p,1e9,4000);I=2*np.trapezoid(w0(x)**-2,x)+2*p*w0(p)**-2;res=[]
            for y,(G,v4,g) in zip(Y,GR):
                s=np.sqrt(y*(1-y));mu,ST,f1,f2=far(d,G/y,(eta*nu)**.5*g/y,osc);S=rc*(f1+f2)+ST;Qf=mu*S*y*y;ga=np.linspace(0,1,41);Qn=cg*np.sqrt(Na*Nb*(ga*G+Da*y)*(np.sqrt(1-ga**2)*G+Db*y)).max()*y;Q12=Qn+Qf;near=.5*cg*N13*y*G;T11=1.16*((cg*Na*y*(G+Da*y))**2/w0(170.)+(mu*y)**3*G*I**.5)**.5;D=((near**2+Q12**2)/c_+T11**2)**.5
                v0=(cg*(Na**2+Nb**2)**.5*y*(G+Da*y))**.5;cross=2*cN*(v0*v4+(mu*y)*(j2*y*G)**.5);res.append((4*bXX*s*s,4*cN*cX*y*s,D,cross,cN*v4**2,G,mu,S,Qn,Qf,near/c_**.5,T11,f1,f2,rc*(f1+f2)))
            r=np.array(res);t=r[:,:5].sum(1);i=t.argmax();best.append((t[i]/(1-R)**2,n,p,i,r))
    best.sort(key=lambda v:v[0])
    for b,n,p,i,r in best[:6]: print('box %s, p = %d: b = %.3e, allowed |F| = 1/(4b) = %.2e at y=%.2f: explicit %.2e + mixed %.2e + steady %.2e + cross %.2e + oscillating %.2e'%(n,p,b,1/(4*b),Y[i],*r[i,:5]))
    b,n,p,i,r=best[0]
    for j in (i,len(Y)-1): y=Y[j];print('  y=%.2f: G %.1f ; per unit y: forces %.0f, %.0f, sections of V1 %.0f, sup V2 %.1f (box %.1f) ; |ab| near %.0f far %.0f, dual norm of v0 x v0 %.2e (r<170 %.2e, T11 %.2e), cross %.2e'%(y,r[j,5],r[j,12],r[j,13],r[j,6],r[j,7],r[j,14],r[j,8],r[j,9],r[j,2],r[j,10],r[j,11],r[j,3]))
