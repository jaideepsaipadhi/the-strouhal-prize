"""923: the vorticity of the computed flow U on the axis y = 0 and the price of the field U# in the multiplier J (Section 12 of the paper), with guaranteed bounds.
 (1) On the axis every even harmonic of the stream function vanishes, so  - r^2 W_k = d_theta^2 Psi_k .  With the spline S_k(rho,x) of harmonic k (sum of several files), G = C^-2 = 1/2.2^2 + r^2/(4(r+100)) and m = Theta_xx/Theta_x:
       theta = 0 , k >= 2 :  F_k := r^2 W_k = - S_xx(rho,0) G ;      k = 0 :  - S_xx(rho,0) G + sum kappa_i P_i,rho,rho(rho,0) ;       theta = pi :  - (S_xx - m S_x)(rho,1)/Theta_x^2 , k = 0: + m Pi/Theta_x^2 .
     On a cell S_x and S_xx are polynomials of degree 11 in rho.  Every other factor (G, m, Theta_x^-2, kappa_i P_i and their derivatives) is analytic in |rho - middle| < 0.2 and at most e^3 times its size there, and the cells are
     shorter than 0.011: so the factor differs by less than 1e-9 (theta = 0, k >= 2: degree 7) resp. 1e-12 of its size (degree 18 altogether) from a polynomial.  These errors are added.  Then (Ehlich and Zeller)
     max |F| <= ( max over the points cos(pi j/120) ) / cos(18 pi/240).
     Derivatives:  w = F/r^2 , w' = (F'-2F)/r^3 , w'' = (F''-5F'+6F)/r^4 , w''' = (F'''-9F''+26F'-24F)/r^5 .
 (2) Bounds of the oscillating velocity and its gradient (sum of the amplitudes, so also for the multiplication operators) in the first angular cell, from the coefficients of the derivatives of the splines (partition of unity).
 The jumps on the circles r = R_k are in circles.py , the sum of all terms in usharp.py .
 Arithmetic: extended precision (u = 5.5e-20) with a running error bound.       usage: axis.py MESH DATA OUT   (environment FLOW9 = all files of the flow with the localised wake, WAKE9)"""
import sys,os;HERE=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[HERE]
import numpy as np;from numpy import longdouble as LD
from scipy.special import erfc
PD=11;N=120;EZ=1/np.cos(18*np.pi/240)*(1+1e-9);U_=5.5e-20;Z=[np.load(f) for f in os.environ['FLOW9'].split(',')];wz=dict(np.load(os.environ['WAKE9']));dat=np.load(sys.argv[2]);pi=LD('3.14159265358979323846264338327950288')
kn=np.log(np.load(sys.argv[1]));kn=kn[kn<=np.log(201300.)+1e-9];NE=len(kn)-1;X=np.cos(np.pi*np.arange(N+1)/N)[::-1].astype(LD);X[0],X[-1]=-1,1
h=np.diff(kn).astype(LD)[:,None];u=kn[:-1].astype(LD)[:,None]+h*(1+X)/2;u=np.minimum(np.maximum(u,kn[:-1,None].astype(LD)),kn[1:,None].astype(LD));r=np.exp(u);rf=r.astype(float)
def basis(t,p,j,u):
    """B-splines of degree p that do not vanish on [t_j,t_j+1] at the points u (n, q), j (n) ; sums, products and quotients of positive numbers"""
    o=[np.ones(u.shape,LD)]
    for d in range(1,p+1):
        s=0
        for r_ in range(d):
            a,b=t[j+r_+1][:,None],t[j+r_+1-d][:,None];x=o[r_]/(a-b);o[r_]=s+(a-u)*x;s=(u-b)*x
        o.append(s)
    return np.stack(o,2)
def dcoef(c,e,t,p): w=(t[p+1:-1]-t[1:-p-1]).reshape((-1,)+(1,)*(c.ndim-1));d=p*(c[1:]-c[:-1])/w;return d,p*(e[1:]+e[:-1])/w+8*U_*abs(d),t[1:-1],p-1
def val(c,e,t,cell,der):
    """derivatives 0..der at the points: lists of values and of error bounds"""
    p=PD;o=[]
    for d in range(der+1):
        if d: c,e,t,p=dcoef(c,e,t,p)
        B=basis(t,p,cell+p,u);ix=cell[:,None]+np.arange(p+1);o.append((np.einsum('nqa,na->nq',B,c[ix]),np.einsum('nqa,na->nq',B,(e+60*U_*abs(c))[ix])))
    return o
# geometry on the axis
G=[1/LD('2.2')**2+r*r/(4*(r+100))];s_=r+100;G+=[r*r*(r+200)/(4*s_**2)];G+=[r*r*(r*r+300*r+40000)/(4*s_**3)];g3=r*r*((4*r*r+900*r+80000)*s_-3*r*(r*r+300*r+40000))/(4*s_**4);G+=[g3]          # d/d rho of G : r d/dr
C=1/np.sqrt(G[0]);d=LD('0.02');K=(pi/C-(1-d))/d;g=np.log(np.maximum(2*K,3));g=g+np.log(g)
for _ in range(60): g=g-(np.sinh(g)/g-K)/(np.cosh(g)/g-np.sinh(g)/g**2)
C1=-C**3*G[1]/2;g1=-pi*C1/(d*C*C)/(np.cosh(g)/g-np.sinh(g)/g**2);S_,H_=np.sinh(g),np.cosh(g);q=(1-d)+d*H_;Tx=C*q;m=d*g*S_/q;m1=(d*g1*S_+d*g*g1*H_)/q-m*d*g1*S_/q;Tx1=C1*q+C*d*g1*S_
F=np.zeros((NE,N+1,17,4),LD);E=np.zeros_like(F);P=np.zeros((NE,N+1,17,2),LD);PE=np.zeros_like(P);osc=np.zeros((NE,2,18,2))   # F: theta = 0 , derivatives 0..3 ; P: theta = pi , derivatives 0, 1 ; osc: amplitudes of |u~| , |grad u~|
for z in Z:
    c=z['c'][0];ks=np.log(z['rk']);nx=int(z['nxi']);t=np.r_[[ks[0]]*PD,ks,[ks[-1]]*PD].astype(LD);cell=np.searchsorted(ks,kn[:-1]+1e-10,side='right')-1;ok=cell<len(ks)-1;cell=np.where(ok,cell,0);assert np.all(kn[1:][ok]<=ks[cell[ok]+1]+1e-10)
    for a in range(c.shape[2]):
        k=(a+1)//2
        if abs(c[:,:,a]).max()==0 or k%2: continue
        i=0 if a==0 else k-1+(a+1)%2;f=1. if k==0 else 2**.5;c_=c[:,:,a].astype(LD);w2=PD*(PD-1)*LD(nx)**2;big=abs(c_)
        s,se=w2*(c_[:,1]/2-3*c_[:,0]/2),8*U_*w2*(big[:,1]+3*big[:,0]);v=val(s,se,t,cell,3);j=ok
        D=[-v[0][0]*G[0],-(v[1][0]*G[0]+v[0][0]*G[1]),-(v[2][0]*G[0]+2*v[1][0]*G[1]+v[0][0]*G[2]),-(v[3][0]*G[0]+3*v[2][0]*G[1]+3*v[1][0]*G[2]+v[0][0]*G[3])]
        DE=[v[0][1]*G[0],v[1][1]*G[0]+v[0][1]*G[1],v[2][1]*G[0]+2*v[1][1]*G[1]+v[0][1]*G[2],v[3][1]*G[0]+3*v[2][1]*G[1]+3*v[1][1]*G[2]+v[0][1]*G[3]]
        for q_ in range(4): F[j,:,i,q_]+=f*D[q_][j];E[j,:,i,q_]+=f*(DE[q_]+40*U_*abs(D[q_]))[j]
        s2,s2e=w2*(c_[:,-2]/2-3*c_[:,-1]/2),8*U_*w2*(big[:,-2]+3*big[:,-1]);s1,s1e=-PD*nx*c_[:,-1],8*U_*PD*nx*big[:,-1];v=val(s2,s2e,t,cell,1);w=val(s1,s1e,t,cell,1);Q=1/Tx**2;Q1=-2*Tx1/Tx**3
        e0,e1=v[0][0]-m*w[0][0],v[1][0]-m*w[1][0]-m1*w[0][0];x0=v[0][1]+m*w[0][1]+1e-12*(abs(v[0][0])+m*abs(w[0][0]));x1=v[1][1]+m*w[1][1]+m1*w[0][1]+1e-12*(abs(v[1][0])+m*abs(w[1][0])+m1*abs(w[0][0]))
        P[j,:,i,0]-=f*(e0*Q)[j];P[j,:,i,1]-=f*(e1*Q+e0*Q1)[j];PE[j,:,i,0]+=f*(x0*Q)[j];PE[j,:,i,1]+=f*(x1*Q+x0*abs(Q1))[j]
# explicit part of the steady flow
y=u/2;Pi=0;Prr=0;pab=0
for k,n,j,c in zip(dat['kind'],dat['hn'],dat['hj'],dat['hc']):
    c=-2*LD(float(dat['p0']))/pi if (n,j)==(0,1) else LD(c);be,rm=(float(wz['be1']),float(wz['rm1'])) if n<=int(wz['nlow']) else (float(wz['be']),float(wz['rm']))
    ka=.5*erfc(-be*(u-np.log(LD(rm))).astype(float));ka[ka<1e-30]=0;b=pi/2;z_=y-1j*b;pw=lambda q_:z_**int(q_) if q_>=0 else 0*z_;f=(lambda a:a.real) if k==0 else (lambda a:a.imag);e=np.exp(-int(n)*y);v=ka*f(c*e*pw(j));vr=ka*f(c*e*(int(n)**2*pw(j)-2*int(n)*int(j)*pw(j-1)+int(j)*(int(j)-1)*pw(j-2)))/4
    Pi=Pi+v;Prr=Prr+vr;pab=pab+ka*abs(c)*e*(1+int(n)**2+2*int(n)*int(j)+int(j)**2)*(1+abs(z_))**int(j)
F[:,:,0,0]+=Prr;E[:,:,0,0]+=1e-12*pab;P[:,:,0,0]+=m*Pi/Tx**2;PE[:,:,0,0]+=1e-12*pab*m/Tx**2
amp=lambda A,B:(np.sqrt(((abs(A[:,:,1:])+B[:,:,1:])**2).reshape(NE,N+1,8,2).sum(-1)).sum(-1))
D=[F[...,0]/r[...,None]**2,(F[...,1]-2*F[...,0])/r[...,None]**3,(F[...,2]-5*F[...,1]+6*F[...,0])/r[...,None]**4,(F[...,3]-9*F[...,2]+26*F[...,1]-24*F[...,0])/r[...,None]**5]
DE=[E[...,0]/r[...,None]**2,(E[...,1]+2*E[...,0])/r[...,None]**3,(E[...,2]+5*E[...,1]+6*E[...,0])/r[...,None]**4,(E[...,3]+9*E[...,2]+26*E[...,1]+24*E[...,0])/r[...,None]**5]
M=[(1.0001*EZ*amp(D[q_],DE[q_]).max(1)).astype(float)+1e-20 for q_ in range(4)];ra,rb=np.exp(kn[:-1]),np.exp(kn[1:])
S0=(EZ*(abs(F[:,:,0,0])+E[:,:,0,0]).max(1)).astype(float)/ra**2;Mp=(EZ*(amp(P[...,0],PE[...,0])+abs(P[:,:,0,0])+PE[:,:,0,0]).max(1)).astype(float)/ra**2
Mp1=(EZ*((amp(P[...,1],PE[...,1])+2*amp(P[...,0],PE[...,0]))+0).max(1)).astype(float)/ra**3+2e3*(EZ*(abs(P[:,:,0,0])+PE[:,:,0,0]).max(1)).astype(float)/ra**3/(kn[1:]-kn[:-1]);assert np.diff(kn).max()<.011        # steady part: Markov, 2*18^2/(length of the cell)
i=M[0].argmax();print('theta = 0 , harmonics 2..16: |w| <= %.4g (r = %.4g) , |w\'| <= %.4g , |w\'\'| <= %.4g , |w\'\'\'| <= %.4g ; error of the arithmetic at most %.1e'%(M[0].max(),ra[i],M[1].max(),M[2].max(),M[3].max(),amp(0*D[3],DE[3]).max()))
print('theta = 0 , steady part: |w| <= %.3g (r = %.4g) ;  theta = pi , all: |w| <= %.3g (r = %.4g) , |w\'| <= %.3g'%(S0.max(),ra[S0.argmax()],Mp.max(),ra[Mp.argmax()],Mp1.max()))
for a,b in ((1,1.01),(1,2),(2,5),(5,10),(10,20),(20,30),(30,50),(50,200),(200,1000),(1000,3e5)):
    s=(ra>=a)&(ra<b);print('  r = %5g .. %-7g: %.2e %.2e %.2e %.2e | %.1e | %.1e'%(a,b,*[v[s].max() for v in M],S0[s].max(),Mp[s].max()))
# ---- (2) oscillating velocity and gradient in the first angular cell of the common mesh, x < 1/104
from geo923 import factors
geo=np.array([factors(float(ra[e])*(1-1e-14),float(kn[e+1]-kn[e])*(1+1e-10),np.array([0.,1/104]))[:,0] for e in range(NE)]);kx,_,_,_,Hx,h1x,h2x,mx_=geo.T
for z in Z:
    c=z['c'][0].astype(float);ks=np.log(z['rk']);nx=int(z['nxi']);t=np.r_[[ks[0]]*PD,ks,[ks[-1]]*PD];cell=np.searchsorted(ks,kn[:-1]+1e-10,side='right')-1;ok=np.where(cell<len(ks)-1)[0]
    for a in range(1,c.shape[2]):
        k=(a+1)//2
        if abs(c[:,:,a]).max()==0: continue
        C_=np.concatenate([np.zeros((len(c),1)),c[:,:PD+2,a]],1) if k%2==0 else np.concatenate([c[:,:1,a],c[:,:PD+2,a]],1);tx=np.r_[[0.]*PD,np.arange(PD+4)]/nx
        def df(A,t,p): return p*np.diff(A,axis=0)/(t[p+1:len(A)+p]-t[1:len(A)])[:,None]
        def dfx(A,t,p): return p*np.diff(A,axis=1)/(t[p+1:A.shape[1]+p]-t[1:A.shape[1]])[None]
        b={}                                                                                 # largest coefficient of d_rho^i d_x^j S that counts on the cell
        for i_ in range(3):
            A=C_;tr=t
            for q_ in range(i_): A=df(A,tr,PD-q_);tr=tr[1:-1]
            for j_ in range(3-i_):
                B=A;ty=tx
                for q_ in range(j_): B=dfx(B,ty,PD-q_);ty=ty[1:]
                w=abs(B[:,:PD+1-j_]).max(1);b[i_,j_]=np.array([w[cell[e]:cell[e]+PD+1-i_].max() for e in ok])*(1+1e-6)
        K_,H_,h1_,h2_,m_=[v[ok] for v in (kx,Hx,h1x,h2x,mx_)];R=ra[ok];st=K_*b[0,1];sr=b[1,0]+H_*b[0,1];stt=K_**2*(b[0,2]+m_*b[0,1]);srt=K_*(b[1,1]+H_*b[0,2]+h1_*b[0,1]);srr=b[2,0]+2*H_*b[1,1]+H_**2*b[0,2]+h2_*b[0,1]
        osc[ok,(a+1)%2,k,0]+=np.hypot(st,sr)/R;osc[ok,(a+1)%2,k,1]+=np.sqrt((srr+sr)**2+2*(srt+st)**2+(stt+sr)**2)/R**2
A_=2**.5*np.hypot(osc[:,0],osc[:,1]);ut,gt=A_[...,0].sum(1),A_[...,1].sum(1)
for a,b in ((1,2),(2,5),(5,10),(10,20),(20,30),(30,50),(50,200),(200,1000)): s=(ra>=a)&(ra<b);print('  r = %5g .. %-5g: |u~| <= %.3f , |grad u~| <= %.3f'%(a,b,ut[s].max(),gt[s].max()))
np.savez(sys.argv[3],ra=ra,rb=rb,M=np.array(M),S0=S0,Mp=Mp,Mp1=Mp1,ut=ut,gt=gt)
