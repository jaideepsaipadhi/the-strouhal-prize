"""922: test of the formulas of Lemma 7.2 of the paper (912, Lemma 2): V = curl(zeta chi) against v = curl(chi), for smooth random chi, sigma (odd in y) and random smooth tensors.
 Compared are   a(V, s) - a(v, s')   and the pairing of the forces and tensors of the lemma with s ;  s = curl(sig) , s' = curl(zeta sig).   Everything on the half plane y > 0 by symmetry, integrals by the trapezoidal rule."""
import numpy as np
S5=lambda t:np.clip(t,0,1)**3*(10-15*np.clip(t,0,1)+6*np.clip(t,0,1)**2);S5a=lambda t:30*np.clip(t,0,1)**2*(1-np.clip(t,0,1))**2;S5b=lambda t:60*np.clip(t,0,1)*(1-np.clip(t,0,1))*(1-2*np.clip(t,0,1))
p,q,s1,s2=100.,300.,20.,200.;nu=.04;rng=np.random.default_rng(3)
x=np.linspace(-700,700,2801)[:,None];y=np.linspace(0,600,2401)[None];dx,dy=x[1,0]-x[0,0],y[0,1]-y[0,0]
wy=np.ones(y.shape);wy[0,0]=wy[0,-1]=.5;I=lambda f:2*(f*wy).sum()*dx*dy                                      # both half planes
u=(abs(x)-p)/(q-p);A,A1,A2=1-S5(u),-S5a(u)/(q-p)*np.sign(x),-S5b(u)/(q-p)**2
L=np.log(s2/s1);yy=np.maximum(y,1e-9);v=np.log(yy/s1)/L;B,B1,B2=1-S5(v),-S5a(v)/L/yy,-(S5b(v)/L**2-S5a(v)/L)/yy**2
Z=1-A*B;Zx,Zy,Zxx,Zxy,Zyy=-A1*B,-A*B1,-A2*B,-A1*B1,-A*B2
class Fun:
    """sum of  y (c0 + c1 y + c2 x) exp(-((x-a)/l)^2 - (y/m)^2) with all derivatives up to the third order (Hermite polynomials)"""
    def __init__(s,n=3): s.t=[(rng.normal(),rng.uniform(-250,250),rng.uniform(80,160),rng.uniform(60,140),int(rng.integers(0,2)),1+2*int(rng.integers(0,2))) for _ in range(n)]
    def d(s,i,j):
        P=np.polynomial.polynomial
        def g(X,l,k,n):                                                                       # n-th derivative of (X/l)^k exp(-(X/l)^2)
            c=np.zeros(k+1);c[k]=1
            for _ in range(n): c=P.polysub(P.polyder(c) if len(c)>1 else [0.],2*P.polymulx(c))
            return P.polyval(X/l,c)*np.exp(-(X/l)**2)/l**n
        return sum(c*g(x-a,l,kx,i)*g(y,m,ky,j) for c,a,l,m,kx,ky in s.t)
tail=lambda f:np.concatenate([np.cumsum((.5*(f[:,1:]+f[:,:-1])*dy)[:,::-1],1)[:,::-1],0*f[:,:1]],1)                   # int_y^inf f dy'
for trial in range(4):
    c,s=Fun(),Fun();C={(i,j):c.d(i,j) for i in range(4) for j in range(4-i)};G={(i,j):s.d(i,j) for i in range(4) for j in range(4-i)}
    a,b,t1,t2=C[0,1],-C[1,0],G[0,1],-G[1,0]                                                   # v = (a,b) , s = (t1,t2)
    # derivatives of zeta*f up to the second order
    def prod(D): return {(1,0):Zx*D[0,0]+Z*D[1,0],(0,1):Zy*D[0,0]+Z*D[0,1],(2,0):Zxx*D[0,0]+2*Zx*D[1,0]+Z*D[2,0],(1,1):Zxy*D[0,0]+Zx*D[0,1]+Zy*D[1,0]+Z*D[1,1],(0,2):Zyy*D[0,0]+2*Zy*D[0,1]+Z*D[0,2]}
    PC,PG=prod(C),prod(G)
    lhs=I(PC[1,1]*G[0,1]+PC[2,0]*G[1,0])-I(C[1,1]*PG[0,1]+C[2,0]*PG[1,0])                      # transport
    f1=-A1*(B*a+B1*C[0,0])+2*A*B1*b+tail((A*B2+A2*B)*b);f2=-3*A1*B*b+A2*B*C[0,0];rhs=I(f1*t1+f2*t2);o=['transport %.10g %.10g (rel. diff %.1e)'%(lhs,rhs,abs(lhs-rhs)/abs(lhs))]
    lhs=nu*(I((PC[2,0]+PC[0,2])*(G[2,0]+G[0,2]))-I((C[2,0]+C[0,2])*(PG[2,0]+PG[0,2])));LC,LG,LZ=C[2,0]+C[0,2],G[2,0]+G[0,2],Zxx+Zyy
    rhs=nu*(I((C[0,0]*LZ+2*(Zx*C[1,0]+Zy*C[0,1]))*LG)-I(LC*(2*(Zx*G[1,0]+Zy*G[0,1])+G[0,0]*LZ)));o.append('viscosity %.6g %.6g (%.1e)'%(lhs,rhs,abs(lhs-rhs)/abs(lhs)))
    T=[Fun(2).d(0,0)*0+np.cos(x/90+k)*np.exp(-(x/300)**2-(y/150)**2)*(y/50 if k in (1,2) else 1) for k in range(4)]                # T11, T12, T21, T22 (T12, T21 odd in y)
    ds={'11':G[1,1],'12':G[0,2],'21':-G[2,0],'22':-G[1,1]};sp={'11':PG[1,1],'12':PG[0,2],'21':-PG[2,0],'22':-PG[1,1]}          # d_j s_i  as  'ij'
    pair=lambda T,d:I(T[0]*d['11']+T[1]*d['12']+T[2]*d['21']+T[3]*d['22']);lhs=pair(T,sp)
    g1,g2=T[0]*Zx+T[1]*Zy,T[2]*Zx+T[3]*Zy                                                     # T grad zeta
    cz=(Zy,-Zx);h1,h2=T[0]*cz[0]+T[2]*cz[1],T[1]*cz[0]+T[3]*cz[1]                              # T^t curl zeta
    m=T[0]*Zxy+T[1]*Zyy-T[2]*Zxx-T[3]*Zxy
    rhs=pair([Z*t for t in T],ds)+I(g1*t1+g2*t2)+I(h1*G[1,0]+h2*G[0,1])+I(tail(m)*t1);o.append('stress %.8g %.8g (%.1e)'%(lhs,rhs,abs(lhs-rhs)/abs(lhs)));print(' ; '.join(o))
