"""909: the explicit steady wake (a909/wake9.py) put into the steady part of the orbit at the nodes of a spline grid:  psi = chi psi_num + (1-chi) psi_wake,  chi falls from 1 to 0 on Ra < r < Rb (in ln r)."""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a909')
import numpy as np
from wake9 import Wake
def wake(z): q=z['q'];m=(len(q)-1)//2;return Wake(int(z['N']),q[0],{2*i+2:q[2*i+1] for i in range(m)},{2*i+2:q[2*i+2] for i in range(m)})           # q = p0, c2, d2, c4, d4, ...
def fields(W,r,th):
    """deviation from the uniform stream: psi, u_r, u_t, omega"""
    S,T=np.sqrt(r)*np.cos(th/2),np.sqrt(r)*np.sin(th/2);l0,ls,lt,lss,ltt=W.Lall(S,T,[(0,0),(1,0),(0,1),(2,0),(0,2)]);fs,ft=W.P(S,T,1,0)+ls,W.P(S,T,0,1)+lt;return W.P(S,T,0,0)+l0,(-T*fs+S*ft)/(2*r),-(S*fs+T*ft)/(2*r),-(lss+ltt)/(4*r)
def step_erf(r,rm,be):
    """analytic cut-off  chi = erfc(be ln(r/rm))/2  and its first two derivatives with respect to r"""
    from scipy.special import erfc
    s=be*np.log(r/rm);c=.5*erfc(s);c1=-be/np.pi**.5*np.exp(-s*s);c2=-2*s*be*c1;return c,c1/r,(c2-c1)/r**2
def step(r,Ra,Rb):
    """chi(ln r) and its first two derivatives with respect to r"""
    L=np.log(Rb/Ra);x=np.clip(np.log(r/Ra)/L,0,1);c=1-x**4*(35-84*x+70*x**2-20*x**3);c1=-140*x**3*(1-x)**3/L;c2=-420*x**2*(1-x)**2*(1-2*x)/L**2;return c,c1/r,(c2-c1)/r**2
def blend(U,psi,G,z):
    """U: (u_r,u_t,om)[k] at the nodes, psi: steady stream function (with the uniform stream) of the numerical flow"""
    Ra,Rb=float(z['Ra']),float(z['Rb']);R=G.r[:,0];i=R>Ra
    if not i.any(): return U
    U=U.copy();r,th=np.broadcast_to(G.r,G.th.shape)[i],G.th[i];pw,ur,ut,om=fields(wake(z),r,th);pw=pw+r*np.sin(th);ur=ur+np.cos(th);ut=ut-np.sin(th);c,c1,c2=step_erf(r,float(z['rm']),float(z['be'])) if 'rm' in z else step(r,Ra,Rb);d=np.where(c>0,psi[i]-pw,0.)
    a,b,w=U[0,0][i].real,U[1,0][i].real,U[2,0][i].real;U[0,0][i]=c*a+(1-c)*ur;U[1,0][i]=c*b+(1-c)*ut-c1*d;U[2,0][i]=c*w+(1-c)*om+2*c1*np.where(c>0,b-ut,0.)-(c2+c1/r)*d;return U          # u_t = -psi_r ;  om = -Laplace psi

# ---- 914: explicit steady part of a second kind (wake files with the key rm1):
#      psi = (r - 3 r^-3 + 2 r^-5) sin(theta) + ka1 Psi_low + ka2 Psi_high ,  ka_i = erfc(-be_i ln(r/rm_i))/2 ,  Psi_low, Psi_high = terms s^-n of the wake with n <= nlow, n > nlow
class _Part:
    """the terms of a wake (or of a difference quotient) with n in a range"""
    def __init__(s,W,lo,hi): s.l={k:v for k,v in W.l.items() if lo<=k[0]<=hi and np.abs(v).max()>1e-300};s.H=[h for h in W.H if lo<=h[1]<=hi]
    def P(s,S,T,ds,dt): return Wake.P(s,S,T,ds,dt)+0*S
    def Lall(s,S,T,d): return Wake.Lall(s,S,T,d) if s.l else [0*S for _ in d]
def switch(r,rm,be):
    """ka and its first two derivatives with respect to r"""
    c,c1,c2=step_erf(r,rm,be);return 1-c,-c1,-c2
def kappaterm(part,r,th,rm,be):
    """u_r, u_theta, omega of ka * Psi"""
    k,k1,k2=switch(r,rm,be);p,ur,ut,om=fields(part,r,th);return k*ur,k*ut-k1*p,k*om+2*k1*ut-(k2+k1/r)*p                  # u_theta = -psi_r ; Delta(ka Psi) = ka Delta Psi + 2 ka' Psi_r + (ka'' + ka'/r) Psi
def explicit2(G,z,RMIN=4.):
    """fields u_r, u_theta, omega of the explicit steady part of the second kind"""
    r,th=np.broadcast_to(G.r,G.th.shape),G.th;U=np.stack([(1-3/r**4+2/r**6)*np.cos(th),-(1+9/r**4-10/r**6)*np.sin(th),(24/r**5-48/r**7)*np.sin(th)]);W=wake(z);n=int(z['nlow'])
    for lo,hi,rm,be in ((0,n,float(z['rm1']),float(z['be1'])),(n+1,99,float(z['rm']),float(z['be']))):
        i=G.r[:,0]>rm*np.exp(-6.2/be)
        if i.any(): U[:,i]+=np.stack(kappaterm(_Part(W,lo,hi),r[i],th[i],rm,be))
    return U
def tangents2(G,z):
    """derivatives of explicit2 with respect to the wake constants: array (constants, 3, lines, nodes)"""
    O=_tangent_objects(z);n=int(z['nlow']);out=np.zeros((len(O),3)+G.th.shape);r,th=np.broadcast_to(G.r,G.th.shape),G.th
    for a,o in enumerate(O):
        for lo,hi,rm,be in ((0,n,float(z['rm1']),float(z['be1'])),(n+1,99,float(z['rm']),float(z['be']))):
            p=_Part(o,lo,hi);i=G.r[:,0]>rm*np.exp(-6.2/be);big=max([np.abs(v).max() for v in p.l.values()]+[abs(h[3]) for h in p.H]+[0.])
            if i.any() and big>1e-14: out[a][:,i]+=np.stack(kappaterm(p,r[i],th[i],rm,be))
    return out

class _Lin:
    """difference quotient of two expansions (same orders): localised part l, harmonic part H"""
    def __init__(s,A,B,h):
        s.l={k:(A.l.get(k,0.)-B.l.get(k,0.))/h for k in set(A.l)|set(B.l)};D={}
        for W,sg in ((A,1.),(B,-1.)):
            for kind,n,j,co in W.H: D[kind,n,j]=D.get((kind,n,j),0.)+sg*co/h
        s.H=[(*k,v) for k,v in D.items() if v!=0]
_TC={}
def _tangent_objects(z):
    q=np.asarray(z['q'],float);key=(int(z['N']),tuple(q))
    if key not in _TC:
        o=[]
        for j in range(len(q)):
            h=1e-5 if j==0 else max(1e-4*abs(q[j]),1e-4*30.**((j-1)//2));e=np.eye(len(q))[j]*h;o.append(_Lin(wake(dict(z,q=q+e)),wake(dict(z,q=q-e)),2*h))
        _TC.clear();_TC[key]=o
    return _TC[key]
def tangents(S_,z):
    """derivatives of the steady base (blend with the explicit wake) with respect to the wake constants, all at once: array (constants, 3, lines, nodes)"""
    import wake9
    from wake9 import D as Dc,_V,sq,Z,NC,Wake as W_
    R=S_.r[:,0];Ra=float(z['Ra']);i=np.where(R>Ra)[0];O=_tangent_objects(z);out=np.zeros((len(O),3)+S_.th.shape)
    if len(i)==0: return out
    r=np.broadcast_to(S_.r,S_.th.shape)[i];th=S_.th[i];S,T=np.sqrt(r)*np.cos(th/2),np.sqrt(r)*np.sin(th/2);sh=S.shape;s1,t1=S.ravel(),T.ravel();ii=np.where(t1/sq<Z)[0];keys=sorted({k for o in O for k,l in o.l.items() if np.abs(l).max()>1e-300});ders=[(0,0),(1,0),(0,1),(2,0),(0,2)];no=len(O);L=np.zeros((no,5,len(s1)))
    M=np.array([[np.asarray(o.l.get(k,0.))*np.ones(NC+1) for k in keys] for o in O]);C={};A=M                          # (objects, keys, NC+1)
    for dt in range(3): C[dt]=(A@_V.T);A=A@Dc.T/sq
    for a in range(0,len(ii),40000):
        ix=ii[a:a+40000];Sx=s1[ix];ln=np.log(Sx);Va=np.polynomial.chebyshev.chebvander(2*t1[ix]/sq/Z-1,NC);Fv={dt:(Va@C[dt].reshape(-1,NC+1).T).reshape(len(ix),no,len(keys)) for dt in range(3)}
        for q,(ds,dt) in enumerate(ders):
            w=np.zeros((len(ix),len(keys)))
            for c,(n,j) in enumerate(keys):
                P={j:1.};e=n
                for _ in range(ds):
                    Q={}
                    for k,v in P.items():
                        Q[k]=Q.get(k,0)-e*v
                        if k: Q[k-1]=Q.get(k-1,0)+k*v
                    P=Q;e+=1
                w[:,c]=Sx**(-e*1.)*sum(v*ln**k for k,v in P.items())
            L[:,q,ix]=np.einsum('pok,pk->op',Fv[dt],w)
    L=L.reshape((no,5)+sh);c,c1,c2=step_erf(r,float(z['rm']),float(z['be'])) if 'rm' in z else step(r,Ra,float(z['Rb']))
    for a,o in enumerate(O):
        p0,ps,pt=[W_.P(o,S,T,*d) for d in ((0,0),(1,0),(0,1))];l0,ls,lt,lss,ltt=L[a];fs,ft=ps+ls,pt+lt;pw,ur,ut,om=p0+l0,(-T*fs+S*ft)/(2*r),-(S*fs+T*ft)/(2*r),-(lss+ltt)/(4*r);out[a,0,i]=(1-c)*ur;out[a,1,i]=(1-c)*ut+c1*pw;out[a,2,i]=(1-c)*om-2*c1*ut+(c2+c1/r)*pw
    return out
