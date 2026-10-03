import numpy as np, scipy.linalg as sl
from numpy.polynomial import chebyshev as Ch, legendre as Le
lam=0.98; c=lam+0.75; R=7.0
s=lambda e: np.sqrt(e*e/16-c); sR=s(R)
sp_=lambda e: e/(16*s(e))
def build(L=60.0,N1=40,N2=80,Lsplit=None):
    pieces=[(0,R,N1,'core')]
    # tail split into subintervals for resolution
    edges=[R,10,15,25,40,L] if L>40 else [R,10,15,25,L]
    for a,b in zip(edges[:-1],edges[1:]): pieces.append((a,b,N2 if a==R else N2//2,'tail'))
    nb=sum(p[2]+1 for p in pieces)
    xg,wg=Le.leggauss(200)
    Y=np.zeros((nb,nb)); T=np.zeros((nb,nb)); Q=np.zeros((nb,nb)); M=np.zeros((nb,nb)); fl=np.zeros(nb)
    cons=[]; off=0; info=[]
    # m on tail
    from scipy.integrate import quad
    def m(e):
        if e<=R: return e*e/8
        return R*R/8+quad(lambda t: t/4-s(t),R,e)[0]
    for (a,b,n,kind) in pieces:
        x=(a+b)/2+(b-a)/2*xg; w=wg*(b-a)/2; J=2/(b-a)
        V=np.zeros((n+1,len(x))); V1=V.copy(); V2=V.copy()
        for k in range(n+1):
            cc=np.zeros(n+1); cc[k]=1; t=(x-(a+b)/2)*J
            V[k]=Ch.chebval(t,cc); V1[k]=Ch.chebval(t,Ch.chebder(cc))*J; V2[k]=Ch.chebval(t,Ch.chebder(cc,2))*J*J
        idx=slice(off,off+n+1)
        if kind=='core':
            Uv=x*x/16-0.75; H=-V2+Uv*V
            Y[idx,idx]+=(H*w)@H.T; Q[idx,idx]+=(V1*w)@V1.T+(V*Uv*w)@V.T
        else:
            H=-V2+lam*V; D=2*s(x)*V1+sp_(x)*V
            Y[idx,idx]+=(H*w)@H.T; TT=(D*w)@H.T; T[idx,idx]+=TT+TT.T
            Q[idx,idx]+=(V1*w)@V1.T+lam*(V*w)@V.T
        M[idx,idx]+=(V*w)@V.T
        em=np.array([np.exp(-m(xx)) for xx in x]); fl[idx]+=(V*x*em*w).sum(1)
        def ev(pt,der,a=a,b=b,n=n,J=J,off=off):
            t=(pt-(a+b)/2)*J; r=np.zeros(nb)
            for k in range(n+1):
                cc=np.zeros(n+1); cc[k]=1; r[off+k]=Ch.chebval(t,Ch.chebder(cc,der) if der else cc)*J**der
            return r
        info.append((a,b,ev)); off+=n+1
    # constraints
    C=[info[0][2](0,0)]               # v(0)=0
    C.append(fl)
    for i in range(len(info)-1):
        a0,b0,e0=info[i]; a1,b1,e1=info[i+1]
        C.append(e0(b0,0)-e1(a1,0))
        if b0==R: C.append(e1(a1,1)-e0(b0,1)+sR*e0(b0,0))   # v'(R+) = v'(R-) - sR v(R)
        else: C.append(e0(b0,1)-e1(a1,1))
    C.append(info[-1][2](L,0)); C.append(info[-1][2](L,1))
    vR=info[0][2](R,0)
    Qh=Q-sR*np.outer(vR,vR)
    Z=sl.null_space(np.array(C))
    P=lambda A: Z.T@A@Z
    return P(Y),P(T),P(Q),P(Qh),P(M)
if __name__=='__main__':
    Y,T,Q,Qh,M=build()
    print('min Q/N',sl.eigh(Q,M,eigvals_only=True)[:3])
    print('min Qhat/N',sl.eigh(Qh,M,eigvals_only=True)[:3])
    print('min Y/Qhat',sl.eigh(Y,Qh,eigvals_only=True)[:3])
    print('rate: min (2Y-T)/Qhat',sl.eigh(2*Y-T,Qh,eigvals_only=True)[:3])
    for th in [0.5,0.8,1.0,1.2,1.5]:
        e=sl.eigh(T-th*Y,Qh,eigvals_only=True)[-1]
        print('theta',th,'sup (T-thY)/Qh',e)
