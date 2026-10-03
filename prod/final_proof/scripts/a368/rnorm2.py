import numpy as np, sys
def run(n):
    eta=np.linspace(-14,14,n); h=eta[1]-eta[0]
    w=np.where(np.abs(eta)<=6,np.exp(eta**2/4),np.exp(9)*(np.abs(eta)/6)**6.92)
    G=np.exp(-eta**2/4); pD=eta*G/2; pDp=np.gradient(pD,h); c1=-pD-eta*pDp/2
    T=np.tril(np.ones((n,n)))*h; T-=np.eye(n)*h/2; T[:,0]-=h/2; T[0,0]=0
    Fm=T[-1][None,:]-T; Jm=T-T[n//2][None,:]
    D=np.diag; I=np.eye(n)
    D2=(np.diag(np.ones(n-1),1)-2*I+np.diag(np.ones(n-1),-1))/h**2; D1=(np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1))/(2*h)
    Lm=D2+D(eta/2)@D1+I
    K=D(pDp)@Jm@Fm; M=D(G)+K; N=D(G)-D(c1)@Fm+D(pDp*eta/2)@Fm
    Wh=np.sqrt(w); Po=(I-I[::-1])/2
    sel=slice(5,n-5)   # keep away from FD boundary rows
    def nrm(A): B=(Wh[:,None]*A/Wh[None,:])@Po; return np.linalg.norm(B[sel][:,sel],2)
    out={'KL':nrm(K@Lm),'KML':nrm(K@M@Lm),'KMML':nrm(K@M@M@Lm)}
    e0=0.16716
    for s in (-1,1):
        Gc=np.linalg.solve(I+s*e0*M, Lm+s*e0*N)
        R=s*(N-0.25*D(G)-K@Gc)
        B=(Wh[:,None]*R/Wh[None,:]); B=Po@B@Po; B=B[sel][:,sel]
        out[f'|KG| s{s}']=nrm(K@Gc); out[f'muR s{s}']=np.linalg.eigvalsh((B+B.T)/2).max()
    return out
for n in (801,1601):
    print(n,{k:round(v,3) for k,v in run(n).items()})
