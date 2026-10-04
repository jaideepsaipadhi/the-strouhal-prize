# 111: exterior reference with streamwise-varying transport, per harmonic k (float, IND).
# Model (parabolic / one-way WKB, x as time), region x in [R1,X], |y|<=Y, components u=(u1,u2), no pressure:
#   L_ref u = lam u + ubar1 d1 u - nu Lap u ,  lam = i k Om.
# One-way realisation: u = local phase * slowly varying, with local downstream root
#   theta(x,y): lam + i ubar1 theta + nu theta^2 = 0 (branch -> i*lam/ubar1 as nu->0), c = sqrt(ubar1^2+4 nu lam),
#   step: u <- (I - dx nu/c d2^2)^{-1} [ exp(i theta dx) (u + dx f/c) ]   (exponential Euler; implicit diffusion)
# Case A (old): transport speed 1 in theta,c (Oseen about e1); perturbation B_A = B + (ubar1-1)*d1, d1 u ~ i theta_A u.
# Case B (new): ubar1 in theta,c exactly;         perturbation B   = ubar2 d2 u + (u.grad) ubar.
# Output: spectral radius of K = B L_ref^{-1} (power iteration), norm L1_x L2_y (data) -- IND.
import numpy as np, sys, time, json
from scipy.linalg import solve_banded
nu=2/65; Om=0.436271; F=1.36; A=F/np.sqrt(4*np.pi*nu)
R1=float(sys.argv[1]) if len(sys.argv)>1 else 100.; X=float(sys.argv[2]) if len(sys.argv)>2 else 2000.
ny=int(sys.argv[3]) if len(sys.argv)>3 else 241
Y=6*np.sqrt(4*nu*X); y=np.linspace(-Y,Y,ny); h=y[1]-y[0]
def wake(x):
    r2=x*x+y*y; eta2=y*y/(4*nu*x); d=A/np.sqrt(x)*np.exp(-eta2)
    u1=1-d+F*x/(2*np.pi*r2); u2=-(y/(2*x))*d+F*y/(2*np.pi*r2)
    d1u1=-(d/(2*x))*(2*eta2-1)+F*(y*y-x*x)/(2*np.pi*r2**2)
    d2u1=d*y/(2*nu*x)+F*(-2*x*y)/(2*np.pi*r2**2)
    d2u2=-d1u1; d1u2=np.gradient(u2,h)*0  # d1u2 below by FD in x
    return u1,u2,d1u1,d2u1,d2u2
def d2y(v):
    g=np.zeros_like(v); g[1:-1]=(v[2:]-v[:-2])/(2*h); return g
def root(lam,U):
    c=np.sqrt(U*U+4*nu*lam+0j); th=1j*(c-U)/(2*nu)  # Im th>=0 decaying; th~-k Om/U small nu
    # choose branch with Re c>0 : th ~ i lam/U for small nu
    return th,c
def grid(k):
    xs=[R1]
    while xs[-1]<X:
        x=xs[-1]; d=A/np.sqrt(x)
        dx=min(0.02*x, 0.3/(k*Om*d+1e-9), 2.0); xs.append(min(X,x+dx))
    return np.array(xs)
def make(k,case):
    lam=1j*k*Om; xs=grid(k); n=len(xs)
    W=[wake(x) for x in xs]
    U2prev=None; d1u2=[]
    for i,x in enumerate(xs):
        j=min(i+1,n-1); jm=max(i-1,0)
        d1u2.append((W[j][1]-W[jm][1])/(xs[j]-xs[jm]))
    TH=[];C=[]
    for i in range(n):
        U=W[i][0] if case=='B' else np.ones(ny)
        th,c=root(lam,U); TH.append(th); C.append(c)
    thA=[root(lam,np.ones(ny))[0] for i in range(n)]
    def Linv(f):  # f: (n,2,ny) -> u
        u=np.zeros((n,2,ny),complex); cur=np.zeros((2,ny),complex)
        for i in range(1,n):
            dx=xs[i]-xs[i-1]; th=0.5*(TH[i]+TH[i-1]); c=C[i]
            cur=np.exp(1j*th*dx)*(cur+dx*f[i-1]/C[i-1])
            a=dx*nu/c/h**2
            ab=np.zeros((3,ny),complex); ab[0,1:]=-a[:-1]; ab[1]=1+2*a; ab[2,:-1]=-a[1:]
            cur=solve_banded((1,1),ab,cur.T).T
            cur[:,0]=0;cur[:,-1]=0; u[i]=cur
        return u
    def B(u):
        out=np.zeros_like(u)
        for i in range(n):
            u1b,u2b,d1u1,d2u1,d2u2=W[i]; v1,v2=u[i]
            out[i,0]=u2b*d2y(v1)+v1*d1u1+v2*d2u1
            out[i,1]=u2b*d2y(v2)+v1*d1u2[i]+v2*d2u2
            if case=='A': out[i]+= (u1b-1)*(1j*thA[i])*u[i]
        return out
    wts=np.gradient(xs)
    def nrm(f): return float(np.sum(wts*np.sqrt(h*np.sum(np.abs(f)**2,axis=(1,2)))))
    return xs,Linv,B,nrm
def rho(k,case,it=14,seed=0):
    xs,Linv,B,nrm=make(k,case); rng=np.random.default_rng(seed)
    f=np.zeros((len(xs),2,ny),complex); m=(xs<R1+20)
    f[m]=rng.standard_normal((m.sum(),2,ny))*np.exp(-y**2/(4*nu*R1))
    f/=nrm(f); rs=[]
    for _ in range(it):
        g=B(Linv(f)); r=nrm(g); rs.append(r); f=g/r
    return float(np.exp(np.mean(np.log(rs[-4:])))), len(xs), float(max(rs))
if __name__=="__main__":
    ks=[int(s) for s in (sys.argv[4].split(',') if len(sys.argv)>4 else "0,1,2,4,8,16,32,64,100".split(','))]
    res={}
    print(f"R1={R1} X={X} ny={ny} Y={Y:.1f} h={h:.3f} A=F/sqrt(4 pi nu)={A:.3f} deficit(R1)={A/np.sqrt(R1):.3f}")
    for k in ks:
        t=time.time(); ra,n,ga=rho(k,'A'); rb,_,gb=rho(k,'B')
        res[k]=dict(A=ra,B=rb,gainA=ga,gainB=gb,nx=n); print(f"k={k:4d} nx={n:6d}  rho_A(Oseen ref)={ra:8.3f}  rho_B(ubar1 ref)={rb:8.3f}  maxgain A/B={ga:.3f}/{gb:.3f}  [{time.time()-t:.0f}s]",flush=True)
    json.dump(res,open(f"wkn_ref_R{int(R1)}_X{int(X)}.json","w"),indent=1)
