# whc65: Re=65 recomputation of the whc far-wake harmonic-ladder model [E float, not certified]. ~1 min.
# Params: nu=2/65, Omega=0.45, D=1.4645. Parts: (A) mu table, block constants s_k, M_k (wxi model);
# (B) majorant: Q_k, 2-cycle gain, Perron root (= optimal diagonal-weight norm), Gronwall exponent;
# (C) coupled-ladder Hermite Galerkin k=-2..2 (two sign conventions for the down-link jt term).
# 22_CERTS2 §3 additions (pod-ready):
#   usage: python3 -u whc65.py N [--parts=A1,A3,A2,B,B2,C] [--mu=herm|nys] [--nys=2201]
#   (A3) N-free values: mu_k is the L2(w) norm of X = M_phi1 K + jt M_phi0 S, unitarily equal to the L2(R) kernel
#        T(eta,xi) = e^{-eta^2/8}(-eta/2 + jt sgn(eta-xi)) e^{-kt|eta-xi|} e^{-xi^2/8}.  Hermite values mu_k^N are
#        NONDECREASING in N (compressions) and bounded above by the Nystrom value mu_k^inf (grid h, h/2) and by the
#        PROVED majorant mu_k <= (1 + 2 e^{-1/2}/(Om sqrt(nu x)))/k (k >= 1, Lemma WHC-TR, 22 §3).
#   --mu=nys uses the Nystrom mu_k^inf in parts (B), (B2) instead of the Hermite mu_k^N.
import numpy as np, sys, time
from scipy.linalg import expm
from scipy.special import exp1
from math import factorial, sqrt, pi
from numpy.polynomial.hermite_e import hermeval
import os; nu=2/65; Om=float(os.environ.get('PPL_OM','0.42')); Dg=float(os.environ.get('PPL_D','1.4645')); a=Dg/sqrt(4*pi*nu); beta=a/(2*sqrt(nu)); c1=nu*Om**2
print("a=%.4f beta=%.4f c1=%.6f"%(a,beta,c1))
eta=np.linspace(-22,22,1101); h=eta[1]-eta[0]; w=np.exp(eta**2/4); t=eta/sqrt(2)
_pos=[v for v in sys.argv[1:] if not v.startswith('--')]; _opt=dict(v[2:].split('=',1) for v in sys.argv[1:] if v.startswith('--'))
N=int(_pos[0]) if _pos else 20
PARTS=_opt.get('parts','A1,A3,A2,B,B2,C').split(','); MUMODE=_opt.get('mu','herm'); NNYS=int(_opt.get('nys','2201'))
T0=time.time(); print("N=%d parts=%s mu=%s"%(N,PARTS,MUMODE),flush=True)
E=[];Pw=[]
for n in range(N):
    cc=np.zeros(n+1);cc[n]=1;He=hermeval(t,cc);nrm=sqrt(2**(1-n)*sqrt(pi)*factorial(n))
    E.append((-1)**n*2**(-n/2)*He*np.exp(-t**2/2)/nrm); Pw.append((-1)**n*2**(-n/2)*He/nrm)
E=np.array(E);Pw=np.array(Pw)   # E[n] orthonormal in L2(w); Pw[n]=E[n]*w  (dual)
phi0=np.exp(-eta**2/4); phi1=-(eta/2)*phi0; phi2=(eta**2/4-0.5)*phi0
Dm=np.diag([-n/2 for n in range(N)]); P0=(Pw*phi0)@E.T*h
dist=np.abs(eta[:,None]-eta[None,:]); sg=np.sign(eta[:,None]-eta[None,:])
def Kop(kt): return np.exp(-kt*dist)*h
def Sop(kt): return sg*np.exp(-kt*dist)*h
def mat_mult(prof,Kg): return (Pw*prof)@(Kg@E.T)*h
def Bm(kt): return mat_mult(phi2,Kop(kt))
def Xm(kt,jt,sgn=1.0): return mat_mult(phi1,Kop(kt))+sgn*jt*mat_mult(phi0,Sop(kt))
def mu_herm(k,x):
    return np.linalg.norm(Xm(k*Om*sqrt(nu*x),Om*sqrt(nu*x)),2)
_NY={}
def mu_nys(k,x,n=None,L=22.0):
    n=n or NNYS
    if n not in _NY:
        e=np.linspace(-L,L,n); _NY[n]=(e,e[1]-e[0],np.exp(-e**2/8),e[:,None]-e[None,:])
    e,hh,g,d=_NY[n]; kt=k*Om*sqrt(nu*x); jt=Om*sqrt(nu*x); ex=np.exp(-kt*np.abs(d))
    T=((g*(-e/2))[:,None] + jt*g[:,None]*np.sign(d))*ex*g[None,:]
    return np.linalg.norm(T*hh,2)
def mu_major(k,x): return (1+2*np.exp(-0.5)/(Om*sqrt(nu*x)))/k
def mu(k,x): return mu_nys(k,x) if MUMODE=='nys' else mu_herm(k,x)
# ---------- (A) ----------
Rs=(100,150,200,250,300,400)
if 'A1' in PARTS: print("\n(A1) mu_k(R) = ||phi1 K_kt + jt phi0 S_kt||, and sup_{x>=R} E1(x)mu_k(x)/E1(R)mu_k(R)")
MU={}
for R in (Rs if 'A1' in PARTS else ()):
    row=[mu(k,R) for k in range(7)]; MU[R]=row
    xs=R*np.array([1,1.25,1.5,2,3,5]); mono=max(np.exp(-c1*x)*mu(0,x) for x in xs)/(np.exp(-c1*R)*row[0])
    print(R," ".join("%.3f"%v for v in row)," k=0 sup-ratio %.3f"%mono,flush=True)
if 'A3' in PARTS:
    print("\n(A3) truncation control at R: Hermite mu_k^N <= mu_k <= min(Nystrom-inf, PROVED majorant); k=0..6")
    for R in Rs:
        hN=[mu_herm(k,R) for k in range(7)]; n1=[mu_nys(k,R,NNYS) for k in range(7)]; n2=[mu_nys(k,R,2*NNYS-1) for k in range(7)]
        rich=[2*b-a for a,b in zip(n1,n2)]
        print("R=%d herm_N %s"%(R," ".join("%.4f"%v for v in hN)))
        print("      nys_h  %s"%" ".join("%.4f"%v for v in n1)); print("      nys_h/2 %s"%" ".join("%.4f"%v for v in n2))
        print("      Richdsn %s"%" ".join("%.4f"%v for v in rich)); print("      major  %s"%" ".join(["   -  "]+["%.4f"%mu_major(k,R) for k in range(1,7)]))
        print("      trunc. deficit (Rich - herm_N)/Rich: %s   %ds"%(" ".join("%.1f%%"%(100*(r-v)/r) for r,v in zip(rich,hN)),time.time()-T0),flush=True)
def block_run(k,R,steps=160):
    c=nu*(k*Om)**2; X1=R+8/c
    taus=np.linspace(np.log(R),np.log(X1),steps+1); dt=taus[1]-taus[0]; St=[]
    for tm in taus[:-1]+dt/2:
        x=np.exp(tm); M=Dm-c*x*np.eye(N)-1j*k*Om*a*sqrt(x)*P0-1j*beta*Bm(k*Om*sqrt(nu*x)); St.append(expm(M*dt))
    best=0;mx=0
    for j in range(1,len(taus)):
        S=np.eye(N,dtype=complex);acc=0
        for i in range(j-1,-1,-1):
            S=S@St[i]; s=np.linalg.norm(S,2); acc+=s*dt; mx=max(mx,s)
        best=max(best,acc)
    return best,mx
if 'A2' in PARTS: print("\n(A2) block constants: s_k = sup int||S_k||dsigma, M_k = max||S_k|| (wxi model, drift+base vorticity)")
SK={};MK={}
RB=(100,200,300,350,400,450,500,600,700)
for R in (RB if 'A2' in PARTS else ()):
    for k in (1,2,3):
        s,m=block_run(k,R,100); SK[(k,R)]=s; MK[(k,R)]=m
    print(R," ".join("k=%d s=%.3f M=%.3f"%(k,SK[(k,R)],MK[(k,R)]) for k in (1,2,3)),"  %ds"%(time.time()-T0),flush=True)
# ---------- (B) ----------
def sk(k,R):
    if k==0: return 2.0
    if (k,R) in SK: return SK[(k,R)]
    return SK[(3,R)]*(3/k)**2 if (3,R) in SK else None
for R in (RB if 'B' in PARTS and 'A2' in PARTS else ()):
    if R not in MU: MU[R]=[mu(k,R) for k in range(7)]
if 'B' in PARTS and 'A2' in PARTS: print("\n(B) majorant ladder k=0..6 (row 0 has both +-1 links). theta_1 in {0.5,1,1.5}; s_0=2")
for R in (RB if 'B' in PARTS and 'A2' in PARTS else ()):
    for th in (0.5,1.0,1.5):
        K=7; M=np.zeros((K,K)); g=beta*th*np.exp(-c1*R)
        for k in range(K):
            for kp in (k-1,k+1):
                if 0<=kp<K: M[k,kp]+=sk(k,R)*g*MU[R][kp]*(2 if k==0 else 1)
        Q=M.sum(1); two=sqrt(M[0,1]*M[1,0]); per=max(abs(np.linalg.eigvals(M)))
        print("R=%d th=%.1f Q0=%.2f Q1=%.2f Q2=%.2f 2cyc=%.3f Perron=%.3f"%(R,th,Q[0],Q[1],Q[2],two,per))
if 'B2' in PARTS: print("\n(B2) Gronwall exponent G(R)=int_R^inf beta*theta*E1(x)*rowmax(x) dx/x (theta=1), amplification<=M e^{M G}")
for R in (Rs if 'B2' in PARTS else ()):
    xs=np.geomspace(R,R+3000,60); vals=[]
    for x in xs:
        m=[mu(k,x) for k in range(3)]; vals.append(beta*np.exp(-c1*x)*max(2*m[1],m[0]+m[2]))
    G=np.trapezoid(vals,np.log(xs))
    print("R=%d G=%.3f  e^G=%.2f   (E1-integral check beta*E_1(c1 R)=%.3f)  %ds"%(R,G,np.exp(G),beta*exp1(c1*R),time.time()-T0),flush=True)
# ---------- (C) ----------
def ladder_run(R,th,sgn_dn,Kmax=2,steps=70,coupled=True):
    ks=list(range(-Kmax,Kmax+1)); nb=len(ks); X1=R+8/c1
    taus=np.linspace(np.log(R),np.log(X1),steps+1); dt=taus[1]-taus[0]; St=[]
    Pp=np.eye(N); Pp[0,0]=0   # border: k=0 on phi0-perp
    for tm in taus[:-1]+dt/2:
        x=np.exp(tm); jt=Om*sqrt(nu*x); E1=np.exp(-c1*x)
        A=np.zeros((nb*N,nb*N),dtype=complex)
        for ib,k in enumerate(ks):
            sgk=np.sign(k); kt=abs(k)*Om*sqrt(nu*x); c=nu*(k*Om)**2
            blk=Dm-c*x*np.eye(N)-1j*k*Om*a*sqrt(x)*P0-(1j*sgk*beta*Bm(kt) if k!=0 else 0)
            if k==0: blk=Pp@blk@Pp
            A[ib*N:(ib+1)*N,ib*N:(ib+1)*N]=blk
            if not coupled: continue
            for d in (1,-1):
                tk=k+d
                if tk not in ks: continue
                it=ks.index(tk)
                X=Xm(kt,jt,1.0 if d==1 else sgn_dn)
                amp=1j*beta*(th if d==1 else np.conj(th))*E1
                C=amp*X
                if tk==0: C=Pp@C
                A[it*N:(it+1)*N,ib*N:(ib+1)*N]+=C
        St.append(expm(A*dt))
    best=0;mx=0
    for j in range(1,len(taus)):
        S=np.eye(nb*N,dtype=complex);acc=0
        for i in range(j-1,-1,-1):
            S=S@St[i]; s=np.linalg.norm(S,2); acc+=s*dt; mx=max(mx,s)
        best=max(best,acc)
    return best,mx
if 'C' in PARTS: print("\n(C) coupled ladder k=-2..2 Galerkin: sup int||U||, max||U||  (uncoupled | literal-whc | conj-flipped down jt)")
for R in ((100,200,300,400) if 'C' in PARTS else ()):
    u=ladder_run(R,1.0,1.0,coupled=False)
    out=["unc %.2f/%.2f"%u]
    for th in (1.0,1.5):
        for sd in (1.0,-1.0):
            r=ladder_run(R,th,sd); out.append("th%.1f sd%+d %.2f/%.2f"%(th,sd,r[0],r[1]))
    print(R," | ".join(out)); sys.stdout.flush()
print("total %ds"%(time.time()-T0))
