"""ITEM 4 on the om annulus: Hopf eigenvalue, self-consistent in the far-field condition.
A(lam_e) x = 0 with A = J - lam_e B, B = identity on INTERIOR om rows only. The local absorbing row
depends on lam_e through mu, so this is nonlinear in lam_e: fixed point with EIGENVECTOR-OVERLAP
selection (never largest growth -- that is what let the mode hop branches before)."""
import os
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, omann, steadyom

def Bmat(a):
    d=np.zeros(2*a.n+1)          # +1 for the drag unknown D; its row carries no time derivative
    for i in range(1,a.Nr-1):
        for j in range(a.Nt): d[a.O(i,j)]=1.0
    return sp.diags(d).tocsc()

def modes(a,psi,om,lam_e,nev,sigma,prev=None):
    r,T=a.r,a.T
    R=r[:,None]
    U1=(steadyom.dth(psi,a)/R)*np.cos(T)-(-steadyom.dxi(psi,a.dxi)/R)*np.sin(T)
    U2=(steadyom.dth(psi,a)/R)*np.sin(T)+(-steadyom.dxi(psi,a.dxi)/R)*np.cos(T)
    a.lam_e=lam_e; a.symbol()
    J=a.assemble(U1,U2,steadyom.dxi(om,a.dxi)/R,steadyom.dth(om,a)).tocsc()
    B=Bmat(a)
    # A(lam_e) already contains -lam_e on interior om rows, so add it back to get the pencil at 0
    J0=(J+lam_e*B).tocsc()
    vals,vecs=spla.eigs(J0,k=nev,M=B,sigma=sigma,which='LM')
    if prev is None:
        # *** NEVER SELECT BY LARGEST GROWTH. *** This project's own run_hopf_e.py says so, and the
        # first pass here violated it: it took argmax(Re) inside a wide St window, which is exactly how
        # a boundary-manufactured unstable mode gets picked. At R_n=16 that grabbed a NEW low-frequency
        # mode (St 0.0897) instead of continuing the R_n=8 branch (St 0.1435 -> 0.1459).
        # Select by proximity to the TARGET STROUHAL number, which is R_n-stable for a physical mode.
        stg = float(os.environ.get('ST_TARGET', '0.145'))
        i = int(np.argmin([abs(abs(vals[j].imag)/np.pi - stg) for j in range(len(vals))]))
        ov=1.0
    else:
        o=[abs(np.vdot(prev,vecs[:,j]))/(np.linalg.norm(prev)*np.linalg.norm(vecs[:,j]))
           for j in range(vecs.shape[1])]
        i=int(np.argmax(o)); ov=max(o)
    return vals[i],vecs[:,i],ov

def hopf(Nr,Nt,Rn,Re,sigma=0.02+0.45j,nev=8,tol=1e-9,itmax=15,relax=0.6,verbose=False,a=None):
    a,psi,om,D0,_=steadyom.solve(Nr,Nt,Rn,Re,verbose=False,amap=a)
    le,vec,_=modes(a,psi,om,0.0,nev,sigma)
    for it in range(itmax):
        new,vec,ov=modes(a,psi,om,le,nev,sigma,prev=vec)
        step=abs(new-le); le=le+relax*(new-le)
        if verbose: print("      it %2d  lam_e = %+.6f %+.6fi  |d|=%.2e ov=%.4f"%(it,le.real,le.imag,step,ov))
        if step<tol: break
    return a,psi,om,D0,le,vec

if __name__=='__main__':
    print("=== FAR-FIELD TRUNCATION: drag vs R_n (local absorbing BC), Re=50 ===")
    prev=None
    for Rn,Nr in ((8.0,161),(16.0,321),(32.0,641)):
        a,psi,om,drag,_=steadyom.solve(Nr,64,Rn,50.0,verbose=False)
        d=("  drift %+.3e (%.2f%%)"%(drag-prev,100*abs(drag-prev)/abs(drag))) if prev else ""
        print("   R_n=%5.1f Nr=%4d   C_Df = %.6f%s"%(Rn,Nr,drag,d)); prev=drag
    print("\n=== ITEM 4: Hopf eigenvalue on the om annulus, R_n=16 ===")
    print("    Re     sigma        Omega        St")
    res=[]
    for Re in (44.0,46.0,48.0,50.0):
        try:
            a,psi,om,drag,le,vec=hopf(241,96,16.0,Re)
            res.append((Re,le)); print("  %5.1f   %+10.6f  %+10.6f  %8.4f"%(Re,le.real,le.imag,le.imag/np.pi),flush=True)
        except Exception as e:
            print("  %5.1f   FAILED: %s"%(Re,e),flush=True)
    if len(res)>=2:
        x=np.array([r[0] for r in res]); y=np.array([r[1].real for r in res])
        p=np.polyfit(x,y,1); print("\n  d sigma/d Re = %+.6e  (transversality)"%p[0])
        if y[0]*y[-1]<0: print("  Re_c = %.3f   (physical ~46.7)"%(-p[1]/p[0]))
        else: print("  no sign change in window; sigma is %s throughout"%("positive" if y[0]>0 else "negative"))
