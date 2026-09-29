"""EXACT-SOLUTION TEST OF THE psi-SOURCE OPERATOR -- zero physics ambiguity.
Take a KNOWN exterior Oseen solution om = e^{lam x1} K_{n0}(mu r) e^{i n0 th} (exact for u = e_1),
feed its TRACE at R_n through S = P M^{-1}, and compare against the DIRECT quadrature of
    S_m = R_n^{|m|} int_{R_n}^inf s^{1-|m|} om_m(s) ds
computed from the same known field. If S = P M^{-1} is right these agree to quadrature accuracy.
This tests MY ALGEBRA ONLY -- it does not care whether the real flow is Oseen at R_n."""
import numpy as np
from scipy.special import ive, kve
from scipy.integrate import quad
import psisrc

def om_modes(r, Nt, lam, mu, n0):
    """om_m(r) for om = e^{lam r cos th} K_{n0}(mu r) e^{i n0 th}, via Jacobi-Anger (scaled)."""
    k=np.fft.fftfreq(Nt,d=1.0/Nt).astype(int)
    out=np.zeros(Nt,complex)
    for i,m in enumerate(k):
        d=abs(int(m)-n0)
        out[i]=ive(d,lam*r)*kve(abs(n0),mu*r)     # e^{lam r} e^{-mu r} = 1 when mu = lam
    return out

for Rn in (8.0,20.0):
    Nt=32; Re=50.0; nu=2.0/Re; lam=1.0/(2*nu); mu=lam; n0=1
    k=np.fft.fftfreq(Nt,d=1.0/Nt).astype(int)
    tr=om_modes(Rn,Nt,lam,mu,n0)                       # the trace, in m-coefficients
    # DIRECT: S_m = R_n int_1^inf u^{1-|m|} om_m(R_n u) du
    Sd=np.zeros(Nt,complex)
    for i,m in enumerate(k):
        am=abs(int(m)); d=abs(int(m)-n0)
        f=lambda u: u**(1-am)*ive(d,lam*Rn*u)*kve(abs(n0),mu*Rn*u)
        v1,_=quad(f,1.0,3.0,limit=200,epsabs=0,epsrel=1e-10)
        v2,_=quad(f,3.0,400.0,limit=200,epsabs=0,epsrel=1e-8)
        Sd[i]=Rn*(v1+v2)
    P,M=psisrc.PM(Nt,Rn,lam,0.0,p=1)
    b=np.linalg.solve(M,tr); Sop=P@b
    print("  R_n=%4.1f  cond(M)=%.3e   rel err |S_op - S_direct|/|S_direct| = %.3e"
          %(Rn,np.linalg.cond(M),np.linalg.norm(Sop-Sd)/np.linalg.norm(Sd)),flush=True)
    print("     b should be delta at n0=%d :  |b|max at n=%d, |b_n0|/|b|max = %.3e"
          %(n0,k[np.argmax(abs(b))],abs(b[list(k).index(n0)])/np.abs(b).max()),flush=True)
