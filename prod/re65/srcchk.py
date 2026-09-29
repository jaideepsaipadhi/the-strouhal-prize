"""Does the om-trace form of the psi exterior source reproduce s_src*D on the STEADY state?
S = R_n (Lam - Q2 - 2)^{-1} om|_{R_n}   vs   R_n s_src D."""
import numpy as np, steadyom
for Rn,Nr,Nt in ((8.0,121,64),(16.0,241,64)):
    a,psi,om,D,h=steadyom.solve(Nr,Nt,Rn,50.0,verbose=False)
    k=np.fft.fftfreq(a.Nt,d=1.0/a.Nt)
    F=np.fft.fft(np.eye(a.Nt),axis=0)/a.Nt; Fi=np.conj(F.T)*a.Nt
    Lam=np.real(Fi@(np.diag(np.abs(k).astype(float))@F))
    M=Lam-np.diag(a.q2)-2*np.eye(a.Nt)
    S_new=a.Rn*np.linalg.solve(M, om[-1].astype(complex))
    S_old=a.Rn*a.s_src*D
    print("  R_n=%4.1f D=%.5f |S_new|=%.4e |S_old|=%.4e  rel diff=%.3f"
          %(Rn,D,np.linalg.norm(S_new),np.linalg.norm(S_old),
            np.linalg.norm(S_new-S_old)/np.linalg.norm(S_old)),flush=True)
    sn=np.fft.fft(S_new)/a.Nt; so=np.fft.fft(S_old)/a.Nt
    for m in (1,2,3):
        print("     m=%d new %+.4e%+.4ei | old %+.4e%+.4ei"%(m,sn[m].real,sn[m].imag,so[m].real,so[m].imag),flush=True)
