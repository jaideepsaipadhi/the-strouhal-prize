import numpy as np, steadyom, psisrc
Rn,Nr,Nt=8.0,121,32
a,psi,om,D,h=steadyom.solve(Nr,Nt,Rn,50.0,verbose=False)
print("steady: R_n=%g Nt=%d D=%.5f"%(Rn,Nt,D),flush=True)
S_old=a.Rn*a.s_src*D
for p in (1,0):
    P,M=psisrc.PM(Nt,Rn,a.lam,0.0,p=p)
    # apply in Fourier: trace -> coefficients -> S coefficients -> physical
    tr=np.fft.fft(om[-1].astype(complex))/Nt
    b=np.linalg.solve(M,tr); Sc=P@b
    S_new=np.real(np.fft.ifft(Sc)*Nt)
    print("  p=%d  |S_new|=%.4e |S_old|=%.4e  rel diff=%.4f"
          %(p,np.linalg.norm(S_new),np.linalg.norm(S_old),
            np.linalg.norm(S_new-S_old)/np.linalg.norm(S_old)),flush=True)
    sn=np.fft.fft(S_new)/Nt; so=np.fft.fft(S_old)/Nt
    for m in (1,2,3):
        print("      m=%d new %+.4e%+.4ei | old %+.4e%+.4ei"%(m,sn[m].real,sn[m].imag,so[m].real,so[m].imag),flush=True)
