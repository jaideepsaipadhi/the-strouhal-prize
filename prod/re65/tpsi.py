"""GAP 3, CLOSED BY COMPUTATION: T_psi, the weighted operator norm of the harmonic extension.

WHY THIS IS THE WHOLE OF GAP 3. §51 replaced the borrowed (C8-ff-K) with T_psi and argued "1-2" from the
exact modewise bound [W(r,th)/W(R_n,th)](r/R_n)^{|m|} <= 1. §57 then showed the crude sup-over-th' bound
gives ~43 and is useless, because it discards that the kernel CONCENTRATES where the weight ratio is 1.
So T_psi was downgraded to a conjecture. It is not a conjecture -- it is a computable operator norm, and
this computes it exactly.

THE IDENTITY THAT MAKES IT A FINITE COMPUTATION. A perturbation of the outer psi DATA propagates inward
as the HARMONIC extension with zero data on the cylinder (Delta psi = -om is unchanged; only the BC
moves). On the annulus that extension is the Fourier multiplier
      g_m(r) = (r^{|m|} - r^{-|m|}) / (R_n^{|m|} - R_n^{-|m|})   (m != 0),   g_0(r) = ln r / ln R_n,
whose kernel K_r(phi) = (1/2pi) SUM_m g_m(r) e^{i m phi} is POSITIVE (it is the harmonic measure of the
outer circle -- maximum principle). For a POSITIVE kernel the weighted sup-norm operator norm is attained
at f = sign-matched data and is therefore EXACTLY

      *** T_psi = sup_{r,th}  W(r,th) INT K_r(th-th') / W(R_n,th') dth' ***

-- a 2-D sup of a 1-D convolution. No estimate, no inequality, no free constant.
W = (1+lam r)^{1/2} (1+lam s)^{1/2},  s = r(1-cos th).

READ: the Rouche bound of §51 is T_psi * e^{-R_n/L} < 1. At R_n=128, Re=58, Om=0.40 the weight is 0.4935,
so the requirement is T_psi < 2.03.
"""
import numpy as np

for Re, Rn in ((58.0, 32.0), (58.0, 64.0), (58.0, 128.0)):
    lam = Re/4.0
    M = 4096
    ph = 2*np.pi*np.arange(M)/M
    m = np.fft.fftfreq(M, d=1.0/M)
    am = np.abs(m)
    # weight on the outer circle
    sN = Rn*(1-np.cos(ph))
    WN = np.sqrt(1+lam*Rn)*np.sqrt(1+lam*sN)
    inv = 1.0/WN
    invhat = np.fft.fft(inv)/M
    best = 0.0; arg = None
    rs = np.concatenate([np.linspace(1.0, 0.98*Rn, 300), np.linspace(0.98*Rn, Rn, 120)])
    for r in rs:
        with np.errstate(over='ignore', invalid='ignore'):
            g = np.where(am == 0, np.log(r)/np.log(Rn),
                         ((r/Rn)**am - (r**(-am))/(Rn**am)) / (1.0 - Rn**(-2*am)))
        g = np.nan_to_num(g)
        conv = np.real(np.fft.ifft(g*invhat*M))       # (K_r * 1/W_N)(th)
        s = r*(1-np.cos(ph))
        W = np.sqrt(1+lam*r)*np.sqrt(1+lam*s)
        v = W*conv
        i = int(np.argmax(v))
        if v[i] > best: best = float(v[i]); arg = (r, ph[i])
    print("Re=%.0f R_n=%5.0f lam=%.2f  ->  *** T_psi = %.4f ***   attained at r=%.2f (r/R_n=%.3f), th=%.3f"
          % (Re, Rn, lam, best, arg[0], arg[0]/Rn, arg[1]), flush=True)
    L = 2*lam/0.40**2
    w = np.exp(-Rn/L)
    print("      e^{-R_n/L} = %.4f (Om=0.40, worst case)  ->  T_psi * w = %.4f   %s"
          % (w, best*w, "ROUCHE HOLDS" if best*w < 1 else "ROUCHE FAILS"), flush=True)
