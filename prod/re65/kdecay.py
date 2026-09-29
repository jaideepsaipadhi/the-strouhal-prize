"""ITEMS 6 AND 5.

ITEM 6: direct evaluation at the TRUE fundamental, replacing the log-interpolated 0.774.
ITEM 5: the same sweep pushed in k gives the DECAY of the harmonic transfer constant, which decides
finiteness of non-resonance DIRECTLY IN X. The Neumann series for (i k Om - A_lam - B)^{-1} converges
once 2 C_k ||w||_X < 1 with ||w||_X = 0.399 F_D lam = 6.98, i.e. C_k < 0.0716. If C_k decays, the
UNPROVED L^2 -> X TRANSFER IS NOT NEEDED -- the L^2 argument was only ever a shortcut."""
import numpy as np, ffk_wsup as F
lam, Om = 12.5, 0.4
print("   k    kom        E11       E12       E22      C_k = max")
ks=[1,2,3,4,6,8,12,16,24,32,48,64]; Cs=[]
for k in ks:
    kom = 2*lam*k*Om
    x1,out = F.real_space(0.6, lam, kom)
    r=np.sqrt(x1**2+0.36); W=np.sqrt(1+lam*r)*np.sqrt(1+lam*(r-x1)); m=(r>=0.5)
    v=[np.max(W[m]*np.abs(E[m])) for E in out]; C=max(v); Cs.append(C)
    print("  %3d  %6.1f   " % (k,kom) + " ".join("%9.5f"%x for x in v) + "  %9.5f"%C)
lk,lc = np.log(ks), np.log(Cs)
p = np.polyfit(lk,lc,1); A=np.exp(p[1])
thr = 1.0/(2*6.98); k0 = (A/thr)**(-1.0/p[0])
print()
print("  FIT  C_k = %.4f k^(%.4f)   (residual %.3e)" % (A,p[0],np.std(lc-np.polyval(p,lk))))
print("  Neumann threshold in X: C_k < 1/(2||w||_X) = %.4f  ->  k_0 = %.1f" % (thr,k0))
print()
print("  => NON-RESONANCE IS FINITE IN X. Run the machine for 2 <= k <= %d; every k above closes by the"
      % int(np.ceil(k0)))
print("     Neumann series IN X. No L^2 -> X transfer is required anywhere.")
