"""Proof-ledger numbers that the FreeFEM run fixes, from cdcl_<tag>.csv alone (run while/after A finishes).
Usage: python3 ffgaps.py cdcl_A.csv [Re=65]"""
import sys, numpy as np
f = sys.argv[1]; Re = float(sys.argv[2]) if len(sys.argv) > 2 else 65.0; nu = 2/Re
t, cd, cl = np.loadtxt(f, delimiter=",", skiprows=1).T
# lift peaks -> amplitude envelope
i = np.where((cl[1:-1] > cl[:-2]) & (cl[1:-1] >= cl[2:]) & (cl[1:-1] > 0))[0] + 1
tp, ap = t[i], cl[i]
if len(ap) < 6: sys.exit("not enough lift peaks yet (t_end=%.1f)" % t[-1])
T = np.median(np.diff(tp[-6:])); Om = 2*np.pi/T; Ainf = ap[-3:].mean()
print("t_end=%.1f  T=%.4f  St=2/T=%.5f  Om=%.5f  Cl_amp=%.4f  Cd_mean(last 3 periods)=%.4f"
      % (t[-1], T, 2/T, Om, Ainf, cd[t > t[-1]-3*T].mean()))
# (B3) amplitude relaxation: |A_inf - A(t)| ~ e^{-lam t} in the saturation phase -> Floquet multiplier of the amplitude mode
dev = np.abs(Ainf - ap); m = (dev > 1e-4*Ainf) & (dev < 0.3*Ainf) & (tp < tp[-3])
if m.sum() >= 3:
    lam = -np.polyfit(tp[m], np.log(dev[m]), 1)[0]; mu = np.exp(-lam*T)
    print("(B3) amplitude-mode decay rate lam=%.4f  Floquet multiplier mu=exp(-lam T)=%.3f  -> 1/(1-mu)=%.2f"
          " (predicted ||DF^-1|| scale; Re=50 value was ~70 at mu=0.79)" % (lam, mu, 1/(1-mu)))
else: print("(B3) saturation phase not yet resolved (need decaying |A_inf-A| over >=3 peaks)")
# growth phase (linear Hopf rate at this Re)
g = (ap < 0.1*Ainf) & (tp > 15)
if g.sum() >= 3: print("      linear growth rate sigma_r=%.4f  (Landau check: sat. rate ~2 sigma_r)" % np.polyfit(tp[g], np.log(ap[g]), 1)[0])
# (A) far-wake constants: deficit amplitude A = D/sqrt(4 pi nu) with D = mean drag (radius units: D = Cd)
D = cd[t > t[-1]-3*T].mean(); A = D/np.sqrt(4*np.pi*nu)
print("(A)  nu=%.5f  D=%.4f  deficit amplitude A=D/sqrt(4 pi nu)=%.4f  (Re=50 ledger: 2.144)" % (nu, D, A))
print("     phi-level threshold R0 > 66.96*(A/2.144)^2 = %.1f   energy threshold R0 > (2 A C_T0)^2 = %.1f  (proof ring R0=100/200)"
      % (66.96*(A/2.144)**2, (2*A*1.6056)**2))
print("     amplification exp(2 A c2/sqrt R0) scales as exp(%.3f x Re50-exponent)  (ratio A/A50=%.4f)" % (A/2.144, A/2.144))
