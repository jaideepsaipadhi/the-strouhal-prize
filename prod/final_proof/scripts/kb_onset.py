"""96: minimal K_low vs harmonic-amplitude decay (analytic energy-norm proxy) + buffer width. Float, INDICATIVE.
Model (96 sec 3):
  band row k, energy norm E_k: |v|^2 = k Om |v|^2_L2 + nu |grad v|^2_L2, dual on the data side.
  per-harmonic mean-flow inverse (ASSUMED certified, 85 Lemma C / certinv in the E_k norm):
        delta_k := ||L_k(Ubar)^-1||_{L2 -> E_k} <= gam / sqrt(k Om)          (gam = sqrt 2 : Re/Im split, kOm >= c_bar*)
  coupling by harmonic d of x-bar:  ||B_d v||_L2 <= (|U_d|_inf/sqrt(nu) + |grad U_d|_inf/sqrt(k Om)) |v|_{E_k}
  amplitude decay  |U_d| = A1 rho^{d-1},  |grad U_d| = G1 rho^{d-1}   (d = 1..25, both signs)
  => one-step band coupling  c(k) = 2 gam S(rho) [A1/sqrt(nu k Om) + G1/(k Om)],  S = (1-rho^25)/(1-rho)
  K_on(q_b) = min k with c(k) <= q_b.
  core<-band leak (Lemma 96-G, mu): the coupled core inverse alpha (E-norm) reaches the band only through the top
  harmonics; with a buffer of W harmonics inside the core whose own coupling is <= c, the leak factor is
  alpha * r^W with r = max(rho, c^{1/2}) (68: inverse blocks fall at the x-bar rate past |k-q| ~ 4);
  W(rho) = 4 + log(alpha/delta)/log(1/r).  K_low = K_on + W.
usage: python3 kb_onset.py"""
import numpy as np
nu, Om, gam = 2/65, 0.42, np.sqrt(2)
def c_of(k, A1, G1, rho): S = (1-rho**25)/(1-rho); return 2*gam*S*(A1/np.sqrt(nu*k*Om) + G1/(k*Om))
def K_on(A1, G1, rho, qb):
    S = (1-rho**25)/(1-rho); a = 2*gam*S*A1/np.sqrt(nu*Om); g = 2*gam*S*G1/Om
    sk = (a + np.sqrt(a*a + 4*qb*g))/(2*qb); return sk*sk
print("C_osc = 2 A1 S(rho), G_osc = 2 G1 S(rho).  59 main: C_osc = 0.25, G_osc = 2; pess C_osc = 0.5")
print("\nK_on(q_b) for fixed (C_osc, G_osc) -- rho only enters via the buffer:")
for Co, Go in ((0.1, 1.0), (0.25, 2.0), (0.5, 2.0)):
    for qb in (0.5, 0.25):
        # A1 S = Co/2
        a = gam*Co/np.sqrt(nu*Om); g = gam*Go/Om; sk = (a+np.sqrt(a*a+4*qb*g))/(2*qb)
        print("  C_osc=%.2f G_osc=%.1f q_b=%.2f : K_on = %6.0f" % (Co, Go, qb, sk*sk))
print("\nfixed first-harmonic amplitude A1 = 0.1, G1 = 0.8 (|U_1| of x-bar, 05/35 scale), vary decay rho:")
print("  rho   C_osc  K_on(q=.5)  K_on(q=.25)   W(alpha/delta=1e2)  W(1e4)   K_low(q=.25, 1e4)")
for rho in (0.2, 0.3, 0.45, 0.5, 0.6, 0.7):
    S = (1-rho**25)/(1-rho); k5, k25 = K_on(0.1, 0.8, rho, 0.5), K_on(0.1, 0.8, rho, 0.25)
    r = max(rho, np.sqrt(0.25)); W2 = 4+np.log(1e2)/np.log(1/r); W4 = 4+np.log(1e4)/np.log(1/r)
    print("  %.2f  %.3f  %8.0f   %8.0f      %6.1f        %6.1f     %6.0f" % (rho, 2*0.1*S, k5, k25, W2, W4, k25+W4))
print("\nc(k) at the sandbox-comparable point (A1=0.1,G1=0.8,rho=.45): " +
      " ".join("k=%d:%.2f" % (k, c_of(k, 0.1, 0.8, 0.45)) for k in (4, 16, 64, 130, 200, 290, 400)))
