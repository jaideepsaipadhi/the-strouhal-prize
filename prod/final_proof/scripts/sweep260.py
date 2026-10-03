"""260: exterior K* sweep with ALL C2-cut constants (smootherstep s = 6t^5-15t^4+10t^3 on the same supports) and the z_K slots.
= sweep249 with: (i) ring sups c1s/hess/lap/dlap from sup|s'|,|s''|,|s'''| = 15/8, 10/sqrt3, 60 (cchi260_arb.py);
(ii) C_chi ext 4.79775 / core 1.36497 (cchi260_arb.py; Lambda_S unchanged); (iii) c1 = 1.346475 (c1_260_arb.py, C2 ramp);
(iv) c-row: c_z = 12.8852 on z_K 1_{r<rho_b} (249, C2) + c_ee = 12.0415 on z_K 1_{r>=rho_b} (zk260_arb.py; disjoint split at rho_b);
(v) e-row (Delta w_ee^tail / lambda_O): e_ring = 0.202013 on the unsplit ring, e_z = 3.7645 on z_K 1_{r<rho_b},
    (1 + e_out) = 4.6097 on z_K 1_{r>=rho_b} (loc slot, [rho_b, 50] + ramp piece) -- the flux-class part on r >= 50 is OPEN (not included).
Lemma P (alpha 10.28, beta^ 5.72, core 26.05/13.56/14.50) is a proof-internal test construction, not a frozen-ring cut: unchanged.
Lam0/Lam0p: [20, 34.7] 0.8837/0.9070; r >= rho_b regional max 0.6507/0.5520 ([28.9,100]; [100,200] 0.174/0.115; street beyond 200 ASSUMED <= these, S1).
v67 (2026-10-01): production BC is DTN (309): adopted c1 = 1.412598 (C2, edge N), E_RING = 0.194099.
Float, IND.  usage: OMP_NUM_THREADS=1 python3 sweep260.py [Omega=0.4355]"""
import sys, numpy as np
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.4355
nu = 2/65; J = 16
D0S = np.geomspace(1e-7, 0.1, 600)
CUTS = {3: (1.5, 6.0, 12.0), 5: (15/8, 10/np.sqrt(3), 60.0)}
def steps(K, c):
    Uinf, gf, gsym, L1, L1p = c['U'], c['gf'], c['gs'], c['L1'], c['L1p']
    th = lambda s: s*(1 + J/K)**(s + 1); Omp = Om - gf/K
    aa = Uinf/np.sqrt(K); c1 = th(0.5)*L1/K**1.5; c2 = (gsym + th(0.5)*L1p/K)/K
    f = lambda Y: nu*Y*Y - (lambda T: T + c1*T*Y + c2*T*T)((1 + aa*Y)/Omp)
    lo, hi = 0.0, 1.0
    while f(hi) < 0: hi *= 2
    for _ in range(200):
        mid = (lo+hi)/2; lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    Y = hi; T = (1 + aa*Y)/Omp; U1 = Uinf + th(1.0)*L1/K; b1 = T + 1/Om
    P = 2*U1*K**-0.75*(b1 + 1/Om); Q = nu*K**-0.5*b1/Om; X = (P + np.sqrt(P*P + 4*Om*Q))/(2*Om)
    return T, Y, X
CORE = dict(U=1.3895, gf=8.2634, gs=4.1304, L1=1.7767, L1p=3.194)
EXTA = dict(U=1.43, gf=8.5798, gs=4.2924, L1=1.7767, L1p=3.194, Ur=1.43, gS=0.55212, Gw=1.1731)
def block(K, which, c, CX, LAM, cut, MU=0.0):
    s1, s2, s3 = CUTS[cut]
    T, Y, X = steps(K, c)
    if which == 'core':
        S, gS, Gw, Ur, al, ga, bh = (37., 50.), 0.33650, 0.51649, c['U'], 26.05, 13.56, 14.50
        t1 = min(CX*(Om*al*K**-0.25*d**-0.5*X + Om*ga*d**1.5*K**0.5*Y + bh*np.sqrt(d)*MU) for d in D0S)
    else:
        S, gS, Gw, Ur, al, bh = (20., 24.), c['gS'], c['Gw'], c['Ur'], 10.28, 5.72
        t1 = min(CX*(Om*al*K**-0.25*d**-0.5*X + Om*bh*np.sqrt(2)*d*K**0.25*np.sqrt(T*Y)) for d in D0S)
    a, b = S; L = np.log(b/a)
    c1s, hess, lap, dlap = s1/(a*L), (s2/L + s1)/(a*a*L), s2/(a*L)**2, (s3/L + 2*s2)/(a**3*L**2)
    Psi0 = t1/(Om*CX*K); gu = Y/np.sqrt(K); uS = T/K
    T2 = nu*((2*c1s + np.sqrt(2)*CX)*gu + (2*hess + lap)*uS + dlap*Psi0)
    T3 = Ur*(2*c1s*uS + lap*Psi0) + uS*(Ur*c1s + (gS*c1s + Ur*hess)*LAM) + LAM*c1s*Gw*Psi0
    return t1 + T2 + T3, gu, uS
# variant: (label, cut_ext, CX_ext, cut_core, CX_core, c1, c_z, c_ee, (L0,L0p) in, (L0,L0p) out)
V = {
 '249 reproduced (C1 ring, c1 1.3424, c_z 12.8852)':      (3, 4.1300, 3, 1.1936, 1.3424, 12.8852, 0.0),
 'C2 ext ring + c1 C2, core C1':                          (5, 4.79775, 3, 1.1936, 1.346475, 12.8852, 0.0),
 'C2 ext+core, c1, c_z (no c_ee)':                        (5, 4.79775, 5, 1.36497, 1.346475, 12.8852, 0.0),
 'C2 all + c_ee, 0F c1 (260 adopted; superseded v67)':   (5, 4.79775, 5, 1.36497, 1.346475, 12.8852, 12.0415),
 '**C2 all + c_ee, DTN c1 (v67 adopted, 309)**':          (5, 4.79775, 5, 1.36497, 1.412598, 12.8852, 12.0415),
 'C1 all + c_ee (comparison)':                            (3, 4.1300, 3, 1.1936, 1.3424, 12.8348, 12.0415),
}
LIN, LOUT = (0.8837, 0.9070), (0.6507, 0.5520)
E_RING, E_Z, E_OUT1 = 0.194099, 3.7645, 1 + 3.60974   # v67: E_RING = DTN e-row (309 §1.2); 0F value was 0.202013
def ext(K, v):
    ce, CXe, cc, CXc, c1, cz, cee = v
    ring, gu, uS = block(K, 'ext', EXTA, CXe, 16.497, ce)
    zin = LIN[0]*gu + LIN[1]*uS; zout = LOUT[0]*gu + LOUT[1]*uS
    x = c1*ring + cz*zin + cee*zout
    dw = E_RING*ring + E_Z*zin + E_OUT1*zout          # Delta w_ee^tail / lambda_O  (loc slots only)
    return x, c1*ring, cz*zin, cee*zout, dw
coreE = lambda K, v, mu=0.0: block(K, 'core', CORE, v[3], 46.213, v[2], mu)[0]
def thresh(v, target, mu):
    g = lambda K: coreE(K, v, mu)*ext(K, v)[0] - target
    lo, hi = 120.0, 1e12
    for _ in range(90):
        mid = np.sqrt(lo*hi); lo, hi = (mid, hi) if g(mid) > 0 else (lo, mid)
    return hi
if __name__ == '__main__':
    for nm, v in V.items():
        print(nm)
        for K in (120, 7680, 1.23e5, 1e6, 1e7, 1e8):
            x, r, zi, zo, dw = ext(K, v)
            print(f"   K={K:>8g}: x={x:.4g} (ring {r:.4g}, c_z-term {zi:.3g}, c_ee-term {zo:.3g})  core(W2) {coreE(K, v):.4g}  "
                  f"xy(W2)={coreE(K, v)*x:.4g}  dw/lam={dw:.4g}")
    for nm, v in V.items():
        k0 = thresh(v, 2.5, 1.0); kk = np.geomspace(k0, 1e10, 200); vals = [coreE(K, v, 1.0)*ext(K, v)[0] for K in kk]
        k2 = thresh(v, 2.5, 0.0)
        print(f"{nm}: xy<=2.5: {k2:.4e} (W2) {k0:.4e} (W0); xy<=2.0: {thresh(v,2.0,0.0):.4e} / {thresh(v,2.0,1.0):.4e}; mono {all(np.diff(vals)<0)}; "
              f"dw/lam at K*(W2) {ext(k2, v)[4]:.4f}, at K*(W0) {ext(k0, v)[4]:.4f}")
