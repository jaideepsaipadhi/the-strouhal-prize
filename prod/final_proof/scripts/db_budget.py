"""db_budget.py -- 135: full loop budget Pi_k = G_k kappa_k (rho_R,k + eps_k) for a DIRICHLET core edge at
R_e in {300, 1000, 3000} with core ring end rho_c in {50, 90}; allowed eps_k for Pi_k <= 0.1; cost of a two-level
radial layout (level 1 = existing doc80/L80f core on [1,100]; level 2 = buffer (100, R_e] carried only for the
harmonics that need it).  All inputs IND:
  rho_R laws : 126 er_budget fits (Oseen-e1, square box, rho_c=12), SUM of families (dip, drag, W0), dip p=2 fixed.
  G_k        : 126 er_amp (k=0: 3.7 at Lb=160, unconverged; k=2,3 interpolated).
  kappa_k    : db_near_*.json (REAL orbit mean flow; k=1 raw AND Omega-bordered); fallback 115 values for k=4,16.
usage: python3 db_budget.py   (< 1 s)"""
import json, os, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
fit = {(0, 'dip'): (0.741, 2.0), (0, 'drag'): (0.302, 1.03), (0, 'W0'): (0.042, 2.36),
       (1, 'dip'): (0.768, 2.0), (1, 'W0'): (0.045, 2.65), (2, 'dip'): (0.789, 2.0), (2, 'W0'): (0.044, 3.36),
       (3, 'dip'): (0.70, 2.0), (3, 'W0'): (0.035, 4.2), (4, 'dip'): (0.607, 2.0), (4, 'W0'): (0.027, 5.03),
       (16, 'dip'): (0.601, 2.0)}
G = {0: 3.7, 1: 1.2, 2: 0.5, 3: 0.026, 4: 1.4e-3, 16: 1e-4}
kap = {3: 1.03, 4: 1.03, 16: 1.19}; src = {3: '115 (k=4 value)', 4: '115', 16: '115'}
kap_steady = {1: 17.8, 2: 1.02}
for fn in sorted(glob.glob(os.path.join(HERE, 'db_near_R40_h*.json'))):
    for k, v in json.load(open(fn)).items():
        k = int(k); tag = os.path.basename(fn)
        if k == 1:
            kap['1raw'] = v['kappa']; kap[1] = v['kappa_border']; src[1] = src['1raw'] = tag
        else:
            kap[k] = v['kappa']; src[k] = tag
for k in (0, 1, 2):
    kap.setdefault(k, {0: float('nan'), 1: 17.8, 2: 1.02}[k]); src.setdefault(k, 'MISSING -> 115 steady proxy')
def rhoR(k, x):   # x = rho_c/R_e
    return sum(a*x**p for (kk, f), (a, p) in fit.items() if kk == k)
print("# kappa_k used:", {k: (round(v, 3), src.get(k)) for k, v in kap.items()})
print("\n# Pi_k = G kappa (rho_R + eps); column 'eps_max' = largest ring-relative defect with Pi_k <= 0.1 (neg = impossible)")
rows = []
for rho_c in (50., 90.):
    for Re in (100., 300., 1000., 3000.):
        x = rho_c/Re; line = f"rho_c={rho_c:3.0f} R_e={Re:5.0f} |"
        for k in (0, 1, 2, 3, 4, 16):
            kk = kap[k]; r = rhoR(k, x); Pi = G[k]*kk*r; em = 0.1/(G[k]*kk) - r
            line += f" k{k}: rho {r:.1e} Pi0 {Pi:.2e} epsmax {em:+.1e} |"
            rows.append(dict(rho_c=rho_c, R_e=Re, k=k, rho_R=r, kappa=kk, G=G[k], Pi_eps0=Pi, eps_max=em))
        if 1 in kap and '1raw' in kap:
            r = rhoR(1, x); line += f" [k1 unbordered: Pi0 {G[1]*kap['1raw']*r:.2e}]"
        print(line)
# ---- cost: two-level radial layout
nu = 2/65; M_core = 125; n_core = 1449; N_core = (2*M_core+1)*n_core          # L80f: 3.64e5 per harmonic
lam = lambda k: 2*np.pi/(k*0.441435) if k else np.inf                        # convective wavelength (U ~ 1)
print(f"\n# cost. level 1 = doc80 core [1,100], n={n_core}, M={M_core}: {N_core:.3g} unknowns / harmonic")
print("# level 2 = (100, R_e]: angular dx/w = 0.71 (L80f's value at r=100, w = sqrt(4 nu r) wake width) -> M_out;")
print("#   radial p=10 elements, h <= lambda_k (k>=1, convective wavelength) or geometric ratio 1.5 (k=0) + edge layer (20 dofs);")
print("#   k_out = harmonics carried by level 2 (those with Pi_k(R_e=100) > 0.1 or wake e^{-nu k^2 Om^2 (R_e-100)} > 1e-3).")
cost = []
for Re in (300., 1000., 3000.):
    w = np.sqrt(4*nu*Re); M_out = int(np.ceil(np.pi*Re/(0.71*w)))
    ks = [k for k in range(0, 17) if (k <= 2) or np.exp(-nu*k**2*0.441435**2*(Re-100)) > 1e-3]
    tot = 0; s = f"R_e={Re:5.0f}: M_out={M_out:4d} |"
    for k in ks:
        n_out = 20 + (10*int(np.ceil(np.log(Re/100)/np.log(1.5))) if k == 0 else 10*int(np.ceil((Re-100)/lam(k))))
        N = (2*M_out+1)*n_out; tot += N; s += f" k{k}: n_out={n_out} N_out={N:.2e} ({N/N_core:.2f}x core) |"
        cost.append(dict(R_e=Re, k=k, M_out=M_out, n_out=n_out, N_out=N, ratio=N/N_core))
    print(s + f"  sum over carried k: {tot:.2e} = {tot/N_core:.2f} core-harmonics; one-level alt (M_out on [1,R_e] all k): "
          f"{(2*M_out+1)*(n_core+ (10*int(np.ceil((Re-100)/lam(1))))):.2e}/harmonic")
json.dump(dict(kappa=kap, src=src, budget=rows, cost=cost), open(os.path.join(HERE, 'db_budget.json'), 'w'), indent=1, default=str)
