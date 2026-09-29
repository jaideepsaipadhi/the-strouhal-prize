"""er_budget.py -- 126 §5: fit rho_R laws from er_box logs, combine with er_amp gains G_k, extrapolate to production radii.
Loop word (Lemma 117-R) Pi_k ~ G_k * rho_R,k, with G_k = XY/(y * eps_y) = loop per unit RELATIVE ring defect (er_amp.log,
largest box).  Laws (fit on the two largest R_e per k):  dip ~ a (rho_c/R_e)^p,  drag(k=0) ~ a (rho_c/R_e)^p.
Extrapolation assumes the potential/flux mechanisms are scale-free (they are: harmonic/flux data), IND.  < 1 s."""
import re, numpy as np
rows = []
for fn in ('er_box_h04.log', 'er_box_h04_k124.log', 'er_box_h06_k0.log', 'er_box_h02_k16.log'):
    for L in open('/root/cyl/prod/final_proof/scripts/' + fn):
        if not L.startswith('k='): continue
        k = int(L[2:4]); Re = float(re.search(r'R_e=\s*([\d.]+)', L).group(1))
        for fam, v in re.findall(r'(dip|W0|W1|drag): ([\d.e+-]+)', L): rows.append((k, Re, fam, float(v), fn))
rc = 12.0
G = {0: 3.7, 1: 1.2, 2: 0.5, 4: 1.4e-3, 16: 1e-4}   # er_amp (k=0: Lb=160 box, still falling with box; k=2,16 interpolated, IND)
fits = {}
print("# er_budget  fits rho_R = a (rho_c/R_e)^p  on the two largest R_e")
for k in (0, 1, 2, 4, 16):
    for fam in ('dip', 'drag', 'W0'):
        pts = sorted({(Re, v) for (kk, Re, f, v, fn) in rows if kk == k and f == fam})
        if len(pts) < 2: continue
        (r1, v1), (r2, v2) = pts[-2], pts[-1]
        p = np.log(v1/v2)/np.log(r2/r1); a = v2/(rc/r2)**p; fits[(k, fam)] = (a, p)
        print(f"k={k:2d} {fam:4s}: p = {p:5.2f}, a = {a:6.3f}   (R_e {r1:.0f}->{r2:.0f}: {v1:.2e} -> {v2:.2e})")
print("\n# production: Dirichlet edge at R_e, ring end rho_c; Pi_k ~ G_k * max_fam rho_R  (dip law extrapolated with p=2 fixed)")
for rho_c in (50.0, 90.0):
    for Re in (100., 300., 1e3, 3e3, 1e4):
        if Re <= rho_c: continue
        s = f"rho_c={rho_c:4.0f} R_e={Re:7.0f} |"
        for k in (0, 1, 2, 4, 16):
            a_d, _ = fits[(k, 'dip')]; rr = a_d*(rho_c/Re)**2
            if (k, 'drag') in fits:
                a, p = fits[(k, 'drag')]; rr = max(rr, a*(rho_c/Re)**p)
            s += f" k{k}: rho {rr:.1e} Pi {G[k]*rr:.1e} |"
        print(s)
print("\n# required R_e/rho_c for Pi_k <= 0.1 (Dirichlet):")
for k in (0, 1, 2, 4, 16):
    a_d, _ = fits[(k, 'dip')]; need = np.sqrt(a_d*G[k]/0.1)
    if (k, 'drag') in fits:
        a, p = fits[(k, 'drag')]; need = max(need, (a*G[k]/0.1)**(1/p))
    print(f"k={k:2d}: R_e/rho_c >= {max(need, 1):.1f}")
