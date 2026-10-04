#!/usr/bin/env python3
"""85 -- localized-reaction (Schrodinger/Hardy) constants for the GP-E energy estimate.  Float, INDICATIVE (model fields).
beta(a; g) := sup_{v in H^1_0(D_R)} [ int g|v|^2 - a*nu*||grad v||^2 ] / ||v||^2  = top eigenvalue of g + a nu Lap_D.
Then  int g|v|^2 <= a nu ||grad v||^2 + beta(a) ||v||^2   (exact, for every v in H^1_0), replacing 59's  sup(g) ||v||^2.
Domain monotonicity: D_R subset D_100 and Dirichlet => beta(D_100) >= beta(D_R); we check R = 16 vs 30 (converged if g ~ 0 far).
Model mean-flow gradient field g = |grad U|_op (INDICATIVE; 60 §2 Thwaites calibration):
  wall BL  : tau(phi) exp(-d/l(phi)),  tau = tau_m sin(pi phi/phi_s) (phi<phi_s), reversed -0.25 tau_m lobe behind; l = Ue/|tau| in [.05,.5]
  potential: A_p / r^3 (A_p = 1.6)
  shear layers from separation (both sides), strength dU, width sigma(s) = l_sep + sqrt(2 nu s), length Lb
  oscillation (sup_t of sum_j |grad U_j|): A_o exp(-y^2) on x in [0.5, 20] (only for the 'full' potential)
sym part: shear-type pieces (BL, shear layers) have |sym|_op = g/2; potential and oscillation counted in full.
usage: python3 ke_schrod.py > ke_schrod.log   (~2-4 min)"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, json, time
nu = 2/65

def grid(R=30.0, Nr=130, Nt=192, beta=6.5):
    s = np.linspace(0, 1, Nr+1); d = (R-1)*(np.expm1(beta*s))/np.expm1(beta); r = 1 + d
    th = 2*np.pi*np.arange(Nt)/Nt
    return r, th

def fields(r, th, tau_m=6.6, phi_s=np.deg2rad(117), dU=1.3, l_sep=0.2, Lb=3.0, A_p=1.6, A_o=1.5, Ue_amp=1.6):
    R, T = np.meshgrid(r, th, indexing='ij'); X, Y = R*np.cos(T), R*np.sin(T); d = R-1
    phi = np.pi - np.abs(np.angle(np.exp(1j*T)))           # angle from the FRONT stagnation point (flow from -x)
    tau = np.where(phi < phi_s, tau_m*np.sin(np.pi*phi/phi_s), -0.25*tau_m*np.sin(np.pi*(phi-phi_s)/(np.pi-phi_s)))
    Ue = np.maximum(Ue_amp*np.sin(np.minimum(phi, phi_s)), 0.3)
    l = np.clip(Ue/np.maximum(np.abs(tau), 1e-9), 0.05, 0.5)
    gBL = np.abs(tau)*np.exp(-d/l)
    gP = A_p/R**3
    # shear layers: start at separation point, run downstream (+x) at y = +-ys, slight inward drift
    xs, ys = -np.cos(phi_s)*1.0, np.sin(phi_s)       # separation point (x>0 side since phi_s > 90 deg)
    s = np.maximum(X - xs, 0.0); on = (X > xs) & (s < Lb*1.5)
    taper = np.where(s < Lb, 1.0, np.exp(-((s-Lb)/(0.5*Lb))**2))
    sig = l_sep + np.sqrt(2*nu*s)
    gSL = np.zeros_like(X)
    for sg in (1, -1):
        yc = sg*ys*(1 - 0.15*np.minimum(s, Lb)/Lb)
        gSL += np.where(on, dU/(np.sqrt(np.pi)*sig)*np.exp(-((Y-yc)/sig)**2)*taper, 0.0)
    gO = A_o*np.exp(-Y**2)*np.clip((X-0.5)/1.0, 0, 1)*np.exp(-np.maximum(X-20, 0)/5)
    return dict(BL=gBL, P=gP, SL=gSL, O=gO)

def ops(r, th):
    Nr = len(r)-1; Nt = len(th); dth = th[1]-th[0]
    ri = r[1:-1]; dr = (r[2:]-r[:-2])/2; n = (Nr-1)*Nt
    idx = lambda i, j: (i-1)*Nt + (j % Nt)
    m = np.repeat(ri*dr*dth, Nt)
    rows, cols, vals = [], [], []
    diag = np.zeros(n)
    for i in range(1, Nr):                     # radial faces i+1/2 (neighbour i+1; Dirichlet at i+1 == Nr)
        c = 0.5*(r[i]+r[i+1])*dth/(r[i+1]-r[i]); J = np.arange(Nt); a = idx(i, J)
        diag[a] += c
        if i+1 < Nr: b = idx(i+1, J); diag[b] += c; rows += [a, b]; cols += [b, a]; vals += [-c*np.ones(Nt)]*2
    for i in range(1, Nr):                     # face i-1/2 to the wall node 0 (Dirichlet)
        if i == 1: c = 0.5*(r[0]+r[1])*dth/(r[1]-r[0]); diag[idx(1, np.arange(Nt))] += c
    for i in range(1, Nr):                     # angular faces
        c = dr[i-1]/(r[i]*dth); J = np.arange(Nt); a = idx(i, J); b = idx(i, J+1)
        diag[a] += c; diag[b] += c; rows += [a, b]; cols += [b, a]; vals += [-c*np.ones(Nt)]*2
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)) + sp.diags(diag)
    return K, m

def beta(g, K, m, a):
    gi = g[1:-1].ravel()
    si = 1/np.sqrt(m)
    A = sp.diags(gi) - a*nu*(sp.diags(si) @ K @ sp.diags(si))
    if a == 0: return gi.max()
    v0 = np.sqrt(m)*(gi+1e-3)
    w = sla.eigsh(A.tocsc(), k=1, sigma=gi.max()*1.001+1e-3, which='LM', v0=v0, tol=1e-8)[0]
    return float(w.max())

if __name__ == '__main__':
    t0 = time.time(); out = {}
    AS = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5]
    cases = {'base (tau_m 6.6, dU 1.3, A_o 1.5)': {}, 'pess (tau_m 8, dU 1.6, l_sep .15, A_o 3)': dict(tau_m=8.0, dU=1.6, l_sep=0.15, A_o=3.0),
             'wallonly-steep (tau_m 11.22)': dict(tau_m=11.22)}
    for R in (16.0, 30.0):
        r, th = grid(R=R); K, m = ops(r, th)
        for name, kw in cases.items():
            if R == 16.0 and not name.startswith('base'): continue
            F = fields(r, th, **kw)
            gm = F['BL'] + F['P'] + F['SL']                       # |grad Ubar|
            gfull = gm + F['O']                                    # sup_t |grad U|  (Im reaction; level-2 z-x term uses g^2)
            gs = 0.5*(F['BL'] + F['SL']) + F['P'] + F['O']         # |sym grad U|    (Re reaction)
            res = {}
            for lab, g in (('g', gfull), ('gs', gs), ('g2', gfull**2), ('gbar', gm), ('gbar_s', 0.5*(F['BL']+F['SL'])+F['P'])):
                res[lab] = [beta(g, K, m, a) for a in AS]
            res['sup'] = {k: float(v.max()) for k, v in F.items()}
            out[f'R={R:g} {name}'] = res
            print(f"R={R:g}  {name}:  sup parts " + " ".join(f"{k}={v:.2f}" for k, v in res['sup'].items()), flush=True)
            for lab in ('g', 'gs', 'g2', 'gbar', 'gbar_s'):
                print(f"   beta_{lab:6s}(a) a=" + " ".join(f"{a:.2f}:{b:7.3f}" for a, b in zip(AS, res[lab])), flush=True)
    json.dump(dict(alphas=AS, res=out), open(__file__.replace('.py', '.json'), 'w'), indent=1)
    print(f"done {time.time()-t0:.0f}s")
