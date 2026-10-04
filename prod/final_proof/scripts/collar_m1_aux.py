# 41: auxiliary constants for the M^1 collar (FLOAT, INDICATIVE): whole-plane masses, e_sup mass,
# circle-comparison distortion D_j and far tail T_2 for the direction-resolved Oseen kernel.
import numpy as np, sys
sys.argv += [] ; from collar_m1_EH import velS, envelopes, Wb
fn = sys.argv[1]; d = np.load(fn); rg, th, NU = d['rg'], d['th'], d['NU']
k = float(fn.split('_k')[1].split('_')[0]); Om = float(fn.split('_Om')[1].split('_')[0])
D = envelopes(rg, NU)
# far field r in [60, 200]: rho * S (rho from [30,60], as in collar_m1_EH)
rS = np.geomspace(rg[-1], 200, 300); VS = velS(k, Om, rS); VSr = velS(k, Om, rg)
m = rg >= rg[-1]*0.5
rho = [float((NU[j][m].max(1)/VSr[j][m]).max()) for j in range(3)]
dth = np.pi/(len(th)-1); wth = np.full(len(th), dth); wth[[0, -1]] = dth/2   # [0,pi], doubled below
def mass(A, Vs_far, rmin=0.0, rmax=200.0, rh=1.0):
    ang = 2*(A*wth[None, :]).sum(1)                     # int over the circle of radius r (per unit r, /r)
    lr = np.log(rg); msk = (rg >= rmin)
    inner = np.trapezoid((ang*rg*Wb(rg)*rg)[msk], lr[msk])          # dA = r dr dth, dr = r dlnr
    far = np.trapezoid(2*np.pi*rh*Vs_far*rS*Wb(rS)*rS, np.log(rS)) if rmax > rg[-1] else 0
    return inner + far
print(f"k={k:g} Om={Om}: far ratio O/S on [30,60] (j=0,1,2) = {np.round(rho,4)}")
print(f"  whole-plane |k||grad G|_F W_b mass, r<=60:  O {mass(NU[1], 0, rmax=60):.1f}   S {mass(np.repeat(VSr[1][:,None],len(th),1), 0, rmax=60):.1f}")
print(f"  e_sup mass int |k||G|_F W_b, r<=200:        O {mass(NU[0], VS[0], rh=rho[0]):.1f}   S {mass(np.repeat(VSr[0][:,None],len(th),1), VS[0]):.1f}")
mu1 = D[1].max(1)
T2 = mass(D[1] + mu1[:, None], VS[1], rmin=2.0, rh=2*rho[1])
T2S = 2*mass(np.repeat(VSr[1][:,None],len(th),1), VS[1], rmin=2.0)
print(f"  T_2 (dir envelope + direction-free for the reflected term, 2<|z|<200): O {T2:.1f}   S {T2S:.1f} (31: 133.8)")
DDs = {}
for j in (1, 2):
    dd = rg[(rg <= 2)]; sh = dd*np.sqrt(1 - dd/99 - 1e-4)
    Dj = max(float(np.max(np.exp(np.interp(np.log(sh), np.log(rg), np.log(D[j][:, i])))/D[j][:len(dd), i])) for i in range(len(th)))
    muj = D[j].max(1); Djf = float(np.max(np.exp(np.interp(np.log(sh), np.log(rg), np.log(muj)))/muj[:len(dd)]))
    print(f"  D_{j}: directional {Dj:.4f}, direction-free {Djf:.4f}")
    DDs[j] = (Dj, Djf)
    if j == 2:
        # REFEREE CORRECTION 2026-09-28 (41 N1): print both forms; 41 adopts the D_2 direction-free form (1.078)
        f3 = 1.0102*1.0204*1.0051
        print(f"  C_cmp (adopted, 02 v12) = D_2(dir-free) * {f3:.4f} = {Djf*f3:.4f}")
        print(f"  C_cmp (conservative, 41 text) = max(D_1 dir, D_2 dir-free) * {f3:.4f} = {max(DDs[1][0], Djf)*f3:.4f}")
