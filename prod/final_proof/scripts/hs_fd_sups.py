"""120 (INDICATIVE): harmonic sups C~=sum_{j!=0} sup|U_j|, G~=sum_{j!=0} sup|grad U_j|_op from the FD Re=50 orbit
orbit_Re50_64x48_R100_K3.npy (layout [psi_0,om_0,...,psi_3,om_3,D,Om,Re], 64x48, xi=log r in [0,log100], th=ph-a sin ph, a=.75),
then Landau-scaled to Re=65: U_j ~ A^j, A ~ sqrt(Re-Re_c), Re_c=46.7. Float grid sups, NOT rigorous. Then K_E via ke2_KE.KE.
Sum over j!=0 counts +j and -j (U_{-j}=conj U_j) => factor 2.   usage: python3 hs_fd_sups.py"""
import numpy as np, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
X = np.load(os.path.join(HERE, '../../orbit_Re50_64x48_R100_K3.npy'))
Nr, Nt, K, Rn, a = 64, 48, 3, 100.0, 0.75; n = Nr*Nt; D, Om, Re = X[-3:].real
xi = np.linspace(0, np.log(Rn), Nr); r = np.exp(xi)[:, None]; ph = 2*np.pi*np.arange(Nt)/Nt
gp = (1 - a*np.cos(ph))[None, :]; h = xi[1]-xi[0]; dp = ph[1]-ph[0]
dxi = lambda f: np.gradient(f, h, axis=0, edge_order=2)
dth = lambda f: (np.roll(f, -1, 1) - np.roll(f, 1, 1))/(2*dp)/gp
print('D Om Re', D, Om, Re)
sU, sG = {}, {}
for j in range(1, K+1):
    P = X[2*n*j:2*n*j+n].reshape(Nr, Nt)
    ur = dth(P)/r; ut = -dxi(P)/r
    U = np.sqrt(abs(ur)**2 + abs(ut)**2)                       # Hermitian |U_j|
    A = np.array([[dxi(ur)/r, dth(ur)/r - ut/r], [dxi(ut)/r, dth(ut)/r + ur/r]])  # complex 2x2 per point
    Am = np.moveaxis(A, (0, 1), (-2, -1))[1:]                     # drop wall row (one-sided FD)
    op = np.linalg.svd(Am, compute_uv=False)[..., 0]
    op0 = np.linalg.svd(np.moveaxis(A, (0, 1), (-2, -1))[:1], compute_uv=False)[..., 0]
    sU[j], sG[j] = U.max(), max(op.max(), op0.max())
    print('j=%d sup|U_j|=%.4e (at r=%.2f) sup|gradU_j|op=%.4e (wall row %.3e)' % (j, sU[j], r[np.unravel_index(U.argmax(), U.shape)[0], 0], sG[j], op0.max()))
Ct50 = 2*sum(sU.values()); Gt50 = 2*sum(sG.values())
Rec = 46.7; s = np.sqrt((65-Rec)/(Re-Rec))
Ct65 = 2*sum(sU[j]*s**j for j in sU); Gt65 = 2*sum(sG[j]*s**j for j in sG)
Ct65L = 2*sU[1]*s*(1+sum(sU[j]/sU[1]*s**(j-1) for j in (2,3)));  # same, explicit
print('Re=50 : C~=%.3f G~=%.3f' % (Ct50, Gt50))
print('Landau factor s=sqrt(18.3/%.1f)=%.3f  -> Re=65 (U_j~s^j): C~=%.3f G~=%.3f' % (Re-Rec, s, Ct65, Gt65))
for Rc in (45.5, 47.5):
    ss = np.sqrt((65-Rc)/(Re-Rc)); print('  Re_c=%.1f: s=%.3f C~=%.3f G~=%.3f' % (Rc, ss, 2*sum(sU[j]*ss**j for j in sU), 2*sum(sG[j]*ss**j for j in sG)))
os.chdir(HERE); sys.argv = ['x']
import importlib.util
src = open(os.path.join(HERE, 'ke2_KE.py')).read().split('for Om in (0.438')[0]
g = {'__file__': os.path.join(HERE, 'ke2_KE.py')}; exec(src, g)
R = np.array([g['l3l'](0.438, k) for k in g['ks']])
for lab, Ct, Gt in (('Re50 raw', Ct50, Gt50), ('Re65 Landau', Ct65, Gt65), ('Re65 Landau, j=1 only', 2*sU[1]*s, 2*sG[1]*s)):
    print('%-22s C~=%.3f G~=%.3f  K_E(1/2)=%s K_E(3/4)=%s  l2((1+|k|)) w: K_E(1/2)=%s' % (lab, Ct, Gt, g['KE'](R, Ct, Gt, .5), g['KE'](R, Ct, Gt, .75), g['KE'](R, 2*Ct, 2*Gt, .5)))
