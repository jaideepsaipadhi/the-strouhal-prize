"""s3w_orbit.py -- 127 part 2: wall/edge vorticity traces of the real Re=65 orbit (dnsval/pol_k16.npz, |R|=4.8e-11)
and the harmonic (boundary-vorticity) pressure pi they drive on the gluing ring S1=[rc',rc].  FLOAT.  <1 min.
pi = sum_m (a_m r^|m| + b_m r^-|m|) e^{im th}, Neumann d_r pi = nu d_tau omega at r=1 and r=R (Lemma 119-S);
||grad pi_m||^2_{L2(r1<r<r2)} = 2pi |m| (|a|^2 (r2^2m - r1^2m) + |b|^2 (r1^-2m - r2^-2m))   (cross terms cancel, 119-N)."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'gal'))
import gal_checks as gch
x, meta = gch.load('/root/cyl/dnsval/pol_k16.npz')
size = gch.size_of(meta['size']); be = gch.CoreBackend(size); x = be.validate(x)
c, Om = be.unpack(x); K, M = be.K, be.M; nu = 2/65; b = be.basis; R = b.nodes[-1]
W1 = be.wall_omega(c)                                   # (2K+1, 2M+1): omega at r=1 (total, incl base at k=0)
# omega at r=R (perturbation part only; base far field ~ uniform flow has omega=0 up to the stored base trace)
p0, p1, p2 = (np.einsum('kmj,j->km', c, b.eval(np.array([R]), d)[0]) for d in range(3))
m = np.arange(-M, M+1)
WR = -(p2 + p1/R - m[None]**2*p0/R**2)
print(f"size {size}  R={R:.1f}  Omega={Om:.8f}  K={K} M={M}")
def pi_ring(k, r1, r2, WW1, WWR):
    tot = 0.0; per_m = {}
    for i, mm in enumerate(m):
        mu = abs(mm)
        if mu == 0: continue
        g1 = nu*1j*mm*WW1[i]; gR = nu*1j*mm*WWR[i]/R
        # d_r pi(1) = mu(a - b) = g1 ; d_r pi(R) = mu(a R^{mu-1} - b R^{-mu-1}) = gR ; solve in scaled vars A=a R^mu
        eps = R**(-mu)
        # a = A R^-mu : mu(A eps - b) = g1 ; mu(A - b eps)/R = gR
        Mx = np.array([[mu*eps, -mu], [mu/R, -mu*eps/R]], complex)
        A, bb = np.linalg.solve(Mx, np.array([g1, gR]))
        e = 2*np.pi*mu*(abs(A)**2*((r2/R)**(2*mu) - (r1/R)**(2*mu)) + abs(bb)**2*(r1**(-2.0*mu) - r2**(-2.0*mu)))
        tot += e; per_m[int(mm)] = e
    return np.sqrt(tot), per_m
out = {}
print("\n k | ||om(1)||_L2(S^1) ||om(R)||_L2(r=R) | Hdot1/2(1) | ||grad pi||_L2(S1) at (rc',rc)=(20*e^.., ) for rings: (40,100) (2885,1e4)")
for kk in range(0, K+1):
    w1 = W1[K+kk]; wR = WR[K+kk]
    L2_1 = np.sqrt(2*np.pi*np.sum(abs(w1)**2)); L2_R = np.sqrt(2*np.pi*R*np.sum(abs(wR)**2))
    H12 = np.sqrt(2*np.pi*np.sum(abs(m)*abs(w1)**2))
    rows = []
    for (r1, r2) in [(40., 100.), (100., 300.), (min(2885., 0.3*R), min(1e4, 0.9*R))]:
        if r2 > R: continue
        g, pm = pi_ring(kk, r1, r2, w1, wR); gw, _ = pi_ring(kk, r1, r2, w1, 0*wR)
        rows.append((r1, r2, g, gw))
    out[kk] = dict(L2_1=L2_1, L2_R=L2_R, H12=H12, rings=rows)
    print(f"{kk:2d} | {L2_1:9.3e} {L2_R:9.3e} | {H12:9.3e} | " + "  ".join(f"[{r1:.0f},{r2:.0f}]: {g:.2e} (wall-only {gw:.2e})" for r1, r2, g, gw in rows))
# the proved bound (Lemma 127-P):  ||grad pi_wall||_{S1} <= nu * g(R) * ||omega(1)||_{L2(S^1)} / rc'
for kk in (1, 4, 16):
    for r1 in (40.,):
        gR = 1/(1-R**-2) * np.sqrt(1 + (r1*r1/R**2)**2)
        print(f"  Lemma 127-P check k={kk} rc'={r1:.0f}: bound nu*g*||om||/rc' = {nu*gR*out[kk]['L2_1']/r1:.3e}  vs exact wall-only {[g for a,b_,x_,g in out[kk]['rings'] if a==r1][0]:.3e}")
json.dump({str(k): v for k, v in out.items()}, open('s3w_orbit.json', 'w'), default=float, indent=1)
