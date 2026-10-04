# 132: k >= 32 rows of K in the 12/83 weighted sup norm via the 122-N structure, with REAL coefficient sups (ek1_field).
#   Row_B0(k)  <= C(k) sup|ubar2| + C0(k) (sup|d2 ubar2| + sup|grad ubar|_F)     [B0 u = d2(ubar2 u) - (d2 ubar2)u + u.grad ubar]
#   Row_j(k)   <= 2 C(k) sup|w_j|  per sign (flux form, 122-N), both signs -> x2, Wiener factor (1+k)/(1+k-j) ~ 1
#   C(k) = int |grad E_lam| W  (122 hke_kernel.log, U=1 Oseen, Om=0.4363 -> conservative for Om=0.4414; log-interp in k)
#   C0(k) = 2 * int |G_lam| W (scalar kernel, factor 2 = IND allowance for the Leray part), polar quadrature here.
# The ref-B kernel has ubar1 in (0.8,1) instead of 1: at high k the kernel is local (scale 1/|q|) and ubar1 enters only via
# the drift a -> ubar1/(2nu); C(k) is insensitive (checked against the discrete box at k=64: ek1_box64 below).  float, IND.
import sys, json, numpy as np
from scipy.special import kv
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import ek1_field as ef
nu, Om = ef.nu, ef.Om; a = 1/(2*nu)
Ck = {16: 21.284, 32: 9.672, 64: 5.420, 128: 3.389, 290: 2.085, 600: 1.396, 1200: 0.965, 2500: 0.659}
def C_of(k):
    ks = np.array(sorted(Ck)); v = np.array([Ck[q] for q in ks]); return float(np.exp(np.interp(np.log(k), np.log(ks), np.log(v))))
def C0_of(k, n_r=4000, n_t=720):
    lam = 1j*k*Om; q = np.sqrt(a*a+lam/nu); kap = q.real-a
    rmax = 60/kap; r = np.geomspace(1e-6, rmax, n_r); t = np.linspace(-np.pi, np.pi, n_t, endpoint=False)
    R, T = np.meshgrid(r, t, indexing='ij'); z1 = R*np.cos(T)
    G = np.abs(np.exp(a*z1 - q*R)*kv(0, q*R)*np.exp(q*R))/(2*np.pi*nu)  # K0 scaled to avoid underflow
    Wz = np.sqrt((1+R)*(1+R-z1))
    f = (G*Wz*R).sum(1)*(2*np.pi/n_t)
    return 2*float(np.trapezoid(f, r))
def sups(R1, xmax=None):
    xmax = xmax or R1+400
    xx, yy = np.meshgrid(np.r_[np.linspace(R1, R1+20, 41), np.linspace(R1+20, xmax, 60)[1:]], np.linspace(-10, 10, 161), indexing='ij')
    out = {}
    u, g = ef.field_grad(0, xx, yy)
    out['ubar2'] = float(np.abs(u[1].real).max()); out['d2ubar2'] = float(np.abs(g[1][1].real).max())
    out['grad_ubar'] = float(np.sqrt(sum(np.abs(g[i][l].real)**2 for i in range(2) for l in range(2))).max())
    out['1-ubar1'] = float(np.abs(1-u[0].real).max())
    for j in (1, 2, 3, 4):
        w, gw = ef.field_grad(j, xx, yy); out['w%d' % j] = float(np.sqrt(np.abs(w[0])**2+np.abs(w[1])**2).max())
    return out
if __name__ == '__main__':
    ks = [16, 32, 64, 128, 256, 512, 1024]
    res = {}
    for R1 in (50.0, 100.0):
        s = sups(R1); print('R1', R1, 'real sups on x>=R1:', {k_: round(v, 5) for k_, v in s.items()}, flush=True)
        rows = []
        for k in ks:
            C = C_of(k); C0 = C0_of(k)
            b0 = C*s['ubar2'] + C0*(s['d2ubar2']+s['grad_ubar'])
            cj = {j: 2*2*C*s['w%d' % j] for j in (1, 2, 3, 4)}   # both signs
            tot = b0 + sum(cj.values())
            rows.append(dict(k=k, C=C, C0=C0, B0=b0, **{'cpl%d' % j: cj[j] for j in cj}, total=tot))
            print('  k=%5d C=%.3f C0=%.4f  Row_B0<=%.2e  cpl(j=1..4, both signs)=%s  total=%.3f' %
                  (k, C, C0, b0, [round(cj[j], 4) for j in (1, 2, 3, 4)], tot), flush=True)
        res[R1] = dict(sups=s, rows=rows)
    json.dump(res, open(__file__.replace('.py', '.json'), 'w'), indent=1)
