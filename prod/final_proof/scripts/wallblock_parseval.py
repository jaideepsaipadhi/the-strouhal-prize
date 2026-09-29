# 39 §3: the d-half wall block by the MODE-KERNEL / PARSEVAL route (sup data only; no Hölder datum, no Bernstein).
#   sum_{n!=0} |a_n| <= int Phi(r) ||F(r,.)||_{L^2(dtheta/2pi)} dr,   Phi(r)^2 = sum_{n!=0} |A^r_n(r)|^2 + |A^th_n(r)|^2
#   flux slot:  ||F(r,.)||_2 <= S * ||W^{-2}(r,.)||_2 ,  ||W^{-2}||_2^2 = (1+r)^{-1} (1+2r)^{-3/2}   (exact theta-average)
#   m slot:     ||F(r,.)||_2 <= S_m * ||W^{-1}(r,.)||_2 , ||W^{-1}||_2^2 = (1+r)^{-1} (1+2r)^{-1/2}
# d-half block = pref * nu s * [ int Phi L dr + n0 ],  pref = sqrt6/sqrt(nu Omega)   (30 §1, §7.1)
# FLOAT, exact special functions (INDICATIVE); the n > N tails use PROVED majorants (wallblock_kernels.tail_sq).
# Usage: python3 wallblock_parseval.py [Omega]      (~2-4 min)
import sys, math, time
import numpy as np
from wallblock_kernels import kernels, tail_sq, nu
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
pref = math.sqrt(6.0)/math.sqrt(nu*OM)
def s_of(k): return math.sqrt(abs(k)*OM/nu)

def trap_w(x):
    w = np.zeros_like(x); d = np.diff(x); w[:-1] += d/2; w[1:] += d/2; return w

# radial grids
y_out = np.concatenate([np.geomspace(1e-10, 1e-3, 500), np.geomspace(1e-3, 101.0, 2600)[1:]])
r_out = 1.0 + y_out
t_in = np.geomspace(1e-10, 0.5, 700)           # 1 - r
r_in = (1.0 - t_in)[::-1]
w_out = trap_w(r_out); w_in = trap_w(r_in)
# the first/last cells [1-1e-10, 1+1e-10] are dropped: Phi ~ y^{-1/2}, so the dropped mass is < 1e-4 relative

def L_flux(r):
    L = np.sqrt(1.0/((1 + r)*(1 + 2*r)**1.5))
    return np.where(r < 1, np.clip(2*r - 1, 0, 1)*L, np.where(r > 100, 1.05*L, L))
def L_m(r):
    L1 = math.sqrt(1.0/(2*3**0.5))
    L = np.sqrt(1.0/((1 + r)*np.sqrt(1 + 2*r)))
    zm = np.clip((r - 0.8)/0.2, 0, 1)
    return np.where(r < 1, zm*(3/r**2 + 4/r**3)*L1, np.where(r > 100, 1.05*L, L))

def phi_parts(s, N_out=800):
    N_in = max(N_out, int(math.ceil(0.62*s*s)) + 10)
    ko = kernels(s, r_out, N_out)
    ki = kernels(s, r_in, N_in)
    res = {}
    for tag, kk, r, N in [('out', ko, r_out, N_out), ('in', ki, r_in, N_in)]:
        T2 = np.abs(kk['Ar_T'])**2 + np.abs(kk['Ath_T'])**2
        D2 = np.abs(kk['Ar_D'])**2 + np.abs(kk['Ath_D'])**2
        C2 = np.abs(kk['Ar_T'] + kk['Ar_D'])**2 + np.abs(kk['Ath_T'] + kk['Ath_D'])**2
        X2 = (np.abs(kk['Ar_T']) + np.abs(kk['Ar_D']))**2 + (np.abs(kk['Ath_T']) + np.abs(kk['Ath_D']))**2
        tl = tail_sq(s, r, N)
        res[tag] = dict(r=r, comb=np.sqrt(2*(C2.sum(0) + tl)), tri=np.sqrt(2*(X2.sum(0) + tl)),
                        trace=np.sqrt(2*T2.sum(0)), dirich=np.sqrt(2*D2.sum(0)),
                        n1=np.sqrt(2*C2[0]), n1tri=np.sqrt(2*X2[0]), rest=np.sqrt(2*(C2[1:].sum(0) + tl)),
                        tailfrac=np.sqrt(tl/(C2.sum(0) + tl)))
    return res

if __name__ == "__main__":
    print("Omega = %.2f   pref = sqrt6/sqrt(nu Omega) = %.3f" % (OM, pref))
    print("d-half wall block, Parseval route. All numbers are d-half coefficients (multiply S, resp. S_m); NO H term.")
    for k in [26, 100, 287, 1000]:
        t0 = time.time(); s = s_of(k)
        P = phi_parts(s)
        out = {}
        for key in ['comb', 'tri', 'trace', 'dirich', 'n1', 'n1tri', 'rest']:
            for slot, Lf in [('G', L_flux), ('m', L_m)]:
                v = sum(np.sum(P[t][key]*Lf(P[t]['r'])*(w_out if t == 'out' else w_in)) for t in ['out', 'in'])
                out[(key, slot)] = pref*nu*s*v
        n0G = pref*(s + 2)/s
        n0m = pref*2*(7/math.sqrt(2))*(s + 2)/s
        print("\nk = %d (s = %.2f), %.0f s.   max tail fraction of Phi (r>1): %.2e" % (k, s, time.time() - t0, P['out']['tailfrac'].max()))
        for slot, n0 in [('G', n0G), ('m', n0m)]:
            print("  %s slot: combined %.0f (+n=0 %.0f) = %.0f  | triangle %.0f (+n0) = %.0f  | pieces: trace-only %.0f, Dirichlet-only %.0f, n=+-1 %.0f (tri %.0f), |n|>=2 %.0f" %
                  (slot, out[('comb', slot)], n0, out[('comb', slot)] + n0, out[('tri', slot)], out[('tri', slot)] + n0,
                   out[('trace', slot)], out[('dirich', slot)], out[('n1', slot)], out[('n1tri', slot)], out[('rest', slot)]))
        # y-range breakdown (combined, flux slot)
        ro = P['out']['r']; ph = P['out']['comb']*L_flux(ro)*w_out
        br = [pref*nu*s*np.sum(P['in']['comb']*L_flux(P['in']['r'])*w_in)]
        for a, b in [(0, 1/s), (1/s, 1), (1, 10), (10, 101)]:
            m = (ro - 1 >= a) & (ro - 1 < b); br.append(pref*nu*s*ph[m].sum())
        print("  G slot by region: r<1 %.0f | y<l %.0f | l<y<1 %.0f | 1<y<10 %.0f | y>10 %.0f" % tuple(br))
        ph1 = P['out']['n1']*L_flux(ro)*w_out
        print("  n=+-1 only by region: y<1 %.0f | y>1 %.0f" % (pref*nu*s*ph1[ro - 1 < 1].sum(), pref*nu*s*ph1[ro - 1 >= 1].sum()))
