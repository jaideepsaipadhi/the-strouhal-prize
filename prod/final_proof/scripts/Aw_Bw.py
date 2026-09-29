"""Aw_Bw.py -- the wall-class numbers A_w (core inverse on the tail-layer flux class) and B_w (layer part of the
core wall field), energy route, 63_NORM_A.md §3-§4 (definitions) / 30_WALL_WIENER.md §6.2 (origin).

MODES
  consts [K_GP=287] [K_xbar=25] [Om=0.42]      band, s, b, mu_p, Z_ct coefficient, crude B_w^J      (runs now, float)
  crude  --kappa-band X [--lam-tc 0] [--thetaT 1] [--q2 0.3] [--tau 11.22] [--Me 390] [--Gamma-t 1] [--q 0.344]
                                                crude A_w, B_w and the Z_tc / Z_ct coefficients       (runs now, float)
  band   ORBIT.npy [spec args]                  assemble + save the band blocks M_k, k in K_GP-K_xbar..K_GP-1   (hook)
  aw     ORBIT.npy [--cols a:b] [--workers P] [--out part.json]   sharp A_w^S by the dual computation (§4.1)    (hook)
  bw     ORBIT.npy [--out part.json]            B_w^(Y) wall-trace constant (§4.2)                               (hook)
  combine part*.json                            max over parts (as certinv combine)

RIGOUR.  consts/crude are float (INDICATIVE). The mu_p integrals are closed-form incomplete-gamma sums and can be
arb-evaluated verbatim (replace math by flint.arb). aw/bw inherit certinv's rigour (38 §1): float solves, residual-
certified rows, inflation 1/(1-delta_k); the 1-D y-quadratures must be closed with a remainder bound (TODO marked).
"""
import sys, math, json, argparse

NU = 2.0/65.0
C_STAR = 4.357          # sup c(s,s') of 30 §3 (INDICATIVE, arb-certifiable)
C_R_STAR = 10.14        # sup c_r*s' of 30 §3


def s_of(k, Om): return math.sqrt(abs(k)*Om/NU)
def b_of(k, Om): return math.sqrt(2.0)/3.0*s_of(k, Om)     # b' = (sqrt2/3) s (21 §3.4, 30 W5)


def mu_p(p, b, ymax=99.0):
    """mu_p = (2 pi int_0^ymax y^{2p} e^{-2by} (1+y) dy)^{1/2}; the integral to infinity is an upper bound (used)."""
    a = 2.0*b
    I = math.factorial(2*p)/a**(2*p+1) + math.factorial(2*p+1)/a**(2*p+2)
    return math.sqrt(2*math.pi*I)


def consts(K_GP=287, K_xbar=25, Om=0.42, tau=11.22, Me=390):
    kb = K_GP - K_xbar
    s, b = s_of(K_GP, Om), b_of(K_GP, Om)
    mus = [mu_p(p, b) for p in (1, 2, 3)]
    zct_coef = C_STAR*tau/(kb*Om)
    bwJ = math.sqrt(2*Me + 1)/math.sqrt(2.0)
    out = dict(K_GP=K_GP, K_xbar=K_xbar, Om=Om, band=[kb, K_GP-1], s_KGP=s, ell=1/s, b=b,
               mu=mus, mu_ratio=[m/mus[0] for m in mus], src_factor=1/(kb*Om),
               Zct_coef_per_Bw=zct_coef, Bw_needed_for_Zct_0p2=0.2/zct_coef, Bw_J_crude=bwJ,
               Zct_crude=zct_coef*bwJ)
    return out


def crude(kappa_band, lam_tc=0.0, thetaT=1.0, q2=0.3, K_GP=287, K_xbar=25, Om=0.42, tau=11.22, Me=390,
          Gamma_t=1.0, q=0.344):
    c = consts(K_GP, K_xbar, Om, tau, Me)
    tpart = thetaT*(1 + lam_tc)/(NU*(1 - q2))
    Aw = c['mu'][0]*max(kappa_band, tpart)
    Ztc = Aw*tau*K_GP**-0.5/(1 - q)*Gamma_t          # 63 §3.2 (leading tau term only)
    c.update(Aw_crude=Aw, Aw_S=c['mu'][0]*kappa_band, Aw_T=c['mu'][0]*tpart, Ztc_crude=Ztc)
    return c


# ----------------------------------------------------------------------------------------------- hooks (need orbit)
def band_blocks(orbit, spec_args, K_GP, K_xbar):
    """CONTRACT. Return {k: (M_k sparse real, Lrad_k, w_k, meta)} for k in [K_GP-K_xbar, K_GP) (k>0; -k by conj.),
    M_k = realified Galerkin block (Q L_k J) of the SE core about x_bar INCLUDING the x_bar harmonic coupling that the
    adopted A_c keeps (block-diagonal part here; a DEF coarse correction is passed separately as meta['coarse']).
    Rows must be WEAK (test functions -Delta v_i; 63 R6), not strong collocation. Source: spec_core_se.SpecSE +
    PcHarmSE machinery, with the true (not time-mean) harmonic block. Lrad_k: entrywise enclosure (arb assembly)."""
    raise NotImplementedError("band_blocks: needs the rdeal SE orbit and the weak-row assembly (63 §4.1 step 1)")


def test_functions_on_wall(meta, k, ygrid, nmax):
    """CONTRACT. Return T[i, n, j] = physical-theta Fourier mode n of (-Delta v_i)^perp evaluated at y = ygrid[j]
    (r = 1 + y), for every core test function i of harmonic k; account for the street-phase modulation e^{ikS} (35)
    and the phi -> theta map (30 §5.3). Shape (n_dofs, 2*nmax+1, len(ygrid)), complex."""
    raise NotImplementedError


def slot_rows(meta, k):
    """CONTRACT. Return list of (name, R, wt): R = sparse matrix mapping core coefficients to nodal slot values
    (u for e, omega for d1/2, grad omega for b), wt = the slot weight at those nodes (W, varpi, |k| factors, sigma_b),
    and the Lebesgue inflation factor for between-node values (63 §4.1 step 5)."""
    raise NotImplementedError


def certinv_rows(Mk, rows, fac='cond', **kw):
    """Z = rows @ M_k^{-1} computed by transposed solves M_k^T z = rows^T (reuse certinv.make_factor);
    returns (Z, delta_k) with delta_k from certinv.certify on the same factor."""
    sys.path.insert(0, __file__.rsplit('/', 1)[0])
    import certinv
    raise NotImplementedError("wire certinv.make_factor + certify(cols=...) here")


def aw_sharp(orbit, spec_args, K_GP, K_xbar, Om, ymax_mult=40.0, nq=400, nmax=None):
    """63 §4.1: A_w^S = max_k max_slot max_x max_n sum_p (mu_1/mu_p) int |kappa_{x,n}(y)| y^p e^{-by}(1+y) dy."""
    import numpy as np
    blocks = band_blocks(orbit, spec_args, K_GP, K_xbar)
    b = b_of(K_GP, Om); mus = [mu_p(p, b) for p in (1, 2, 3)]
    y, wq = np.polynomial.legendre.leggauss(nq); y = (y + 1)*ymax_mult/(2*b); wq = wq*ymax_mult/(2*b)
    # TODO(rigour): quadrature remainder bound, and tail y > ymax: e^{-b ymax} = e^{-40}
    best = 0.0
    for k, (Mk, Lrad, w, meta) in blocks.items():
        T = test_functions_on_wall(meta, k, y, nmax or meta['M_e'])
        for name, R, wt, leb in slot_rows(meta, k):
            Z, dk = certinv_rows(Mk, R)                          # rows of A_c for this slot
            kap = np.einsum('xi,inj->xnj', Z, T)                  # adjoint kernel kappa_{x,n}(y)
            env = sum((mus[0]/mus[p-1])*y**p*np.exp(-b*y)*(1 + y) for p in (1, 2, 3))
            val = (np.abs(kap)*env[None, None, :]*wq[None, None, :]).sum(2).max(1)*wt
            best = max(best, float(val.max())*leb/(1 - dk))
        if 'coarse' in meta:
            raise NotImplementedError("add weighted column sums of the coarse correction (63 §1.3)")
    return best


def bw_sharp(orbit, spec_args, K_GP, K_xbar, Om):
    """63 §4.2: B_w^(Y) = max_k |k|^{1/2} sum_n ||row_n M_k^{-1}||_{Y-dual}, row_n = wall-trace Fourier functional."""
    raise NotImplementedError("wall-trace rows: omega at xi = 0 (E2 = 1), physical-theta Fourier; then certinv_rows")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode'); ap.add_argument('rest', nargs='*')
    ap.add_argument('--kappa-band', type=float); ap.add_argument('--lam-tc', type=float, default=0.0)
    ap.add_argument('--thetaT', type=float, default=1.0); ap.add_argument('--q2', type=float, default=0.3)
    ap.add_argument('--tau', type=float, default=11.22); ap.add_argument('--Me', type=int, default=390)
    ap.add_argument('--Gamma-t', type=float, default=1.0); ap.add_argument('--q', type=float, default=0.344)
    ap.add_argument('--K-GP', type=int, default=287); ap.add_argument('--K-xbar', type=int, default=25)
    ap.add_argument('--Om', type=float, default=0.42); ap.add_argument('--out')
    a = ap.parse_args()
    if a.mode == 'consts':
        r = [float(v) for v in a.rest]
        K, Kx, Om = (int(r[0]) if r else a.K_GP), (int(r[1]) if len(r) > 1 else a.K_xbar), (r[2] if len(r) > 2 else a.Om)
        res = consts(K, Kx, Om, a.tau, a.Me)
    elif a.mode == 'crude':
        res = crude(a.kappa_band, a.lam_tc, a.thetaT, a.q2, a.K_GP, a.K_xbar, a.Om, a.tau, a.Me, a.Gamma_t, a.q)
    elif a.mode == 'aw':
        res = dict(Aw_S=aw_sharp(a.rest[0], a.rest[1:], a.K_GP, a.K_xbar, a.Om))
    elif a.mode == 'bw':
        res = dict(Bw_Y=bw_sharp(a.rest[0], a.rest[1:], a.K_GP, a.K_xbar, a.Om))
    elif a.mode == 'band':
        band_blocks(a.rest[0], a.rest[1:], a.K_GP, a.K_xbar); res = {}
    elif a.mode == 'combine':
        parts = [json.load(open(f)) for f in a.rest]
        res = {key: max(p[key] for p in parts if key in p) for key in set().union(*parts)}
    else:
        ap.error(a.mode)
    s = json.dumps(res, indent=1); print(s)
    if a.out: open(a.out, 'w').write(s)


if __name__ == '__main__':
    main()
