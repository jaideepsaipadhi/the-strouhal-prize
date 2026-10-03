## P2 — oscillatory quadrature (gal_oscquad.py, RadialBasis.quad)
- `gal_oscquad.nodes(e, a, b, p, kmax_eff, D=None, nmin=0)` -> (xi, w) on [-1,1]. omega = 1.5*kmax_eff*(b-a), D = 2p+6 default.
  n = smallest n >= (D+2)//2 with B(n,D,omega) <= TOL = 2^-56; max with nmin. Records `_REC[e] = (n, D, omega)`.
  Nodes/weights: Newton-refined in 40-digit mpmath, cached per n (`gl(n)`); numpy leggauss weights were ~1e-14 rel off.
- `qerr_bound(e)` (or `qerr_bound(n=, D=, w=)`): rigorous bound, |int_{-1}^1 P_D e^{i w xi} - GL_n| <= qerr_bound * ||P_D||_inf[-1,1],
  B = (64/15) rho^{D-2n} e^{w(rho-1/rho)/2}/(rho^2-1) (Trefethen Thm 4.5 + Bernstein), rho dyadic near-optimal, evaluated in
  arb (python-flint) upper(). r-integral: multiply by h_e/2. For |omega| <= w (any harmonic sum up to the cubic term).
  Caveat for P10: valid for float-rounded nodes only up to roundoff of the GL weights/nodes (~ulp); dd use should rebuild rule in dd.
- `RadialBasis.quad(npts)`: elements in `self.enr_elems` (P1 attr) with `self.enrich = (r_e, kap_dict, minw)` (dict) use
  `nodes(e, a, b, p_e, max|kap|, D=max(2p_e+6, 2n-1), nmin=n)`; all other elements / enrichment off: bit-identical to before.
  v89 tuple-list form keeps the legacy `qextra` path.
