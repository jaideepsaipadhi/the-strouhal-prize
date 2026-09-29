"""B7b gamma_Sigma: symbolic derivation of the IBP operator g = h*A x with
a_e(x,t) = int_{-1}^{1} g t dxi for all t in H0^3(e)  (t,t',t'' = 0 at xi=+-1).
xi on e=[c-h,c+h], r=c+h xi, s=1/r, ' = d/dxi, d/dxi F(s) = -h s^2 F_s.
  a_e(x,y) = h int [ D(Lx) D(Ly) r + m^2 Lx Ly s ] dxi,  L = d_r^2 + d_r/r - m^2/r^2.
  D(Lx) = h^-3 x''' + h^-2 s x'' - h^-1 (1+m^2) s^2 x' + 2 m^2 s^3 x,  Lx = h^-2 x'' + h^-1 s x' - m^2 s^2 x.
g = sum_{ij} (-1)^j d^j/dxi^j (alpha_ij x^(i)),  alpha_ij = h( d_i d_j / s + m^2 l_i l_j s ).
Output gsig_gcoef.json: {k: {pow_s: expr(h,m2)}} with g = sum_k sum_p coef * s^p * x^(k)."""
import sympy as sp, json
H, m2, S = sp.symbols('h m2 s', positive=True)
d = [2*m2*S**3, -(1+m2)*S**2/H, S/H**2, 1/H**3]
l = [-m2*S**2, S/H, 1/H**2, 0]
dxi = lambda F: sp.expand(-H*S**2*sp.diff(F, S))
g = {}
for i in range(4):
    for j in range(4):
        alpha = sp.expand(H*(d[i]*d[j]/S + m2*l[i]*l[j]*S))
        if alpha == 0: continue
        terms = {i: alpha}
        for _ in range(j):
            new = {}
            for k, cf in terms.items():
                new[k] = new.get(k, 0) + dxi(cf); new[k+1] = new.get(k+1, 0) + cf
            terms = new
        for k, cf in terms.items():
            g[k] = sp.expand(g.get(k, 0) + (-1)**j*cf)
res = {}
for k in sorted(g):
    e = sp.expand(g[k]); out = {}
    for t in sp.Add.make_args(e):
        pw = int(t.as_independent(S)[1].as_base_exp()[1]) if t.has(S) else 0
        out[pw] = sp.expand(out.get(pw, 0) + t/S**pw)
    res[str(k)] = {str(p): str(sp.factor(v)) for p, v in sorted(out.items()) if v != 0}
    print(k, res[str(k)])
# sanity: leading term must be -h^-5 * r * x^(6)  (i.e. coef of s^-1 x^(6) = -h^-5)
json.dump(res, open('gsig_gcoef.json', 'w'), indent=1)
