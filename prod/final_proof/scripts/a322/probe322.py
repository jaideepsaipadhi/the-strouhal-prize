"""322 probe: BS far-field forcing g_k(s) = -C_k[(S_k - ell_k) y](x) of a street profile y = a e^{-gam s} on [0, inf),
evaluated at large s, split into the R0-endpoint part and the rest. IND (float)."""
import numpy as np, math
from base322 import M
k = 1; g = M.gam(k); t = M.th(k)
gm = [0.0]; h = 0.25
while gm[-1] < 2e6: gm.append(gm[-1]+h); h = min(h*1.01, 200.0)
sf = np.array(gm); xf = M.R0+sf
y = np.exp(-g*sf)
for s in [10, 100, 300, 1000, 2000, 3000, 5000, 1e4, 3e4, 1e5]:
    xr = np.array([M.R0+s]); 
    # insert row into mesh
    xff = np.unique(np.concatenate([xf, xr])); yy = np.exp(-g*(xff-M.R0))
    Sm, ell = M.nl_rows(k, xr, xff); C = M.Mk(k, xr)/abs(ell)
    gS = -(C*(Sm@yy - ell*np.exp(-g*s)))[0]
    print(f"s={s:8.0f}  |g|={abs(gS):.3e}  y(s)={math.exp(-g*s):.3e}  C={C[0]:.3e} |ell|={abs(ell[0]):.3e}  |g|/y={abs(gS)/math.exp(-g*s):.3e}", flush=True)
