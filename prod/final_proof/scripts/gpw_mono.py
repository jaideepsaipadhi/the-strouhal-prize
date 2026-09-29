# 45 §2.3: check that u|K_1(e^{i pi/4}u)| is nonincreasing on (0,60]  (=> |grad G_lambda_k| <= |grad G_lambda_K| pointwise, k>=K)
# FLOAT grid check (INDICATIVE; arb version: derivative sign via acb on panels).  < 5 s
import numpy as np
from scipy.special import kv
u = np.concatenate([np.geomspace(1e-8, 1, 20000), np.linspace(1, 60, 200000)[1:]])
f = u*np.abs(kv(1, np.exp(1j*np.pi/4)*u))
d = np.diff(f)
print("f(1e-8)=%.12f  f(1)=%.6f f(10)=%.3e ; max increment over grid = %.3e (negative => nonincreasing); #increases=%d"
      % (f[0], f[np.searchsorted(u,1)], f[np.searchsorted(u,10)], d.max(), (d > 0).sum()))
