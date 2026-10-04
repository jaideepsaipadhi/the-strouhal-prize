import numpy as np, os
from common323 import *
k=1; n=128
for (H0,S1,GROW,SMAX) in [(2.0,600.,1.03,2e4),(0.5,600.,1.03,2e4),(2.0,3000.,1.03,2e4),(2.0,600.,1.005,2e4),(0.5,8000.,1.0001,8000.)]:
    t, Dt = cgl(n); idx = np.arange(n, 0, -1); tt = t[idx]; s = 300*(1+tt)/(1-tt); x = R0+s
    gm = np.arange(0.0, S1+1e-9, H0).tolist(); h = H0
    while gm[-1] < SMAX: h *= GROW; gm.append(gm[-1]+h)
    sf = np.unique(np.concatenate([gm, s[s <= gm[-1]]])); xf = R0+sf
    Sm, ellv = nl_rows(k, x, xf)
    for name, f in [("exp", lambda z: np.exp(-g1*z)), ("exp*cos", lambda z: np.exp(-g1*z)*np.cos(0.01*z))]:
        So = Sm@f(sf)
        sel = s < 8000
        e, sn, wn = panels(8000.0, 1.0, extra=s[sel]); St = S_apply(k, e, sn, wn, f(sn.ravel()).reshape(sn.shape))
        St = St[np.searchsorted(e, s[sel])]
        d = np.abs(So[sel]-St)/np.abs(ellv[sel]); i=np.argmax(d)
        print(H0,S1,GROW,SMAX,len(sf),name,"max |S_old-S_true|/|ell| =",f"{d.max():.2e} at s={s[sel][i]:.1f}")
