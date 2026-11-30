import numpy as np
from scipy.interpolate import LinearNDInterpolator
D=__import__('subprocess').run(['bash','-c','find /home/claude/the-strouhal-prize -path "*W48_1/w.npz" | head -1'],capture_output=True,text=True).stdout.strip()
z=np.load(D,allow_pickle=True); nu=0.04
xf,ef=z['xf'],z['ef']; ok=np.isfinite(xf)&(xf<3000); pts=np.c_[np.log(xf[ok]),ef[ok]]
iW=LinearNDInterpolator(pts,z['Wv'][ok]); wmean=lambda x,y: iW(np.log(x),y/np.sqrt(nu*x))/x
print('W x-range: %.0f..%.0f'%(np.nanmin(xf[ok]),np.nanmax(xf[ok])))
for x in (60.,100.,200.,400.,800.,1500.,2500.):
  b=2*np.sqrt(nu*(x+20)); d=1.4/(np.sqrt(np.pi)*b); y=np.linspace(-3*b,3*b,121)
  ws=d*(-2*y/b**2)*np.exp(-(y/b)**2)   # d/dy of -d e^{-y^2/b^2}... omega = -dU/dy = -(d*2y/b^2)e^{..}
  wW=wmean(np.full_like(y,x),y)
  if np.all(np.isnan(wW)): print('x=%g: outside W'%x); continue
  s=np.sign(np.nansum(wW*ws)) or 1; wW=s*wW
  rel=np.nanmax(abs(wW-ws))/np.max(abs(ws)); amp=np.nanmax(abs(wW))/np.max(abs(ws))
  # fit best (d,b) to W profile for reference
  print('x=%5.0f  sup|w_W - w_ss|/sup|w_ss| = %.3f   amplitude ratio W/ss = %.3f   (sign %+d)'%(x,rel,amp,s))
