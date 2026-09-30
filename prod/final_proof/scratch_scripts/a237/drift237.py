# 237 §2.4: variant where the drift k1' * e^{-tau/2} int f0_tau multiplies the barrier's eta-derivative (A_ROUND4 l.1808):
# coefficient c(s,eta) = e^{-s/2} [c0 + 0.4*kd*eta], c0 = 0.0707(1.931+2.007) (zero-order, delta_p-free), kd = 0.0707*C_tau (drift, ASSUMED sup|int f0_tau| <= C_tau)
# rate(s) = inf_{eta>=eta_b} [ (1-th) m(eta) + th m(eta) - c(s,eta) ] ; M = K exp(int (-(inf_eta (th m - c)))_+ )
import numpy as np
from bx237 import m0, Mf, Cmv, e0, ef
import mpmath as mp
nu=2/65; R0=200.
etas=np.arange(4,40,0.01); mv=np.array([float(m0(mp.mpf(e))) for e in etas])
ss=np.linspace(0,40,4001); ds=ss[1]-ss[0]
def B(dp):
    Ct=1.931*(1+dp)+0.02; c0=float(e0)*(1.931+2.007); kd=float(e0)*Ct
    best=None
    for ib in range(50,800,25):
        eb=etas[ib]
        if mv[ib]<=0: continue
        msk=etas>=eb; mm=mv[msk]; ee=etas[msk]
        if mm.min()<=0: continue
        for th in np.arange(0,0.96,0.1):
            loss=[max(0,-(th*mm-np.exp(-s/2)*(c0+0.4*kd*ee)/(1-float(ef))-float(ef)*np.exp(-s/2)*mm).min()) for s in ss[::20]]
            Gx=np.trapezoid(loss,dx=ds*20)
            lnP=0.2*eb**2+np.log(float(Cmv)*float(Mf(mp.mpf((1-th)*mm.min()))))+Gx-np.log(1-float(ef))
            if best is None or lnP<best[0]: best=(lnP,eb,th,Gx)
    return best
for dp in (2.51,10.3,33.4,64.1,100,150):
    lnP,eb,th,Gx=B(dp); print('dp %6.2f lnB %.2f eta_b %.2f th %.2f Gronwall %.2f'%(dp,lnP,eb,th,Gx))
