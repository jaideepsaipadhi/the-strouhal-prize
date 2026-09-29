import numpy as np, time
from spec_ops import Ops, delta_poly
t0=time.process_time()
def run(R, N, Np, K):
    o = Ops(N, Np, K, R=R)
    xi = o.xi[None,:,None]; th = o.theta; tau = o.tau[:,None,None]; r=np.exp(xi)
    # manufactured f = g(r) h(theta) T(tau), g = r^-1 + r^2/R^2 (Lap analytic)
    g = 1/r + 0.3*r**2/R**2; gr = -1/r**2 + 0.6*r/R**2; grr = 2/r**3 + 0.6/R**2
    h = np.sin(th)+0.2*np.cos(2*th); hp = np.cos(th)-0.4*np.sin(2*th); hpp=-np.sin(th)-0.8*np.cos(2*th)
    T = 1+0.5*np.cos(tau)+0.2*np.sin(2*tau); Tp = -0.5*np.sin(tau)+0.4*np.cos(2*tau)
    f = g*h*T
    err = {}
    err['dth'] = np.abs(o.Dth(f) - g*hp*T).max()
    err['dxi|th'] = np.abs(o.Dxt(f) - r*gr*h*T).max()
    err['dtau'] = np.abs(o.dtau(f) - g*h*Tp).max()
    lap = (grr + gr/r)*h + g*hpp/r**2
    err['r2Lap comp'] = np.abs(o.L2(f) - r**2*lap*T).max()/np.abs(r**2*lap).max()
    err['r2Lap expd'] = np.abs(o.L2x(f) - r**2*lap*T).max()/np.abs(r**2*lap).max()
    # Jacobian vs exact central difference (F quadratic => FD exact up to roundoff)
    rng=np.random.default_rng(0)
    psi = o.projS(g*np.sin(th)*T); om = o.projS(0.1*g*(np.sin(th)+np.cos(th)*np.cos(tau)))
    dpsi = o.projS(g*np.sin(2*th)*np.cos(tau)); dom = o.projS(g*np.cos(th)*np.sin(tau))
    h_=1e-3
    Gp,Fp = o.F(psi+h_*dpsi, om+h_*dom); Gm,Fm = o.F(psi-h_*dpsi, om-h_*dom)
    Gj,Fj = o.J(psi,om,dpsi,dom)
    err['J vs FD'] = max(np.abs((Gp-Gm)/(2*h_)-Gj).max(), np.abs((Fp-Fm)/(2*h_)-Fj).max()/np.abs(Fj).max())
    # Fix(S) invariance: F maps Fix(S) to Fix(S); S is an involution; physical check om=-om(x,-y,t+T/2)
    G,Fo = o.F(psi,om)
    err['S^2-I'] = np.abs(o.S(o.S(f))-f).max()
    err['F Fix(S) defect'] = max(np.abs(o.S(G)-G).max()/np.abs(G).max(), np.abs(o.S(Fo)-Fo).max()/np.abs(Fo).max())
    err['free stream r sin(th) in Fix(S)'] = np.abs(o.S(r*np.sin(th)*T**0)-r*np.sin(th)).max()
    return err
for args in [(np.e,16,33,2),(np.e,16,33,4),(100.,40,129,4)]:
    print(args, {k:'%.1e'%v for k,v in run(*args).items()})
dc=delta_poly(); x=np.linspace(0,np.log(100),1001)
print('delta poly coef',dc,' max|poly-0.25e^-0.3xi|',np.abs(np.polyval(dc[::-1],x)-0.25*np.exp(-0.3*x)).max(),' min',np.polyval(dc[::-1],x).min())
print('Fix(S) unknowns per xi node, Np=65,K=8:',len(Ops(4,65,8).basis_index()))
print('cpu %.1fs'%(time.process_time()-t0))
