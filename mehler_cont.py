"""Continuum Schur test -- NO matrix, NO domain truncation.  S Q has the EXPLICIT kernel
    K_Q(eta,xi) = K(eta,xi) - g(eta)/m_g,   K = sqrt(lam/(4pi(lam-1))) exp(-(sqrt(lam) eta - xi)^2/(4(lam-1))),
since S Q v = S v - (mass(v)/m_g) S g and S g = g.  Then with T~ = K_Q sqrt(w(eta)/w(xi)),
    ||S Q|| <= sqrt( sup_eta int|T~| dxi  *  sup_xi int|T~| deta ).
Both are 1-D integrals of explicit smooth functions -> directly certifiable in arb."""
import numpy as np
from scipy.integrate import quad
beta=2.0; w=lambda z:(1+z*z)**beta
mg=np.sqrt(4*np.pi)                      # int e^{-eta^2/4} d eta = 2 sqrt(pi)
for lam in (10.,100.,1000.):
    s=np.sqrt(lam); d=4*(lam-1); c=np.sqrt(lam/(np.pi*d))
    KQ=lambda e,x: abs(c*np.exp(-(s*e-x)**2/d) - np.exp(-e*e/4)/mg)*np.sqrt(w(e)/w(x))
    row=lambda e: quad(lambda x: KQ(e,x), -np.inf, np.inf, limit=400)[0]
    col=lambda x: quad(lambda e: KQ(e,x), -np.inf, np.inf, limit=400)[0]
    es=np.linspace(0,40,401); xs=np.linspace(0,40,401)
    R=np.array([row(e) for e in es]); C=np.array([col(x) for x in xs])
    ir,ic=R.argmax(),C.argmax()
    print(f'lambda={lam:7.0f}: sup_row={R[ir]:.5f} at eta={es[ir]:.2f}; sup_col={C[ic]:.5f} at xi={xs[ic]:.2f}'
          f'  -> ||S Q|| <= {np.sqrt(R[ir]*C[ic]):.5f}   (matrix Schur gave 0.607/0.229/0.079)')
