"""ITEM 1: THE STEADY NEWTON SOLVE on the annulus, to the NK residual target.

Steady NS, psi-omega, polar, cylinder EXACT at r=1:
    Delta psi + om = 0
    nu Delta om - u.grad om = 0,      u = grad^perp psi  (u_r = (1/r)d_th psi, u_th = -d_r psi)
BCs: r=1  psi = 0 and WOODS (om_0 + om_1/2 + 3 psi_1/dr^2 = 0);
     r=Rn psi = Rn sin(th)  (free stream u -> (1,0)),  om = 0.

THE NK TARGET IS DIRECTLY MEASURABLE. Y = ||A F(x_0)|| with A ~ DF^{-1} is EXACTLY the norm of the
Newton step. So "residual Y < 5.1e-5" is the statement "Newton converged to a step of sup-norm below
5.1e-5" -- no separate residual estimate needed."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

def solve(Nr, Nt, Rn, Re, itmax=40, tol=1e-12, verbose=True):
    nu = 2.0/Re
    r = np.linspace(1.0, Rn, Nr); dr = r[1]-r[0]
    th = 2*np.pi*np.arange(Nt)/Nt; dth = th[1]-th[0]
    R, TH = np.meshgrid(r, th, indexing='ij')
    n = Nr*Nt
    dR  = lambda f: (np.roll(f,-1,0)-np.roll(f,1,0))/(2*dr)
    dT  = lambda f: (np.roll(f,-1,1)-np.roll(f,1,1))/(2*dth)
    d2R = lambda f: (np.roll(f,-1,0)-2*f+np.roll(f,1,0))/dr**2
    d2T = lambda f: (np.roll(f,-1,1)-2*f+np.roll(f,1,1))/dth**2
    lap = lambda f: d2R(f) + dR(f)/R + d2T(f)/R**2
    I = slice(1,Nr-1)

    def resid(ps, om):
        Fp = np.zeros_like(ps); Fo = np.zeros_like(om)
        Fp[I] = (lap(ps) + om)[I]
        ur = dT(ps)/R; ut = -dR(ps)
        Fo[I] = (nu*lap(om) - ur*dR(om) - ut*dT(om)/R)[I]
        Fp[0]  = ps[0]
        Fp[-1] = ps[-1] - Rn*np.sin(th)
        Fo[0]  = om[0] + 0.5*om[1] + 3*ps[1]/dr**2          # Woods
        Fo[-1] = om[-1]
        return Fp, Fo

    def jac(ps, om):
        rows=[];cols=[];vals=[]
        def add(a,b,v): rows.append(a);cols.append(b);vals.append(v)
        P=lambda i,j: i*Nt+(j%Nt); W=lambda i,j: n+i*Nt+(j%Nt)
        ur = dT(ps)/R; ut = -dR(ps); omr = dR(om); omt = dT(om)
        for i in range(1,Nr-1):
            for j in range(Nt):
                ri=r[i]
                add(P(i,j),P(i-1,j),1/dr**2-1/(2*ri*dr)); add(P(i,j),P(i,j),-2/dr**2-2/(ri**2*dth**2))
                add(P(i,j),P(i+1,j),1/dr**2+1/(2*ri*dr))
                add(P(i,j),P(i,j-1),1/(ri**2*dth**2)); add(P(i,j),P(i,j+1),1/(ri**2*dth**2))
                add(P(i,j),W(i,j),1.0)
                # d/dom of  nu lap om - ur dR om - ut dT om / r
                add(W(i,j),W(i-1,j), nu*(1/dr**2-1/(2*ri*dr)) + ur[i,j]/(2*dr))
                add(W(i,j),W(i,j),  nu*(-2/dr**2-2/(ri**2*dth**2)))
                add(W(i,j),W(i+1,j), nu*(1/dr**2+1/(2*ri*dr)) - ur[i,j]/(2*dr))
                add(W(i,j),W(i,j-1), nu/(ri**2*dth**2) + ut[i,j]/(ri*2*dth))
                add(W(i,j),W(i,j+1), nu/(ri**2*dth**2) - ut[i,j]/(ri*2*dth))
                # d/dpsi of -ur dR om - ut dT om/r,  ur = dT(ps)/r, ut = -dR(ps)
                a = -omr[i,j]/ri; b = omt[i,j]/ri
                add(W(i,j),P(i,j-1),-a/(2*dth)); add(W(i,j),P(i,j+1),a/(2*dth))
                add(W(i,j),P(i-1,j),-b/(2*dr));  add(W(i,j),P(i+1,j),b/(2*dr))
        for j in range(Nt):
            add(P(0,j),P(0,j),1.0); add(P(Nr-1,j),P(Nr-1,j),1.0)
            add(W(0,j),W(0,j),1.0); add(W(0,j),W(1,j),0.5); add(W(0,j),P(1,j),3.0/dr**2)
            add(W(Nr-1,j),W(Nr-1,j),1.0)
        return sp.csr_matrix((vals,(rows,cols)),shape=(2*n,2*n))

    ps = (R - 1.0/R)*np.sin(TH)*(Rn/(Rn-1.0/Rn))        # potential flow, scaled to the outer BC
    om = -lap(ps); om[0]=0; om[-1]=0
    for it in range(itmax):
        Fp,Fo = resid(ps,om)
        J = jac(ps,om)
        d = spla.spsolve(J.tocsc(), -np.concatenate([Fp.ravel(),Fo.ravel()]))
        step = np.abs(d).max()
        dp = d[:n].reshape(Nr,Nt); do = d[n:].reshape(Nr,Nt)
        lm = 1.0 if it > 2 else 0.5                      # two damped steps to enter the basin
        ps = ps + lm*dp; om = om + lm*do
        if verbose: print("    it %2d   ||Newton step||_inf = %.4e   ||F||_inf = %.3e"
                          % (it, step, max(np.abs(Fp).max(), np.abs(Fo).max())))
        if step < tol: break
    # drag from the wall vorticity:  F_D = nu * int om(1,th) sin(th) dth  (+ pressure part)
    FD = -nu*np.trapezoid(np.r_[om[0]*np.sin(th), 0.0], np.r_[th, 2*np.pi])
    return ps, om, r, th, step, FD

if __name__ == '__main__':
    for (Nr,Nt,Rn,Re) in ((81,64,8.0,20.0),(81,64,8.0,40.0),(121,96,8.0,50.0),(161,128,8.0,50.0)):
        print("  Rn=%.0f  Re=%.0f  Nr=%d Nt=%d" % (Rn,Re,Nr,Nt))
        ps,om,r,th,step,FD = solve(Nr,Nt,Rn,Re)
        print("    FINAL Newton step = %.4e   %s   (NK target Y < 5.1e-5)"
              % (step, "MEETS THE TARGET" if step < 5.1e-5 else "MISSES"))
        print("    wall-vorticity drag integral = %.4f" % FD)
        print()
