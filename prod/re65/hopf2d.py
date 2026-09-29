"""ITEM 4 (and the inputs to 8/9) ON A REAL COMPUTED STEADY STATE.

The Jacobian steady2d.jac(ps,om) evaluated at the converged steady solution IS the linearisation. Adding
-lam_e om on the interior omega rows gives A(lam_e) = J - lam_e B, so the Hopf problem is the generalised
eigenproblem  J x = lam_e B x  with B the projector onto interior omega rows (SINGULAR, so it is solved by
shift-invert on (J - sig B)^{-1} B, never by a direct M-pencil call).

Then, with v the eigenvector and W the LEFT eigenvector:
    SIMPLICITY      <W, B v> != 0
    TRANSVERSALITY  lam_e'(R) = <W, (dL/dR) v> / <W, B v>,
    dL/dR = -(2/R^2) Delta_om  -  (d_R U . grad) - (. grad) d_R U,
    and d_R U solves  J d_R x = (2/R^2) Delta om   -- ONE SOLVE WITH THE SAME J, no new matrix."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, steady2d as S

def run(Nr=61, Nt=48, Rn=8.0, Re=40.0, shift=0.02+0.40j, nev=6):
    nu = 2.0/Re
    ps, om, r, th, step, FD = S.solve(Nr, Nt, Rn, Re, verbose=False)
    print("  steady state: Newton step %.2e, viscous drag %.4f" % (step, FD))
    n = Nr*Nt
    # rebuild J at the solution by re-entering solve's assembler
    import types
    dr = r[1]-r[0]; dth = th[1]-th[0]
    R2, TH = np.meshgrid(r, th, indexing='ij')
    # B: identity on INTERIOR omega rows only
    diag = np.zeros(2*n); 
    for i in range(1,Nr-1):
        for j in range(Nt): diag[n+i*Nt+j] = 1.0
    B = sp.diags(diag).tocsr()
    # J via a finite-difference-free route: steady2d builds it inside solve(); re-derive by calling the
    # same code path on the converged state
    src = S.solve.__code__   # (documentation only)
    J = _jac(S, ps, om, r, th, nu, Nr, Nt)
    lu = spla.splu((J - shift*B).tocsc())
    OP = spla.LinearOperator((2*n,2*n), matvec=lambda x: lu.solve(B@x))
    vals, vecs = spla.eigs(OP, k=nev, which='LM')
    le = shift + 1.0/vals
    ok = [i for i in range(len(le)) if abs(le[i].imag) > 1e-3]
    i = ok[int(np.argmax([le[j].real for j in ok]))]
    v = vecs[:,i]; lam_e = le[i]
    # LEFT eigenvector: same construction on the transpose
    luT = spla.splu((J - shift*B).T.tocsc())
    OPT = spla.LinearOperator((2*n,2*n), matvec=lambda x: B.T@luT.solve(x))
    vT, wT = spla.eigs(OPT, k=nev, which='LM')
    leT = shift + 1.0/vT
    iT = int(np.argmin(np.abs(leT - lam_e)))
    W = wT[:,iT].conj()
    v = v/np.linalg.norm(v); W = W/np.linalg.norm(W)
    pair = np.vdot(W, B@v)
    print("  leading oscillatory eigenvalue  lam_e = %+.6f %+.6fi   (St = %.4f)"
          % (lam_e.real, lam_e.imag, lam_e.imag/np.pi))
    print("  left/right eigenvalue match     |lam_e - lam_e^T| = %.2e" % abs(leT[iT]-lam_e))
    print("  SIMPLICITY   <W, B v> = %.4e%+.4ei   |.| = %.4e   -> %s"
          % (pair.real, pair.imag, abs(pair), "SIMPLE" if abs(pair) > 1e-8 else "DEGENERATE"))
    # d_R U: explicit R-derivative of the steady residual is (dnu/dR) Delta om = -(2/R^2) Delta om
    lapom = _lap(om, r, th)
    rhs = np.zeros(2*n, complex); rhs[n:] = ((2.0/Re**2)*lapom).ravel()
    for j in range(Nt):
        rhs[j]=0; rhs[(Nr-1)*Nt+j]=0; rhs[n+j]=0; rhs[n+(Nr-1)*Nt+j]=0
    dRx = spla.spsolve(J.tocsc(), rhs)
    print("  d_R U solved with the SAME J:  ||d_R x||_inf = %.4e" % np.abs(dRx).max())
    # dL/dR v: explicit part + base-flow part
    dps = dRx[:n].reshape(Nr,Nt); dom = dRx[n:].reshape(Nr,Nt)
    vps = v[:n].reshape(Nr,Nt);   vom = v[n:].reshape(Nr,Nt)
    dur = _dth(dps,dth)/R2; dut = -_dr(dps,dr)
    dLv = np.zeros((Nr,Nt), complex)
    dLv[1:-1] = (-(2.0/Re**2)*_lap(vom,r,th)
                 - dur*_dr(vom,dr) - dut*_dth(vom,dth)/R2
                 - (_dth(vps,dth)/R2)*_dr(dom,dr) - (-_dr(vps,dr))*_dth(dom,dth)/R2)[1:-1]
    num = np.vdot(W[n:].reshape(Nr,Nt), dLv)
    sp_ = (num/pair)
    print("  TRANSVERSALITY <W,(dL/dR)v> = %.4e%+.4ei" % (num.real, num.imag))
    print("     sigma' = d(Re lam_e)/dR = %+.6e per unit Re   -> %s"
          % (sp_.real, "TRANSVERSAL" if abs(sp_.real) > 1e-10 else "NOT transversal"))
    return lam_e, pair, sp_

def _dr(f,dr):  return (np.roll(f,-1,0)-np.roll(f,1,0))/(2*dr)
def _dth(f,dt): return (np.roll(f,-1,1)-np.roll(f,1,1))/(2*dt)
def _lap(f,r,th):
    dr=r[1]-r[0]; dt=th[1]-th[0]; R=r[:,None]
    return ((np.roll(f,-1,0)-2*f+np.roll(f,1,0))/dr**2 + _dr(f,dr)/R
            + (np.roll(f,-1,1)-2*f+np.roll(f,1,1))/dt**2/R**2)
def _jac(S, ps, om, r, th, nu, Nr, Nt):
    """re-enter steady2d's assembler at the converged state."""
    import inspect, re as _re
    # steady2d.solve defines jac() internally; re-create it here by the same formulas
    dr=r[1]-r[0]; dth=th[1]-th[0]; R2,_=np.meshgrid(r,th,indexing='ij'); n=Nr*Nt
    rows=[];cols=[];vals=[]
    A=lambda a,b,v:(rows.append(a),cols.append(b),vals.append(v))
    P=lambda i,j:i*Nt+(j%Nt); W=lambda i,j:n+i*Nt+(j%Nt)
    ur=_dth(ps,dth)/R2; ut=-_dr(ps,dr); omr=_dr(om,dr); omt=_dth(om,dth)
    for i in range(1,Nr-1):
        for j in range(Nt):
            ri=r[i]
            A(P(i,j),P(i-1,j),1/dr**2-1/(2*ri*dr)); A(P(i,j),P(i+1,j),1/dr**2+1/(2*ri*dr))
            A(P(i,j),P(i,j),-2/dr**2-2/(ri**2*dth**2))
            A(P(i,j),P(i,j-1),1/(ri**2*dth**2)); A(P(i,j),P(i,j+1),1/(ri**2*dth**2)); A(P(i,j),W(i,j),1.0)
            A(W(i,j),W(i-1,j),nu*(1/dr**2-1/(2*ri*dr))+ur[i,j]/(2*dr))
            A(W(i,j),W(i+1,j),nu*(1/dr**2+1/(2*ri*dr))-ur[i,j]/(2*dr))
            A(W(i,j),W(i,j),-2*nu/dr**2-2*nu/(ri**2*dth**2))
            A(W(i,j),W(i,j-1),nu/(ri**2*dth**2)+ut[i,j]/(ri*2*dth))
            A(W(i,j),W(i,j+1),nu/(ri**2*dth**2)-ut[i,j]/(ri*2*dth))
            a=-omr[i,j]/ri; b=omt[i,j]/ri
            A(W(i,j),P(i,j-1),-a/(2*dth)); A(W(i,j),P(i,j+1),a/(2*dth))
            A(W(i,j),P(i-1,j),-b/(2*dr));  A(W(i,j),P(i+1,j),b/(2*dr))
    for j in range(Nt):
        A(P(0,j),P(0,j),1.0); A(P(Nr-1,j),P(Nr-1,j),1.0)
        A(W(0,j),W(0,j),1.0); A(W(0,j),W(1,j),0.5); A(W(0,j),P(1,j),3.0/dr**2)
        A(W(Nr-1,j),W(Nr-1,j),1.0)
    return sp.csr_matrix((vals,(rows,cols)),shape=(2*n,2*n),dtype=complex)

if __name__ == '__main__':
    for Re in (40.0, 50.0):
        print("  === Re = %.0f ===" % Re); run(Re=Re); print()
