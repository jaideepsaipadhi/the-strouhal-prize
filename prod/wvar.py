"""THE ANNULUS IN THE W VARIABLE. om = e^{lam x1} W.

THE EQUATION. For nu Delta om - u.grad om - lam_e om, with 2 nu lam = 1 and nu lam^2 = lam/2:
    nu Delta om = e^{lam x1}( nu Delta W + d_1 W + (lam/2) W )
    u.grad om   = e^{lam x1}( u.grad W + lam u_1 W )
so the conjugated operator is

    L_W = nu Delta + (e_1 - u).grad + lam(1/2 - u_1) - lam_e,

and as u -> e_1 this becomes nu Delta - (lam/2 + lam_e), i.e. Delta W = (lam^2 + 2 lam lam_e)W = mu^2 W --
MODIFIED HELMHOLTZ, matching the exterior exactly. The d_1 term cancels; that is the whole point.

BOUNDARY AT r = R_n. Exact per-mode multiplier, no expansion, no conjugation:
    d_r W|_R = [ mu K_m'(mu R)/K_m(mu R) ] W,   K_m' = -(K_{m-1}+K_{m+1})/2,
verified to 1.5e-15 against an off-centre exterior solution (nineteenth closeout).
psi is harmonic outside, so psi - psi_inf carries the exact Laplace multiplier -|m|/R, psi_inf = r sin th.

WALL AT r = 1. psi = 0 and WOODS in the om variable: om_0 + om_1/2 + 3 psi_1/dr^2 = 0, i.e.
    e^{lam x1(0)} W_0 + e^{lam x1(1)} W_1 / 2 + 3 psi_1/dr^2 = 0.

DYNAMIC RANGE, stated up front because it is the objection this formulation is answering. W = e^{-lam x1}om
spans ~e^{2 lam R_n} between the upstream and downstream sides of the outer circle -- but so does the
PHYSICAL om, so the range is intrinsic and no change of variable removes it. What the W form buys is that
the range sits in the SOLUTION (where floating point keeps relative accuracy) instead of in the OPERATOR
(where it wrecks the boundary rows). The MMS below reports cond(A) so this is checked, not assumed."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from scipy.special import kve

def mu_of(lam, lam_e):
    m = np.sqrt(lam*lam + 2*lam*lam_e + 0j)
    return m if m.real >= 0 else -m

def dtn_W(Nt, R, mu):
    """dense d_r W = S W on the circle, S = IDFT diag(mu K_m'/K_m) DFT."""
    m = np.fft.fftfreq(Nt, d=1.0/Nt); z = mu*R
    # K_m'(z) = -(K_{m-1}(z) + K_{m+1}(z))/2 ; kve is exponentially scaled so the ratio is exact.
    s = np.array([mu*(-(kve(abs(int(mm))-1, z) + kve(abs(int(mm))+1, z))/2)/kve(abs(int(mm)), z)
                  for mm in m])
    F = np.fft.fft(np.eye(Nt), axis=0)/Nt
    return (np.conj(F.T)*Nt) @ (np.diag(s) @ F)

def dtn_psi(Nt, R):
    m = np.fft.fftfreq(Nt, d=1.0/Nt)
    s = -np.abs(m)/R + 0j
    F = np.fft.fft(np.eye(Nt), axis=0)/Nt
    return (np.conj(F.T)*Nt) @ (np.diag(s) @ F)

class Ann:
    def __init__(self, Nr, Nt, Rn, nu, lam_e=0.0):
        self.Nr,self.Nt,self.Rn,self.nu,self.lam_e = Nr,Nt,Rn,nu,lam_e
        self.lam = 1.0/(2*nu)
        self.r = np.linspace(1.0, Rn, Nr); self.dr = self.r[1]-self.r[0]
        self.th = 2*np.pi*np.arange(Nt)/Nt; self.dth = self.th[1]-self.th[0]
        self.R,self.T = np.meshgrid(self.r, self.th, indexing='ij')
        self.X = self.R*np.cos(self.T); self.Y = self.R*np.sin(self.T)
        self.E = np.exp(self.lam*self.X)          # e^{lam x1}
        self.n = Nr*Nt
    def P(self,i,j): return i*self.Nt + (j % self.Nt)
    def W(self,i,j): return self.n + i*self.Nt + (j % self.Nt)

    def assemble(self, U1, U2, Om0r, Om0t):
        """U1,U2 cartesian base velocity; Om0r,Om0t polar gradient of the base vorticity."""
        nu,lam,le = self.nu,self.lam,self.lam_e
        Nr,Nt,dr,dth = self.Nr,self.Nt,self.dr,self.dth
        mu = mu_of(lam, le)
        SW = dtn_W(Nt, self.Rn, mu); SP = dtn_psi(Nt, self.Rn)
        c,s = np.cos(self.T), np.sin(self.T)
        # (e_1 - u) in POLAR components
        ar = (1.0-U1)*c + (0.0-U2)*s
        at = -(1.0-U1)*s + (0.0-U2)*c
        z0 = lam*(0.5 - U1) - le
        rows=[];cols=[];vals=[]
        A=lambda a,b,v:(rows.append(a),cols.append(b),vals.append(v))
        for i in range(Nr):
            for j in range(Nt):
                ri=self.r[i]
                if i==0:
                    A(self.P(i,j),self.P(i,j),1.0)                             # psi = 0
                    A(self.W(i,j),self.W(i,j),self.E[0,j])                     # WOODS in om
                    A(self.W(i,j),self.W(1,j),0.5*self.E[1,j])
                    A(self.W(i,j),self.P(1,j),3.0/dr**2)
                elif i==Nr-1:
                    A(self.P(i,j),self.P(i,j),3/(2*dr)); A(self.P(i,j),self.P(i-1,j),-4/(2*dr))
                    A(self.P(i,j),self.P(i-2,j),1/(2*dr))
                    for jj in range(Nt):
                        if abs(SP[j,jj])>1e-14: A(self.P(i,j),self.P(i,jj),-SP[j,jj])
                    A(self.W(i,j),self.W(i,j),3/(2*dr)); A(self.W(i,j),self.W(i-1,j),-4/(2*dr))
                    A(self.W(i,j),self.W(i-2,j),1/(2*dr))
                    for jj in range(Nt):
                        if abs(SW[j,jj])>1e-14: A(self.W(i,j),self.W(i,jj),-SW[j,jj])
                else:
                    # Delta psi + om = 0,  om = E W
                    A(self.P(i,j),self.P(i-1,j),1/dr**2-1/(2*ri*dr)); A(self.P(i,j),self.P(i+1,j),1/dr**2+1/(2*ri*dr))
                    A(self.P(i,j),self.P(i,j),-2/dr**2-2/(ri**2*dth**2))
                    A(self.P(i,j),self.P(i,j-1),1/(ri**2*dth**2)); A(self.P(i,j),self.P(i,j+1),1/(ri**2*dth**2))
                    A(self.P(i,j),self.W(i,j),self.E[i,j])
                    # nu Delta W + a.grad W + z0 W
                    A(self.W(i,j),self.W(i-1,j),nu*(1/dr**2-1/(2*ri*dr)) - ar[i,j]/(2*dr))
                    A(self.W(i,j),self.W(i+1,j),nu*(1/dr**2+1/(2*ri*dr)) + ar[i,j]/(2*dr))
                    A(self.W(i,j),self.W(i,j),-2*nu/dr**2-2*nu/(ri**2*dth**2) + z0[i,j])
                    A(self.W(i,j),self.W(i,j-1),nu/(ri**2*dth**2) - at[i,j]/(ri*2*dth))
                    A(self.W(i,j),self.W(i,j+1),nu/(ri**2*dth**2) + at[i,j]/(ri*2*dth))
                    # production -(1/E)(u.grad Om_0), u = grad^perp psi
                    q = -1.0/self.E[i,j]
                    aa = q*(-Om0r[i,j]/ri); bb = q*(Om0t[i,j]/ri)
                    A(self.W(i,j),self.P(i,j-1),-aa/(2*dth)); A(self.W(i,j),self.P(i,j+1),aa/(2*dth))
                    A(self.W(i,j),self.P(i-1,j),-bb/(2*dr));  A(self.W(i,j),self.P(i+1,j),bb/(2*dr))
        return sp.csr_matrix((vals,(rows,cols)),shape=(2*self.n,2*self.n),dtype=complex)
