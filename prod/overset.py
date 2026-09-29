"""ITEM 0, AND THE CUT CELL IS AVOIDED ENTIRELY: AN OVERSET (CHIMERA) DECOMPOSITION.

THE PROBLEM. The rectangle is needed because the EXACT gam-DtN is a channel object (multiplication by
gam(xi_1) in the streamwise transform); a circle has no streamwise transform. But on a rectangle the
cylinder stops being a coordinate line, so no-slip needs a CUT CELL -- and the annulus build already
showed that a wall closure which looks fine can be silently FIRST order (Thom vs Woods). Putting a
cut-cell wall under the whole certificate is exactly the kind of step that corrupts everything downstream.

THE RESOLUTION: DO NOT PUT THE CYLINDER AND THE CHANNEL IN THE SAME GRID.

    Block A : annulus 1 <= r <= rho, POLAR. The cylinder is a coordinate line, so no-slip is exact and
              the Woods closure -- already validated at order 2 -- is reused unchanged.
    Block B : the rectangle, CARTESIAN, carrying the exact gam-DtN on its straight sides. Its points
              with r < rho_in are INACTIVE and are slaved to A.
    OVERLAP : rho_in < r < rho. A's outer ring is slaved to B; B's inactive points are slaved to A.
              Both by bilinear interpolation, which is 2nd order and matches the scheme.

No cell is ever cut. Each grid is structured on its own natural geometry. The two are coupled by
interpolation ROWS, and -- following this project's one durable lesson -- the combined system is
ASSEMBLED AS ONE MATRIX AND INVERTED DIRECTLY, never iterated (a Schwarz iteration would reintroduce a
Neumann-series condition, which is precisely what the eighth closeout proved unusable at onset).

SCOPE: this run tests the OVERSET COUPLING -- whether the cut cell can be avoided at 2nd order. The
gam-DtN itself was validated separately (third closeout, clean order 2.00), so block B's outer rows here
carry exact Dirichlet data from the manufactured solution.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

class Overset:
    def __init__(self, Nr, Nt, Nx, Ny, rho=2.0, rho_in=1.6, a=3.0, b=3.0, h=3.0, nu=0.04, lam_e=0.0):
        self.__dict__.update(locals()); del self.self
        self.r  = np.linspace(1.0, rho, Nr); self.dr = self.r[1]-self.r[0]
        self.th = 2*np.pi*np.arange(Nt)/Nt; self.dth = self.th[1]-self.th[0]
        self.x  = np.linspace(-a, b, Nx);   self.dx = self.x[1]-self.x[0]
        self.y  = np.linspace(-h, h, Ny);   self.dy = self.y[1]-self.y[0]
        self.nA = Nr*Nt; self.nB = Nx*Ny; self.N = 2*(self.nA+self.nB)
        X, Y = np.meshgrid(self.x, self.y, indexing='ij'); self.R_B = np.hypot(X, Y)
        self.inactive = self.R_B < rho_in        # slaved to A
        self.hole     = self.R_B < 1.0           # inside the cylinder: zeroed out
    # index helpers
    def PA(self,i,j): return i*self.Nt + (j % self.Nt)
    def WA(self,i,j): return self.nA + self.PA(i,j)
    def PB(self,i,j): return 2*self.nA + i*self.Ny + j
    def WB(self,i,j): return 2*self.nA + self.nB + i*self.Ny + j

    def interpB(self, xq, yq):
        """bilinear stencil on grid B at (xq,yq): list of (flat_ij, weight)."""
        u = (xq + self.a)/self.dx; v = (yq + self.h)/self.dy
        i0 = min(max(int(np.floor(u)),0), self.Nx-2); j0 = min(max(int(np.floor(v)),0), self.Ny-2)
        s = u-i0; t = v-j0
        return [((i0,j0),(1-s)*(1-t)), ((i0+1,j0),s*(1-t)), ((i0,j0+1),(1-s)*t), ((i0+1,j0+1),s*t)]
    def interpA(self, xq, yq):
        rq = np.hypot(xq,yq); tq = np.arctan2(yq,xq) % (2*np.pi)
        u = (rq-1.0)/self.dr; v = tq/self.dth
        i0 = min(max(int(np.floor(u)),0), self.Nr-2); j0 = int(np.floor(v))
        s = u-i0; t = v-j0
        return [((i0,j0),(1-s)*(1-t)), ((i0+1,j0),s*(1-t)), ((i0,j0+1),(1-s)*t), ((i0+1,j0+1),s*t)]

    def assemble(self, U1, U2, Om0x, Om0y, U1A, U2A, Om0rA, Om0tA):
        nu, le = self.nu, self.lam_e
        rows=[];cols=[];vals=[]
        A=lambda i,j,v:(rows.append(i),cols.append(j),vals.append(v))
        dr,dth,dx,dy = self.dr,self.dth,self.dx,self.dy
        # ---------------- BLOCK A (polar) ----------------
        for i in range(self.Nr):
            for j in range(self.Nt):
                ri = self.r[i]
                if i == 0:
                    A(self.PA(i,j), self.PA(i,j), 1.0)                                  # psi = 0
                    A(self.WA(i,j), self.WA(i,j), 1.0); A(self.WA(i,j), self.WA(1,j), 0.5)
                    A(self.WA(i,j), self.PA(1,j), 3.0/dr**2)                            # WOODS
                elif i == self.Nr-1:
                    # OUTER RING OF A IS SLAVED TO B
                    xq, yq = ri*np.cos(self.th[j]), ri*np.sin(self.th[j])
                    A(self.PA(i,j), self.PA(i,j), 1.0); A(self.WA(i,j), self.WA(i,j), 1.0)
                    for (ii,jj),w in self.interpB(xq,yq):
                        A(self.PA(i,j), self.PB(ii,jj), -w); A(self.WA(i,j), self.WB(ii,jj), -w)
                else:
                    A(self.PA(i,j),self.PA(i-1,j),1/dr**2-1/(2*ri*dr)); A(self.PA(i,j),self.PA(i+1,j),1/dr**2+1/(2*ri*dr))
                    A(self.PA(i,j),self.PA(i,j),-2/dr**2-2/(ri**2*dth**2))
                    A(self.PA(i,j),self.PA(i,j-1),1/(ri**2*dth**2)); A(self.PA(i,j),self.PA(i,j+1),1/(ri**2*dth**2))
                    A(self.PA(i,j),self.WA(i,j),1.0)
                    A(self.WA(i,j),self.WA(i-1,j),nu*(1/dr**2-1/(2*ri*dr))+U1A[i,j]/(2*dr))
                    A(self.WA(i,j),self.WA(i+1,j),nu*(1/dr**2+1/(2*ri*dr))-U1A[i,j]/(2*dr))
                    A(self.WA(i,j),self.WA(i,j),nu*(-2/dr**2-2/(ri**2*dth**2))-le)
                    A(self.WA(i,j),self.WA(i,j-1),nu/(ri**2*dth**2)+U2A[i,j]/(ri*2*dth))
                    A(self.WA(i,j),self.WA(i,j+1),nu/(ri**2*dth**2)-U2A[i,j]/(ri*2*dth))
                    aa=-Om0rA[i,j]/ri; bb=Om0tA[i,j]/ri
                    A(self.WA(i,j),self.PA(i,j-1),-aa/(2*dth)); A(self.WA(i,j),self.PA(i,j+1),aa/(2*dth))
                    A(self.WA(i,j),self.PA(i-1,j),-bb/(2*dr));  A(self.WA(i,j),self.PA(i+1,j),bb/(2*dr))
        # ---------------- BLOCK B (cartesian) ----------------
        for i in range(self.Nx):
            for j in range(self.Ny):
                onb = (i in (0,self.Nx-1)) or (j in (0,self.Ny-1))
                if self.hole[i,j]:
                    A(self.PB(i,j),self.PB(i,j),1.0); A(self.WB(i,j),self.WB(i,j),1.0)
                elif self.inactive[i,j]:
                    # INACTIVE POINTS OF B ARE SLAVED TO A
                    A(self.PB(i,j),self.PB(i,j),1.0); A(self.WB(i,j),self.WB(i,j),1.0)
                    for (ii,jj),w in self.interpA(self.x[i],self.y[j]):
                        A(self.PB(i,j), self.PA(ii,jj), -w); A(self.WB(i,j), self.WA(ii,jj), -w)
                elif onb:
                    if getattr(self, 'DTN', None) is None:
                        A(self.PB(i,j),self.PB(i,j),1.0); A(self.WB(i,j),self.WB(i,j),1.0)   # Dirichlet
                    else:
                        Gx,Ax,Kp,Km,Ay = self.DTN
                        top = (j == self.Ny-1); bot = (j == 0)
                        # THE OUTWARD NORMAL DERIVATIVE. (3 f_j - 4 f_j1 + f_j2)/(2 step) with j1, j2 the
                        # INWARD neighbours IS d_n f at BOTH ends of an edge -- the one-sided stencil
                        # already carries the direction, so no extra sign belongs on it. Putting one
                        # there (as the first version did) imposes d_n = +d_y at the bottom face, i.e.
                        # an INCOMING wave, and the Newton iteration diverges. Same failure as the
                        # channel-block test in the third closeout; same fix.
                        if top or bot:                      # LONG SIDES: channel symbols in x1
                            j1,j2 = (j-1,j-2) if top else (j+1,j+2)
                            for (idx,S) in ((self.PB,Ax), (self.WB,Gx)):
                                A(idx(i,j), idx(i,j),   3/(2*self.dy))
                                A(idx(i,j), idx(i,j1), -4/(2*self.dy))
                                A(idx(i,j), idx(i,j2),  1/(2*self.dy))
                                for ii in range(self.Nx):
                                    c = S[i,ii]
                                    if abs(c) > 1e-14: A(idx(i,j), idx(ii,j), c)
                        else:                               # ENDS: separated symbols in x2
                            right = (i == self.Nx-1)
                            i1,i2 = (i-1,i-2) if right else (i+1,i+2)
                            for (idx,S,om) in ((self.PB,Ay,False),(self.WB,(Km if right else Kp),True)):
                                A(idx(i,j), idx(i,j),   3/(2*self.dx))
                                A(idx(i,j), idx(i1,j), -4/(2*self.dx))
                                A(idx(i,j), idx(i2,j),  1/(2*self.dx))
                                for jj in range(self.Ny):
                                    # om: exterior ~ e^{kappa x}. DOWNSTREAM d_n = +d_x so d_n om = kappa_- om
                                    # (enters with -Km); UPSTREAM d_n = -d_x so d_n om = -kappa_+ om
                                    # (enters with +Kp). The upstream sign was the second error.
                                    c = (-S[j,jj] if right else S[j,jj]) if om else S[j,jj]
                                    if abs(c) > 1e-14: A(idx(i,j), idx(i,jj), c)
                else:
                    A(self.PB(i,j),self.PB(i-1,j),1/dx**2); A(self.PB(i,j),self.PB(i+1,j),1/dx**2)
                    A(self.PB(i,j),self.PB(i,j-1),1/dy**2); A(self.PB(i,j),self.PB(i,j+1),1/dy**2)
                    A(self.PB(i,j),self.PB(i,j),-2/dx**2-2/dy**2); A(self.PB(i,j),self.WB(i,j),1.0)
                    A(self.WB(i,j),self.WB(i-1,j),nu/dx**2+U1[i,j]/(2*dx)); A(self.WB(i,j),self.WB(i+1,j),nu/dx**2-U1[i,j]/(2*dx))
                    A(self.WB(i,j),self.WB(i,j-1),nu/dy**2+U2[i,j]/(2*dy)); A(self.WB(i,j),self.WB(i,j+1),nu/dy**2-U2[i,j]/(2*dy))
                    A(self.WB(i,j),self.WB(i,j),-2*nu/dx**2-2*nu/dy**2-le)
                    # u.grad Om0 with u = (d_y psi, -d_x psi)
                    A(self.WB(i,j),self.PB(i,j+1),-Om0x[i,j]/(2*dy)); A(self.WB(i,j),self.PB(i,j-1),Om0x[i,j]/(2*dy))
                    A(self.WB(i,j),self.PB(i+1,j), Om0y[i,j]/(2*dx)); A(self.WB(i,j),self.PB(i-1,j),-Om0y[i,j]/(2*dx))
        return sp.csr_matrix((vals,(rows,cols)),shape=(self.N,self.N),dtype=complex)


# ---------------------------------------------------------------------------------------------------
# THE EXACT DtN ON BLOCK B'S FOUR EDGES.
#
# LONG SIDES y = +-h : the channel symbol. Fourier in x1, d_y om = -+ gam(xi_1) om with
#       gam = sqrt(xi_1^2 + 2 i lam xi_1 + 2 lam lam_e),  Re gam >= 0.
# ENDS x = -a, +b   : separate in x2. With nu Delta om - d_1 om - lam_e om = 0 and transverse wavenumber
#   xi_2, the x-dependence is e^{kappa x} with nu kappa^2 - kappa - nu xi_2^2 - lam_e = 0, i.e.
#       kappa_pm = [1 +- sqrt(1 + 4 nu (nu xi_2^2 + lam_e))] / (2 nu).
#   UPSTREAM (x = -a) the solution must decay as x -> -inf, which selects kappa_+ ~ 1/nu = 2 lam -- the
#   strong upstream Oseen decay. DOWNSTREAM (x = +b) it selects kappa_-, which -> 0 as xi_2, lam_e -> 0:
#   that marginality IS the wake, and it is why the downstream face must carry the symbol rather than a
#   Dirichlet value.
# psi: om is exponentially small outside, so psi is harmonic there and carries the LAPLACE DtN --
#   |xi_1| on the long sides, |xi_2| on the ends -- applied to the DISTURBANCE psi - y, since psi ~ y.
# CORNERS enter only through the trace space (sixth/seventh closeouts); each corner node is given one
#   edge's condition.
# ---------------------------------------------------------------------------------------------------

def _sym_mats(n, L, lam, lam_e, nu, kind):
    """dense DFT-diagonal-IDFT matrix for a 1-D edge symbol."""
    k = 2*np.pi*np.fft.fftfreq(n, d=L/n)
    if kind == 'gam':
        s = np.sqrt(k**2 + 2j*lam*k + 2*lam*lam_e + 0j); s = np.where(s.real >= 0, s, -s)
    elif kind == 'kap+':
        s = (1 + np.sqrt(1 + 4*nu*(nu*k**2 + lam_e) + 0j))/(2*nu)
    elif kind == 'kap-':
        s = (1 - np.sqrt(1 + 4*nu*(nu*k**2 + lam_e) + 0j))/(2*nu)
    else:                                   # 'abs' -- the Laplace symbol
        s = np.abs(k) + 0j
    F = np.fft.fft(np.eye(n), axis=0)/n
    return (np.conj(F.T) * n) @ (np.diag(s) @ F)

def dtn_rows(ov, lam):
    """returns (rowsP, rowsW) dicts: edge-node -> {other-node: coefficient} for the psi and om DtN."""
    nu, le = ov.nu, ov.lam_e
    Lx = ov.b + ov.a; Ly = 2*ov.h
    Gx = _sym_mats(ov.Nx, Lx, lam, le, nu, 'gam')      # long sides, om
    Ax = _sym_mats(ov.Nx, Lx, lam, le, nu, 'abs')      # long sides, psi
    Kp = _sym_mats(ov.Ny, Ly, lam, le, nu, 'kap+')     # upstream end, om
    Km = _sym_mats(ov.Ny, Ly, lam, le, nu, 'kap-')     # downstream end, om
    Ay = _sym_mats(ov.Ny, Ly, lam, le, nu, 'abs')      # ends, psi
    return Gx, Ax, Kp, Km, Ay
