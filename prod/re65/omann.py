"""om ANNULUS: LOG-RADIAL (xi = ln r) + WAKE MAP (th = phi - a sin phi).

WAKE MAP, ported from grid.py (WMAP). The wake angular width at R_n is sqrt(nu/R_n); resolving it with
>= 3 points needs (1-a) dphi < sqrt(nu/R_n)/3. Without it, R_n = 330 at Nt = 96 gave a NON-MONOTONE drag
(1.4038 against 1.3597 at R_n = 128) -- pure angular under-resolution (MACHINERY §42).
    th = phi - a sin phi,  g' = 1 - a cos phi > 0,  d_th = (1/g') d_phi.
Lam (= |m| in THETA modes) is a Fourier multiplier in THETA, and the phi grid is not theta-uniform, so
it becomes a DENSE transform -- exactly as oseen.dtn_operator does it. d_th and d_th^2 need no transform.

LOG RADIAL: Lap = e^{-2xi}(d_xi^2 + d_th^2), r d_r = d_xi. psi row multiplied through by r^2.
Carried and validated: Woods wall, (W.2) DtN, (W.3) gate, double border (D unknown), Nyquist-zeroed Dth.
REALNESS INVARIANT: assemble(lam_e = 0) must have max|Im J| = 0 EXACTLY.
"""
import numpy as np, scipy.sparse as sp
from scipy.special import kve, ive
from scipy.integrate import quad

def mu_of(lam, lam_e):
    m = np.sqrt(lam*lam + 2*lam*lam_e + 0j)
    return m if m.real >= 0 else -m

class Ann:
    def __init__(self, Nr, Nt, Rn, nu, lam_e=0.0, a=None, fix=True):
        self.Nr,self.Nt,self.Rn,self.nu,self.lam_e = Nr,Nt,Rn,nu,lam_e
        self.lam = 1.0/(2*nu)
        self.xi = np.linspace(0.0, np.log(Rn), Nr); self.dxi = self.xi[1]-self.xi[0]
        self.r  = np.exp(self.xi)
        if a is None:
            need = np.sqrt(nu/Rn)/3.0; dphi = 2*np.pi/Nt
            a = 0.0 if dphi <= need else float(min(0.90, 1.0 - need/dphi))
        self.a = a
        self.phi = 2*np.pi*np.arange(Nt)/Nt; self.dphi = self.phi[1]-self.phi[0]
        self.th  = self.phi - a*np.sin(self.phi)
        self.gp  = 1.0 - a*np.cos(self.phi)
        self.gph = 1.0 - a*np.cos(self.phi + self.dphi/2)
        self.R,self.T = np.meshgrid(self.r, self.th, indexing='ij')
        self.n = Nr*Nt
        self.fix = fix
        self.symbol(); self.border()
    def P(self,i,j): return i*self.Nt + (j % self.Nt)
    def O(self,i,j): return self.n + i*self.Nt + (j % self.Nt)

    def symbol(self):
        """OUTER om SYMBOL, DERIVED (MACHINERY §81) RATHER THAN ASYMPTOTICALLY PATCHED.

        om = e^{x/2nu} phi, Lap phi = mu^2 phi, phi = sum c_m K_m(mu r)e^{im th}; with z = mu R,
        beta = R/(2nu) and t = beta/z = lam/mu = 1/sqrt(1 + 4 nu lam_e), pushing K'_m/K_m back to om:
            coeff om      = -(z/2)[(1 - t cos th)^2 + (1 - t^2)] - 1/2 + j2/(8z) + (t/2)cos th
            coeff d_th om = t sin th ;  coeff d2_th om = j2/(2z)
        *** AT t = 1 THIS IS THE OLD FORMULA VERBATIM, AND t = 1 IFF lam_e = 0. *** So the previous
        symbol was exact for the STEADY solve and wrong for every eigen/harmonic solve, where the
        omitted (1-t^2) term is largely IMAGINARY -- a phase error, i.e. REFLECTION.

        ROW RESCALING REPLACES BOTH THE tanh CAP AND THE chi WINDOW. Dividing the row by (1 - q2):
        Re(q2) -> -inf so 1/(1-q2) is bounded; as |q2| -> inf the row tends CONTINUOUSLY to om = 0,
        which is exactly what chi imposed by hand; it is HOLOMORPHIC in lam_e; and it changes no
        solution, being a row scaling. The cap modified the EQUATION and left a band th in
        [pi/3, pi/2] where chi ~ 0.86 but q2 was wrong by 4x; that band is now gone.
        Set fix=False to restore the pre-correction behaviour for A/B testing.
        """
        z = mu_of(self.lam, self.lam_e)*self.Rn; th=self.th; Nt=self.Nt
        self.z=z; self.j2=1.0-1.0/z
        if not getattr(self, 'fix', True):
            q2 = -(z/2)*(1-np.cos(th))**2 - 0.5 + self.j2/(8*z) + np.cos(th)/2
            cap=30.0
            self.q2 = -cap*np.tanh(-np.real(q2)/cap) + 1j*np.imag(q2)
            p=4; frac=200.0; ucap=0.8; u0=min(frac/abs(z),ucap)
            self.chi=np.exp(-np.clip(((1-np.cos(th))/u0)**p,0.0,700.0))
            self.tsin=np.sin(th); self.rs=self.chi.astype(complex)
        else:
            t = self.lam/mu_of(self.lam, self.lam_e)
            self.t = t; c = np.cos(th)
            # D2 (mms_d2.py) found an O(1) floor: j2 = 1 - 1/z is the exact next order of z K'/K
            # (z K'/K = -z - 1/2 - a1 j2/z + O(m^4/z^3)), so it multiplies the WHOLE phi-level d2_th term,
            # including the beta^2 sin^2 and beta cos pieces it generates after conjugation (beta ~ z).
            s2 = np.sin(th)**2; j2 = self.j2
            self.q2 = z*(t*c - 1.0) - 0.5 + j2/(8*z) + j2*(z*t*t*s2/2.0 + (t/2)*c)
            self.tsin = j2*t*np.sin(th)
            self.rs = 1.0/(1.0 - self.q2)
            self.chi = np.ones(Nt)
        k=np.fft.fftfreq(Nt,d=1.0/Nt); kd=k.astype(complex).copy()
        if Nt%2==0: kd[Nt//2]=0.0
        F=np.fft.fft(np.eye(Nt),axis=0)/Nt; Fi=np.conj(F.T)*Nt
        Dphi=np.real(Fi@(np.diag(1j*kd)@F))
        self.Dth =np.diag(1.0/self.gp)@Dphi
        self.D2th=self.Dth@self.Dth
        ms=k.astype(int)
        E =np.exp(1j*np.outer(self.th,ms))                       # (Nt, nm) theta -> phys
        Ei=np.exp(-1j*np.outer(ms,self.th))*(self.gp*self.dphi/(2*np.pi))[None,:]
        # Lam = |m| in THETA-Fourier. The old E@|m|@Ei used quadrature on the mapped (non-uniform) theta grid,
        # which is NOT exact for a != 0 (O(1) error even for m=1: psirow.py). Exact construction: trig-interpolate
        # in phi (exact on the uniform phi grid), resample on a fine UNIFORM theta grid, apply |m|, sample back.
        self.Lam=self._lam_exact()
        self._ms=ms; self._E=E
        return self


    def _th_of_phi(self, p): return p - self.a*np.sin(p)
    def _dth_dphi(self, p): return 1.0 - self.a*np.cos(p)

    def _lam_exact(self, Mf=4096):
        Nt=self.Nt
        thf=2*np.pi*np.arange(Mf)/Mf
        # phi(theta) on the fine grid: invert theta = th(phi) by Newton using the object's own map
        phif=thf.copy()
        for _ in range(60):
            f=self._th_of_phi(phif)-thf; f=(f+np.pi)%(2*np.pi)-np.pi
            phif=phif-f/self._dth_dphi(phif)
        kk=np.fft.fftfreq(Nt,d=1.0/Nt)
        if Nt%2==0: kk=kk.copy()
        phi_j=2*np.pi*np.arange(Nt)/Nt
        # trig interpolation matrix in phi (Nt samples -> phif), Nyquist mode split symmetrically
        F=np.fft.fft(np.eye(Nt),axis=0)/Nt
        W=np.exp(1j*np.outer(phif,kk))
        if Nt%2==0:
            ny=np.argmax(np.abs(kk)==Nt//2); W[:,ny]=np.cos(Nt//2*phif)
        P=np.real(W@F)                                          # (Mf, Nt)
        mf=np.fft.fftfreq(Mf,d=1.0/Mf)
        A=np.real(np.fft.ifft(np.abs(mf)[:,None]*np.fft.fft(P,axis=0),axis=0))   # |m| on fine uniform theta
        # sample back at theta_j: find fine-grid trig poly values at theta_j (exact evaluation via DFT)
        Ah=np.fft.fft(A,axis=0)/Mf
        S=np.real(np.exp(1j*np.outer(self.th,mf)))
        return np.real(np.exp(1j*np.outer(self.th,mf))@Ah)

    def border(self):
        Nt=self.Nt; z0=self.lam*self.Rn; k=self._ms
        sm=np.zeros(Nt,complex)
        for i,m in enumerate(k):
            am=abs(int(m))
            if am==0: continue
            f=lambda u: u**(-am)*kve(1.0,z0*u)*ive(am,z0*u)
            v1,_=quad(f,1.0,1.0+80.0/am,limit=400,epsabs=0,epsrel=1e-11)
            v2,_=quad(f,1.0+80.0/am,200.0,limit=400,epsabs=0,epsrel=1e-9)
            sm[i]=(1j*m/(2*np.pi*self.nu))*(v1+v2+(1.0/(2*z0))*200.0**(-am)/am)
        self.s_src=np.real(self._E@sm)                            # evaluated on theta(phi)
        return self

    def assemble(self, U1, U2, Om0r, Om0t, couple=True):
        nu,lam,le=self.nu,self.lam,self.lam_e
        Nr,Nt,h,dp=self.Nr,self.Nt,self.dxi,self.dphi
        gp,gph=self.gp,self.gph
        c,s=np.cos(self.T),np.sin(self.T)
        Ur= U1*c+U2*s; Ut=-U1*s+U2*c
        rows=[];cols=[];vals=[]
        A=lambda a,b,v:(rows.append(a),cols.append(b),vals.append(v))
        for i in range(Nr):
            for j in range(Nt):
                ri=self.r[i]
                # conservative d_thth on the wake map: (1/g'_j dphi^2)[ (f_{j+1}-f_j)/g'_{j+1/2}
                #                                                     - (f_j-f_{j-1})/g'_{j-1/2} ]
                wp = 1.0/(gp[j]*dp*dp*gph[j]); wm = 1.0/(gp[j]*dp*dp*gph[j-1])
                wd = 1.0/(2*dp*gp[j])                       # d_th = (1/g') d_phi
                if i==0:
                    A(self.P(i,j),self.P(i,j),1.0)
                    A(self.O(i,j),self.O(i,j),1.0); A(self.O(i,j),self.O(1,j),0.5*np.exp(2*h))  # Woods with r^2=e^{2h} (D2)
                    A(self.O(i,j),self.P(1,j),3.0/h**2)
                elif i==Nr-1:
                    A(self.P(i,j),self.P(i,j),3/(2*h)); A(self.P(i,j),self.P(i-1,j),-4/(2*h))
                    A(self.P(i,j),self.P(i-2,j),1/(2*h))
                    for jj in range(Nt):
                        if abs(self.Lam[j,jj])>1e-14: A(self.P(i,j),self.P(i,jj),self.Lam[j,jj])
                    A(self.P(i,j),2*self.n,-self.Rn*self.s_src[j])
                    if not getattr(self,'fix',True):
                        ch=self.chi[j]
                        A(self.O(i,j),self.O(i,j),ch*(3/(2*h)-self.q2[j])+(1.0-ch))
                        A(self.O(i,j),self.O(i-1,j),-ch*4/(2*h)); A(self.O(i,j),self.O(i-2,j),ch*1/(2*h))
                        for jj in range(Nt):
                            cc=np.sin(self.th[j])*self.Dth[j,jj]+(self.j2/(2*self.z))*self.D2th[j,jj]
                            if abs(cc)>1e-14: A(self.O(i,j),self.O(i,jj),-ch*cc)
                    else:
                        rs=self.rs[j]
                        A(self.O(i,j),self.O(i,j),rs*(3/(2*h)-self.q2[j]))
                        A(self.O(i,j),self.O(i-1,j),-rs*4/(2*h)); A(self.O(i,j),self.O(i-2,j),rs*1/(2*h))
                        for jj in range(Nt):
                            cc=self.tsin[j]*self.Dth[j,jj]+(self.j2/(2*self.z))*self.D2th[j,jj]
                            if abs(cc)>1e-14: A(self.O(i,j),self.O(i,jj),-rs*cc)
                else:
                    A(self.P(i,j),self.P(i-1,j),1/h**2); A(self.P(i,j),self.P(i+1,j),1/h**2)
                    A(self.P(i,j),self.P(i,j),-2/h**2-(wp+wm))
                    A(self.P(i,j),self.P(i,j-1),wm); A(self.P(i,j),self.P(i,j+1),wp)
                    A(self.P(i,j),self.O(i,j),ri*ri)
                    A(self.O(i,j),self.O(i-1,j),nu/(ri*ri*h**2) + Ur[i,j]/(ri*2*h))
                    A(self.O(i,j),self.O(i+1,j),nu/(ri*ri*h**2) - Ur[i,j]/(ri*2*h))
                    A(self.O(i,j),self.O(i,j),-2*nu/(ri*ri*h**2)-nu*(wp+wm)/(ri*ri)-le)
                    A(self.O(i,j),self.O(i,j-1),nu*wm/(ri*ri) + Ut[i,j]*wd/ri)
                    A(self.O(i,j),self.O(i,j+1),nu*wp/(ri*ri) - Ut[i,j]*wd/ri)
                    if couple:
                        aa=-Om0r[i,j]/ri; bb=Om0t[i,j]/ri
                        A(self.O(i,j),self.P(i,j-1),-aa*wd); A(self.O(i,j),self.P(i,j+1),aa*wd)
                        A(self.O(i,j),self.P(i-1,j),-bb/(ri*2*h)); A(self.O(i,j),self.P(i+1,j),bb/(ri*2*h))
        A(2*self.n,2*self.n,1.0)
        for j in range(Nt):
            w=-nu*np.sin(self.th[j])*gp[j]*dp            # closed_int f dth = int f g' dphi
            A(2*self.n,self.O(0,j),w*(-3/(2*h)-1.0))
            A(2*self.n,self.O(1,j),w*( 4/(2*h)))
            A(2*self.n,self.O(2,j),w*(-1/(2*h)))
        N2=2*self.n+1
        return sp.csr_matrix((vals,(rows,cols)),shape=(N2,N2),dtype=complex)
