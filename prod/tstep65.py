"""tstep65.py -- seed for the Re=65 periodic orbit by TIME INTEGRATION to the attractor.

Why: Newton on the periodic system from the transferred Re=50 FD orbit (|R| ~ 8e3) leaves the basin after one step and
the time-mean block preconditioner then stalls GMRES (measured: rel 0.18 -> 0.75 at the 367-step cap). At Re=65 the
shedding orbit is an ATTRACTOR (supercritical Hopf), so integrating forward in time converges to it with no linear
solve beyond one constant LU. The resulting one-period Fourier projection is a seed deep inside Newton's basin.

Discretisation: the SAME spatial operators and wall rows as spec_core.Spec.resid (physical frame).  Outer ring rows:
the k=0 (steady) forms -- psi: Dxi psi + Lam psi = fs(D);  omega: the Oseen ring row at lambda_e = 0.  The
k-dependence of the ring symbol and the wake closure are frequency-domain (non-local in time), so they are NOT in the
time stepper; Newton restores them (the seed differs from x-bar only through those ring rows).
Time: IMEX BDF2 -- diffusion, Poisson and all boundary rows implicit (one constant matrix, LU once), advection by
second-order extrapolation. Advection is the plain pseudo-spectral product (aliasing is irrelevant for a seed).

API:  seed(S, psi0, om0, D0, Re, dt, ...) -> x (packed for S, with Om and D from the attractor), info dict
"""
import numpy as np, scipy.linalg as sla, time


class Stepper:
    def __init__(self, S, Re, dt):
        self.S, self.Re, self.dt, self.nu = S, Re, dt, 2.0/Re
        q2, tsin, rs, cc = S.symbol(Re, 0.0 + 0.0j)
        self.q2, self.tsin, self.rs = np.real(q2), np.real(tsin), np.real(rs)
        self.Rm = np.real(S.ring_m(cc))   # exactly real at lambda_e = 0 (checked: imag parts 0.0)
        self.fs0 = S.Rn*(np.sin(S.thL) + S.Lam @ np.sin(S.thL)); self.ss = S.ssrc(Re)
        self.wgt = np.sin(S.th0)*S.Th[0]*S.dphi
        n = S.Nx*S.Np; self.n = n
        t0 = time.time()
        A = np.zeros((2*n, 2*n))
        B = 1024
        for c0 in range(0, 2*n, B):
            c1 = min(2*n, c0+B); E = np.zeros((c1-c0, 2*n)); E[np.arange(c1-c0), np.arange(c0, c1)] = 1.0
            A[:, c0:c1] = self.lop(E[:, :n].reshape(-1, S.Nx, S.Np), E[:, n:].reshape(-1, S.Nx, S.Np)).T
        self.A = A
        self.lu = sla.lu_factor(self.A, check_finite=False)
        self.tbuild = time.time() - t0

    def lop(self, psi, om):
        """implicit linear rows, batched over the leading axis; returns (B, 2n) complex-safe real."""
        S, nu = self.S, self.nu; a0 = 1.5/self.dt
        psx = S.Dxt(psi); pst = S.Dth(psi); omx = S.Dxt(om); omt = S.Dth(om)
        G = S.Dxt(psx) + S.Dth(pst) + S.E2*om
        F = a0*om - nu*(S.Dxt(omx) + S.Dth(omt))/S.E2
        G[:, 0, :] = psi[:, 0, :]
        F[:, 0, :] = psx[:, 0, :]
        G[:, -1, :] = psx[:, -1, :] + psi[:, -1, :] @ S.Lam.T
        w = om[:, -1, :]
        F[:, -1, :] = self.rs*(omx[:, -1, :] - self.q2*w - self.tsin*(w @ S.DthL.T) - w @ self.Rm.T)
        return np.concatenate([G.reshape(len(G), -1), F.reshape(len(F), -1)], axis=1)

    def adv(self, psi, om):
        S = self.S; psi, om = psi[None], om[None]
        return ((self._dp(S.Dth(psi)[0], S.Dxt(om)[0]) - self._dp(S.Dxt(psi)[0], S.Dth(om)[0]))/S.E2[0])

    def _dp(self, a, b):
        """product dealiased in phi by the 3/2 rule (exact trig interpolation to Npp points and back)."""
        S = self.S; Np, Npp = S.Np, S.Npp
        def up(f):
            H = np.fft.fft(f, axis=-1); P = np.zeros(f.shape[:-1] + (Npp,), complex)
            k = S.kp; P[..., k % Npp] = H; return np.real(np.fft.ifft(P, axis=-1))*(Npp/Np)
        H = np.fft.fft(up(a)*up(b), axis=-1)*(Np/Npp)
        return np.real(np.fft.ifft(H[..., S.kp % Npp], axis=-1))

    def drag(self, om):
        S = self.S; omx = S.Dxt(om[None])[0]
        return self.nu*np.sum((omx[0] - om[0])*self.wgt)

    def step(self, om_n, om_m, adv_n, adv_m, D):
        S = self.S; n = self.n
        rG = np.zeros((S.Nx, S.Np)); rF = (4*om_n - om_m)/(2*self.dt) - (2*adv_n - adv_m)
        rF[0] = 0.0; rF[-1] = 0.0
        rG[-1] = self.fs0 + S.Rn*self.ss*D
        y = sla.lu_solve(self.lu, np.concatenate([rG.ravel(), rF.ravel()]), check_finite=False)
        return y[:n].reshape(S.Nx, S.Np), y[n:].reshape(S.Nx, S.Np)


def _probe(S, psi):
    """shedding signal: stream function on the wake centreline (theta = 0) at r ~ 3. The steady wake has psi = 0 there
    (psi is odd in y), so this is pure shedding (measured std 0.43, clean peak near Om)."""
    i = int(np.argmin(np.abs(S.xi - np.log(3.0))))
    j = int(np.argmin(np.abs(np.angle(np.exp(1j*S.thL)))))
    return psi[i, j]


def seed(S, psi0, om0, D0, Re, dt=0.01, tmax=3000.0, per_tol=5e-3, log=print, ckpt=None, ckpt_every=20.0,
         D_every=60.0, D_relax=0.5, D_tol=1e-2, hyst=0.2, nper=7, nproj=3):
    """Integrate to the attractor; return the Fourier projection (averaged over nproj periods) packed for S.
    v5.2 (three corrections):
      * DRAG CONSISTENCY: the ring source uses the drag D. It is updated every D_every time units to
        D <- D + D_relax*(mean drag over that window - D). Continuous feedback was unstable (fast loop); a window of
        ~4 periods with relaxation 1/2 is a slow, contracting fixed-point iteration for D.
      * ROBUST PERIOD: an up-crossing only counts after the signal has gone below -hyst*A (A = its max |value| over the
        last 30 time units), so small wiggles near zero cannot create spurious crossings; period = median of the last
        nper crossing intervals, spread = ptp of the last 5 intervals / median.
      * Stop when spread < per_tol AND the drag has converged (|D - window mean|/D < D_tol) after >= 2 updates;
        at tmax use the current median period. Projection averaged over nproj periods (less leftover transient).
    ckpt: .npz checkpoint every ckpt_every time units; resumed if present (v5.1 checkpoints accepted: crossing list
    discarded because the old detector could record spurious crossings)."""
    import os, collections
    st = Stepper(S, Re, dt)
    log("tstep: N=%d Np=%d dt=%g  LU of %d x %d built in %.1fs" % (S.N, S.Np, dt, 2*st.n, 2*st.n, st.tbuild))
    psi, om = psi0.copy(), om0.copy(); om_m = om.copy()
    a_n = st.adv(psi, om); a_m = a_n.copy(); D = D0
    t = 0.0; ups = []; nupd_done = 0; t_last_D = 0.0
    if ckpt is not None and os.path.exists(ckpt):
        c = np.load(ckpt)
        if float(c['dt']) == dt and c['psi'].shape == psi.shape:
            psi, om, om_m, a_n, a_m = c['psi'], c['om'], c['om_m'], c['a_n'], c['a_m']
            t = float(c['t']); D = float(c['D'])
            if 'ver' in c.files and int(c['ver']) >= 52:
                ups = list(c['ups']); nupd_done = int(c['nupd']); t_last_D = float(c['t_last_D'])
            else:
                t_last_D = t
            log("tstep: RESUMED from %s at t=%.1f  D=%.6f  (%d crossings kept, %d drag updates so far)"
                % (ckpt, t, D, len(ups), nupd_done))
    t0 = time.time(); nstep = 0; next_ck = t + ckpt_every
    win = collections.deque(maxlen=int(round(30.0/dt)))                 # recent probe values (amplitude estimate)
    armed = False; sig_prev = _probe(S, psi); Dsum = 0.0; Dn = 0
    Tper = None; spread = np.inf; Dwin_mean = np.nan
    while t < tmax:
        if ckpt is not None and t >= next_ck:
            np.savez(ckpt + '.tmp.npz', psi=psi, om=om, om_m=om_m, a_n=a_n, a_m=a_m, t=t, ups=np.array(ups), D=D, dt=dt,
                     ver=52, nupd=nupd_done, t_last_D=t_last_D)
            os.replace(ckpt + '.tmp.npz', ckpt); next_ck = t + ckpt_every
        psi_new, om_new = st.step(om, om_m, a_n, a_m, D)
        if not np.all(np.isfinite(om_new)): raise FloatingPointError("tstep blew up at t=%.2f: reduce dt" % t)
        om_m, om = om, om_new; psi = psi_new; a_m, a_n = a_n, st.adv(psi, om); t += dt; nstep += 1
        Dsum += st.drag(om); Dn += 1
        if t - t_last_D >= D_every:                                     # slow relaxed drag update
            Dwin_mean = Dsum/Dn; Dold = D; D = D + D_relax*(Dwin_mean - D)
            nupd_done += 1; t_last_D = t; Dsum = 0.0; Dn = 0
            log("   t=%8.1f  drag update #%d: window mean %.6f, ring D %.6f -> %.6f" % (t, nupd_done, Dwin_mean, Dold, D))
        sig = _probe(S, psi); win.append(sig)
        A = max(abs(max(win)), abs(min(win))) if len(win) > win.maxlen//2 else 0.0
        if A > 0 and sig < -hyst*A: armed = True
        if armed and sig_prev < 0 <= sig:
            ups.append(t - dt*sig/(sig - sig_prev)); armed = False
            if len(ups) >= 6:
                P = np.diff(ups[-(nper+1):]); Tm = float(np.median(P)); spread = np.ptp(P[-5:])/Tm
                dconv = abs(D - Dwin_mean)/D if nupd_done >= 2 else np.inf
                log("   t=%8.1f  period(median of %d)=%.6f  St=%.4f  spread=%.1e  amp=%.3e  D=%.5f  (%.0f steps/s)"
                    % (t, len(P), Tm, 2/Tm, spread, A, D, nstep/(time.time()-t0)))
                if spread < per_tol and dconv < D_tol:
                    Tper = Tm; break
        sig_prev = sig
    if Tper is None:
        if len(ups) < 3: raise RuntimeError("tstep: fewer than 3 clean crossings by t=%.0f" % tmax)
        P = np.diff(ups[-(nper+1):]); Tper = float(np.median(P))
        log("tstep: tmax reached; periods %s -> median %.6f (spread %.1e); Newton finishes the job"
            % (np.round(P, 3), Tper, np.ptp(P)/Tper))
    # projection over nproj periods (exact-period grid; trapezoid = spectral for periodic data)
    NT = S.NT; Om = 2*np.pi/Tper
    nst = int(np.ceil(Tper/dt)); h = Tper/nst
    st2 = Stepper(S, Re, h) if abs(h - dt) > 1e-14 else st
    kt = S.kt
    Ph = np.zeros((NT, S.Nx, S.Np), complex); Oh = np.zeros_like(Ph); Dsum = 0.0
    om_m = om.copy(); a_m = a_n.copy()
    for s in range(nproj*nst):
        ph = np.exp(-1j*kt*Om*(s*h))[:, None, None]
        Ph += ph*psi[None]; Oh += ph*om[None]; Dsum += st2.drag(om)
        psi, om_new = st2.step(om, om_m, a_n, a_m, D)
        om_m, om = om, om_new; a_m, a_n = a_n, st2.adv(psi, om)
    Ph /= nproj*nst; Oh /= nproj*nst; Dm = Dsum/(nproj*nst)
    p = np.real(np.fft.ifft(Ph, axis=0))*NT; o = np.real(np.fft.ifft(Oh, axis=0))*NT
    info = dict(T=Tper, Om=Om, D=Dm, t=t, harm=[float(np.abs(Oh[k]).max()) for k in range(S.K+1)])
    log("tstep: attractor at t=%.1f  Om=%.8f  St=%.6f  mean drag=%.6f (ring D %.6f)  |om_k| %s" %
        (t, Om, Om/np.pi, Dm, D, ' '.join('%.1e' % v for v in info['harm'])))
    return S.pack(p, o, Dm, Om, Re), info
