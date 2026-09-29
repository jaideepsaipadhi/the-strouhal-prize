"""Vectorised COO assembly of the D0 advection blocks (replaces the per-node lil_matrix loop).
Returns (Apsi, Aom): sparse n x n matrices such that the advection acting on (dpsi, dom) is Apsi@dpsi + Aom@dom,
matching d0block.d0_advection exactly."""
import numpy as np, scipy.sparse as sp

def adv_fast(g, M, PSIb, OMb, W=16):
    nm = 2*M+1; NR = g.NR; J1 = g.J+1; n = NR*nm
    Npad = 4*M+2; phi = 2*np.pi*np.arange(Npad)/Npad; gp2 = (1-g.a*np.cos(phi))**2
    # W is the retained bandwidth of the BASE STATE. The convolution kernel is spec(gp2 * base), and
    # gp2 = (1 - a cos phi)^2 has Fourier bandwidth 2, so the kernel has bandwidth W+2. Truncating h at
    # W instead of W+2 silently dropped the |h| = W+1, W+2 modes -- the 5e-4 relative, eps-independent
    # discrepancy that made assemble_D0 disagree with the Jacobian of resid even at W = M
    # (IMPLEMENTATION.md §2). Measured at M = 12: rel err 1.9e-1 / 2.8e-2 / 7.1e-16 for h-range
    # W, W+1, W+2. Costs 2 extra diagonals out of 2W+1; nothing else changes.
    mvec = np.arange(-M, M+1); hs = np.arange(-(W+2), W+3)
    def tophys(C):
        # NO np.real HERE. It was correct only because every caller passed the MEAN state, whose spectrum
        # satisfies C_{-m} = conj(C_m) so the transform is real anyway. The coupled assembly feeds this the
        # individual time-harmonics PSI[k], OM[k] (and their conj_harm partners), which are genuinely
        # COMPLEX fields -- C_{-m} != conj(C_m) -- and np.real then silently DISCARDED half the base state.
        # Symptom: every block with base index != 0 wrong by rel ~3e-3 while the k=0 block was exact to
        # 1e-11. Same class of bug as the h-range truncation: a silent assumption inside adv_fast.
        # For a real base the imaginary part is zero, so dropping np.real changes nothing there.
        F = np.zeros((NR, Npad), dtype=complex)
        for j, m in enumerate(mvec): F[:, m % Npad] = C[:, j]
        return np.fft.ifft(F, axis=1)*Npad
    def spec(x):
        C = np.fft.fft(gp2[None, :]*x, axis=1)/Npad
        return C[:, hs % Npad]
    S_psx = spec(tophys(g.dxi(PSIb))); S_psp = spec(tophys(PSIb*(1j*mvec)[None, :]))
    S_omx = spec(tophys(g.dxi(OMb)));  S_omp = spec(tophys(OMb*(1j*mvec)[None, :]))
    mm, hh = np.meshgrid(mvec, hs, indexing='ij'); keep = (mm+hh >= -M) & (mm+hh <= M)
    mk, hk = mm[keep], hh[keep]; rloc = (mk+hk)+M; cloc = mk+M; hidx = hk+(W+2)
    def build(diag_S, diag_fac, coup_S):
        R=[];C=[];V=[]
        for i in range(NR):
            e = i//J1; loc = i % J1; D = g.Dxi[e]; base = e*J1
            R.append(i*nm+rloc); C.append(i*nm+cloc); V.append(diag_S[i][hidx]*diag_fac)
            for j in range(J1):
                if D[loc, j] == 0: continue
                R.append(i*nm+rloc); C.append((base+j)*nm+cloc); V.append(coup_S[i][hidx]*D[loc, j])
        return sp.coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(n, n)).tocsr()
    Aom  = build(S_psx, 1j*mk, -S_psp)      #  psibar_xi dom_phi  - psibar_phi dom_xi
    Apsi = build(-S_omx, 1j*mk, S_omp)      # -ombar_xi dpsi_phi  + ombar_phi dpsi_xi
    return Apsi, Aom
