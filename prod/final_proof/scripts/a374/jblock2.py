"""374 block assembly v2: Jacobian of annulus_fast's F by explicit linearised products (no residual re-evaluation).
Linear response at harmonic k to an atom delta at harmonic k' (+ conj mirror at -k'):
  dR_k = d_{kk'}(ik Om z_a - nu Lap z_a) + sum over pairs [ur_a Zbar1 + (ut_a/r) dth Zbar + Urbar z1_a + (Utbar/r) dth z_a]_{k}
Everything projected on TQ at each Gauss point by GEMMs; columns = sum_q radial weight x atom-response."""
import numpy as np
from math import comb
def assemble(g, x):
    K, Nr, Nb, NT, rq, IQ, BQ, TQ, wq, Om, nu, UC, a = (g[n] for n in 'K Nr Nb NT rq IQ BQ TQ wq Om nu UC a'.split())
    N = 2*(K+1)*Nr*Nb; Ak = x.view(complex).reshape(K+1, Nr, Nb)
    mfr = np.fft.fftfreq(NT, 1/NT)
    Dt = lambda f, p: np.fft.ifft((1j*mfr)**p*np.fft.fft(f, axis=-1), axis=-1)
    sm = [np.stack([np.exp(1j*k*Om/UC*(g['rn']-a))[:, None]*(g['DpK'][k][q] @ Ak[k]) for k in range(K+1)]) for q in range(5)]
    Rad = [[IQ @ np.linalg.matrix_power(g['D'] + (-1j*kp*Om/UC)*np.eye(Nr), q) for q in range(5)] for kp in range(K+1)]
    def flds(p, r):     # p: list d=0..4 arrays (..., NT) -> ur, ut, z, z1, dthz, lap
        p0, p1, p2, p3, p4 = p
        ur = Dt(p0, 1)/r; ut = -p1
        z = -(p2 + p1/r + Dt(p0, 2)/r**2)
        z1 = -(p3 + p2/r - p1/r**2 + Dt(p1, 2)/r**2 - 2*Dt(p0, 2)/r**3)
        z2 = -(p4 + p3/r - 2*p2/r**2 + 2*p1/r**3 + Dt(p2, 2)/r**2 - 4*Dt(p1, 2)/r**3 + 6*Dt(p0, 2)/r**4)
        return ur, ut, z, z1, Dt(z, 1), z2 + z1/r + Dt(z, 2)/r**2
    blocks = []
    for iq, r in enumerate(rq):
        ph = np.exp(-1j*np.arange(K+1)*Om/UC*(r-a))[:, None]
        loc = [ph*np.tensordot(sm[q], IQ[iq], axes=([1], [0])) for q in range(5)]
        Pk = [sum(comb(d, q)*(loc[q] @ BQ[iq][d-q]) for q in range(d+1)) for d in range(5)]       # (K+1, NT)
        full = [np.concatenate([np.conj(P_[1:][::-1]), P_], 0) for P_ in Pk]                       # (2K+1, NT)
        for d in range(5): full[d][K] = full[d][K] + g['BASEQ'][iq][d]
        Ur, Ut, Z, Z1, ZT, _ = flds(full, r)                                                     # totals per harmonic
        get = lambda F_, k: F_[k+K] if -K <= k <= K else np.zeros(NT)
        Tw = TQ[iq]*np.sqrt(2*np.pi/NT*wq[iq])          # rows: (Tw @ R)
        Jq = np.zeros(((K+1)*Nb, N), complex)                  # complex rows, real columns
        for kp in range(K+1):
            phk = np.exp(-1j*kp*Om/UC*(r-a))
            for q in range(5):
                A = [comb(d, q)*phk*BQ[iq][d-q] if d >= q else np.zeros_like(BQ[iq][0]) for d in range(5)]
                ur, ut, z, z1, zt, lap = flds(A, r)                                              # (Nb, NT) each
                Ac = [np.conj(v_) for v_ in (ur, ut, z, z1, zt, lap)]
                for part in (1.0, 1j):
                    blk = np.zeros(((K+1), Nb, Nb), complex); blm = np.zeros(((K+1), Nb, Nb), complex)
                    for k in range(K+1):
                        acc = np.zeros((Nb, NT), complex); accm = np.zeros((Nb, NT), complex)
                        if k == kp:
                            acc += part*(1j*k*Om*z - nu*lap)
                        km = k - kp               # atom at +kp
                        acc += part*(ur*get(Z1, km) + (ut/r)*get(ZT, km) + get(Ur, km)*z1 + (get(Ut, km)/r)*zt)
                        if kp > 0:                # mirror atom at -kp: conj(part*A)
                            kq = k + kp; cp = np.conj(part)
                            accm += cp*(Ac[0]*get(Z1, kq) + (Ac[1]/r)*get(ZT, kq) + get(Ur, kq)*Ac[3] + (get(Ut, kq)/r)*Ac[4])
                            if k == -kp: pass
                        if kp == 0 and k == 0 and False: pass
                        blk[k] = acc @ Tw.T; blm[k] = accm @ Tw.T
                    pi = 0 if part == 1.0 else 1
                    W = Rad[kp][q][iq]                # (Nr,) complex radial weights
                    for k in range(K+1):
                        Bt = blk[k].T; Bm = blm[k].T
                        for j in range(Nr):
                            cols = 2*((kp*Nr + j)*Nb + np.arange(Nb)) + pi
                            Jq[k*Nb:(k+1)*Nb, cols] += W[j]*Bt + np.conj(W[j])*Bm
        blocks.append(Jq)
    Jc = np.vstack(blocks)                             # complex rows
    return np.stack([Jc.real, Jc.imag], 1).reshape(-1, N)  # interleave re/im rows = .view(float) layout
