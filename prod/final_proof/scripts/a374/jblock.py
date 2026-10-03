"""374 block assembly: exact Jacobian of annulus_fast's F by per-quadrature-point atom responses.
J[(rq rows), (k', node j, c, re/im)] = sum_q resp[iq][k', q, c, re/im] * Wr[k'][q][iq, j],  Wr = e^{ph(rq-a)} IQ (D+ph)^q.
resp = exact linear response of the projected residual at rq to the angular atom (q, c) of harmonic k' (central difference, exact
for quadratic F).  Cost ~ Nq * (K+1)*5*Nb batched residuals at ONE radius each (vs N full residuals)."""
import numpy as np
from math import comb
def assemble(g, x):
    K, Nr, Nb, NT, rq, IQ, BQ, TQ, wq, Om, nu, UC, a = (g[n] for n in 'K Nr Nb NT rq IQ BQ TQ wq Om nu UC a'.split())
    hres_b, Dfull = g['hres_b'], g['D']
    N = 2*(K+1)*Nr*Nb; Ak = x.view(complex).reshape(K+1, Nr, Nb)
    sm = [np.stack([np.exp(1j*k*Om/UC*(g['rn']-a))[:, None]*(g['DpK'][k][q] @ Ak[k]) for k in range(K+1)]) for q in range(5)]
    def full_(v_):
        B_ = v_.shape[0]; fl = np.zeros((B_, 2*K+1, NT), complex); fl[:, K:] = v_; fl[:, :K] = np.conj(v_[:, 1:][:, ::-1]); return fl
    nrow_q = (K+1)*Nb*2                         # real rows per quadrature point (complex (K+1)*Nb -> view float)
    rowsJ = []
    for iq, r in enumerate(rq):
        ph = np.exp(-1j*np.arange(K+1)*Om/UC*(r-a))[:, None]
        loc = [ph*np.tensordot(sm[q], IQ[iq], axes=([1], [0])) for q in range(5)]          # (K+1, Nb)
        Pbar = [full_((sum(comb(d, q)*(loc[q] @ BQ[iq][d-q]) for q in range(d+1)))[None]) for d in range(5)]
        # atoms: (k', q, c, part) -> delta psi_d (only slot k' and its mirror)
        nat = (K+1)*5*Nb*2
        dP = [np.zeros((nat, 2*K+1, NT), complex) for _ in range(5)]
        idx = 0; meta = []
        for kp in range(K+1):
            phk = np.exp(-1j*kp*Om/UC*(r-a))
            for q in range(5):
                for part in (1.0, 1j):
                    for d in range(q, 5):
                        A_ = comb(d, q)*phk*part*BQ[iq][d-q]                      # (Nb, NT)
                        dP[d][idx:idx+Nb, K+kp] = A_
                        if kp > 0: dP[d][idx:idx+Nb, K-kp] = np.conj(A_)
                    meta.append((kp, q, part, idx)); idx += Nb
        base = g['BASEQ'][iq]
        Rp = hres_b.residual_b([Pbar[d] + dP[d] for d in range(5)], r, K, Om, nu, NT, base=base)
        Rm = hres_b.residual_b([Pbar[d] - dP[d] for d in range(5)], r, K, Om, nu, NT, base=base)
        resp = ((Rp - Rm)/2)[:, K:] @ TQ[iq].T*np.sqrt(2*np.pi/NT*wq[iq])            # (nat, K+1, Nb) complex rows
        respf = resp.reshape(nat, -1).view(float)                                     # (nat, nrow_q)
        Jq = np.zeros((nrow_q, N))
        for (kp, q, part, i0) in meta:
            Wr = IQ[iq] @ np.linalg.matrix_power(g['D'] + (-1j*kp*Om/UC)*np.eye(Nr), q)   # (Nr,) radial weights
            # column layout of x: view(complex) reshape (K+1,Nr,Nb) -> real index 2*((kp*Nr + j)*Nb + c) + (0 re | 1 im)
            pi = 0 if part == 1.0 else 1
            for j in range(Nr):
                cols = 2*((kp*Nr + j)*Nb + np.arange(Nb)) + pi
                # response is linear in the complex radial weight w: real column gets Re/Im mixing
                w = Wr[j]
                # delta Ahat (real unit in part) -> smooth derivative-q coefficient = w * part ; atom used part already
                # so contribution = Re/Im-linear map: resp(atom with part) scaled by complex w -> need resp of (w*part):
                # w*part = Re(w)*part + Im(w)*(1j*part)
                Rpart = respf[i0:i0+Nb]
                other = [m for m in meta if m[0] == kp and m[1] == q and m[2] == (1j if part == 1.0 else 1.0)][0][3]
                Rother = respf[other:other+Nb]
                sgn = 1.0 if part == 1.0 else -1.0      # 1j*(1j) = -1 -> for part=1j, Im(w)*(1j*1j) = -Im(w)*1
                Jq[:, cols] += (w.real*Rpart + (w.imag*(Rother if part == 1.0 else -Rother))).T
        rowsJ.append(Jq)
    return np.vstack(rowsJ)
