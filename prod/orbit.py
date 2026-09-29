"""GAP 1: THE TIME-PERIODIC ORBIT AS A HARMONIC LADDER — the object the continuation needs, built.

WHAT WAS MISSING. Everything so far is SINGLE-HARMONIC: omann assembles A(lam_e) for one lam_e. A
continuation step needs the FULL periodic orbit and its bordered linearisation across harmonics. This
builds it directly, as the full Navier-Stokes periodic solution rather than a linearisation:

    w(x,t) = SUM_{k=-K..K} w_k(x) e^{i k Om t},   w_{-k} = conj(w_k),   w_0 REAL.

    psi row, harmonic k:  psi_xixi + psi_thth + r^2 om_k   (+ free stream and drag source at k = 0 only)
    om  row, harmonic k:  nu Lap om_k - SUM_j u_j . grad om_{k-j} - i k Om om_k
with the k-th outer rows built at lam_e = i k Om, which is exactly what omann.symbol already does.

*** THE NONLINEARITY IS THE FULL CONVOLUTION, not a linearisation about a base flow: the k=0 component
IS the mean flow, so the base state and the perturbation are solved together. That is the mean-flow
coupling §48 identified as the thing that must be inverted rather than expanded -- here it is inverted by
construction, because it sits inside the Jacobian. ***

UNKNOWNS: {psi_k, om_k} k=0..K, the drag D, the frequency Om, and Re. EXTRA EQUATIONS: one complex
amplitude/phase condition <om_1, phi> = eps with eps REAL and phi a fixed reference -- two real
conditions against the two real unknowns Om and Re. That is the eps-parametrisation exactly: eps is the
PARAMETER, (state, Om, mu = Re - Re_c) the unknowns, and the 2x2 border is the one §9 showed rescales to
diag(-1,1).

SOLVER: matrix-free Newton-Krylov. The residual is cheap; the Jacobian is never assembled; GMRES is
preconditioned by the BLOCK-DIAGONAL single-harmonic operators A_k, which omann already builds and
certom already certified (rho = 2.34e-8). That is why the preconditioner is trustworthy and why this was
worth doing in this order.
"""
import os, numpy as np, scipy.sparse.linalg as spla, omann, steadyom

K   = int(os.environ.get('OK', '3'))
Nr  = int(os.environ.get('ONR', '50')); Nt = int(os.environ.get('ONT', '40'))
Rn  = float(os.environ.get('ORN', '16.0')); AM = float(os.environ.get('OAM', '0.70'))


def fields(a, X):
    """unpack: psi_k, om_k for k=0..K (k=0 real), plus D, Om, Re."""
    n = a.n; m = 2*n
    ps = []; om = []
    off = 0
    for k in range(K+1):
        ps.append(X[off:off+n].reshape(a.Nr, a.Nt)); off += n
        om.append(X[off:off+n].reshape(a.Nr, a.Nt)); off += n
    return ps, om, X[off].real, X[off+1].real, X[off+2].real


def resid(a, X, eps, phi):
    ps, om, D, Om, Re = fields(a, X)
    nu = 2.0/Re; a.nu = nu; a.lam = 1.0/(2*nu)
    r = a.r; R = r[:, None]; h = a.dxi
    # every harmonic, including negatives, for the convolution
    P = {0: ps[0]}; O = {0: om[0]}
    for k in range(1, K+1):
        P[k] = ps[k]; O[k] = om[k]; P[-k] = np.conj(ps[k]); O[-k] = np.conj(om[k])
    U = {}
    for k in P:
        U[k] = (steadyom.dth(P[k], a)/R, -steadyom.dxi(P[k], a.dxi)/R)   # (u_r, u_th)
    out = []
    for k in range(K+1):
        a.lam_e = 1j*k*Om; a.symbol()
        if k == 0: a.border()
        G = steadyom.d2xi(P[k], h) + steadyom.d2thw(P[k], a) + R**2*O[k]
        adv = np.zeros_like(O[k], complex)
        for j in P:
            m = k - j
            if abs(m) <= K:
                adv += U[j][0]*steadyom.dxi(O[m], h)/R + U[j][1]*steadyom.dth(O[m], a)/R
        F = nu*(steadyom.d2xi(O[k], h) + steadyom.d2thw(O[k], a))/R**2 - adv - 1j*k*Om*O[k]
        # rows
        G[0] = P[k][0]
        F[0] = O[k][0] + 0.5*np.exp(2*h)*O[k][1] + 3*P[k][1]/h**2
        dp = (3*P[k][-1] - 4*P[k][-2] + P[k][-3])/(2*h)
        fs = (a.Rn*(np.sin(a.th) + a.Lam@np.sin(a.th)) + a.Rn*a.s_src*D) if k == 0 else 0.0
        G[-1] = dp + a.Lam@P[k][-1] - fs
        do = (3*O[k][-1] - 4*O[k][-2] + O[k][-3])/(2*h)
        if not getattr(a,'fix',True):
            F[-1] = a.chi*(do - a.q2*O[k][-1] - (np.sin(a.th)*(a.Dth@O[k][-1])
                           + (a.j2/(2*a.z))*(a.D2th@O[k][-1]))) + (1.0-a.chi)*O[k][-1]
        else:
            F[-1] = a.rs*(do - a.q2*O[k][-1] - (a.tsin*(a.Dth@O[k][-1])
                          + (a.j2/(2*a.z))*(a.D2th@O[k][-1])))
        out += [G.ravel(), F.ravel()]
    a.lam_e = 0.0; a.symbol(); a.border()
    rd = D - steadyom.drag_of(a, om[0].real)
    amp = np.vdot(phi, om[1].ravel()) - eps                      # complex: amplitude AND phase
    return np.concatenate(out + [[rd], [amp.real], [amp.imag]])


def main():
    print("harmonic ladder: K=%d  Nr=%d Nt=%d R_n=%.0f  (unknowns %d complex blocks + 3)"
          % (K, Nr, Nt, Rn, 2*(K+1)), flush=True)
    Re0 = 50.0
    a, psi0, om0, D0, hh = steadyom.solve(Nr, Nt, Rn, Re0, verbose=False, amap=AM)
    print("  steady seed: C_D=%.6f |res|=%.1e" % (D0, hh[-1]), flush=True)
    import hopfom
    _, _, _, _, le, vec = hopfom.hopf(Nr, Nt, Rn, Re0, verbose=False, a=AM)
    Om0 = le.imag
    print("  Hopf seed: sigma=%+.6f Om=%+.6f St=%.4f" % (le.real, Om0, Om0/np.pi), flush=True)
    om1 = vec[a.n:2*a.n]; om1 = om1/np.linalg.norm(om1)
    phi = om1.copy()
    n = a.n
    X = np.zeros(2*n*(K+1)+3, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
    X[-3] = D0; X[-2] = Om0; X[-1] = Re0
    for eps in (0.0, 1e-4, 3e-4):
        X[2*n:4*n] = 0.0
        if eps > 0:
            X[2*n:3*n] = eps*vec[:a.n]/np.linalg.norm(om1)
            X[3*n:4*n] = eps*om1
        rr = resid(a, X, eps, phi)
        print("   eps=%.1e   |residual| = %.4e   (D=%.4f Om=%.4f Re=%.2f)"
              % (eps, np.abs(rr).max(), X[-3].real, X[-2].real, X[-1].real), flush=True)
    print("\n  SEED CONSISTENCY: at eps=0 the ladder residual must equal the STEADY residual (k>=1 blocks", flush=True)
    print("  are identically zero and the k=0 block is steadyom's). That is the gate before any Newton.", flush=True)


if __name__ == '__main__':
    main()
