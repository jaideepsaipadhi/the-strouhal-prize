"""h4_mellin_arb.py -- 202: arb certification of ||Delta^{-1} curl div|| on L^2(|x|) (beta=1/2) = sup_tau ||A(tau)||.
A(tau)_{m',(c,m)} = s_c(m'-m) * C(lam,m)/C(lam,m'),  lam=-3/2+i tau,  shifts 0,+-2 (see 188 / h4_riesz.py).
Gamma ratios are EXACT rationals:  C(m)/C(m+2) = -(m-lam)/(m+lam+2) (m>=0),  C(-m)=C(m) in |m|,  C(2)/C(0) = (lam+2)/lam.
Proof structure (202): IMS split in m (ramp [M,M+Dl]); low part: float SVD + arb banded LDL* certificate on a tau grid with
rigorous Lipschitz constant; high-m and |tau|>=T parts analytic.  Usage: python3 h4_mellin_arb.py [M Dl T target]"""
import sys, numpy as np
from flint import arb, acb, ctx
ctx.prec = 80
M = int(sys.argv[1]) if len(sys.argv) > 1 else 20; Dl = int(sys.argv[2]) if len(sys.argv) > 2 else 200
T = float(sys.argv[3]) if len(sys.argv) > 3 else 3.2; TARGET = float(sys.argv[4]) if len(sys.argv) > 4 else 1.6990
L = M + Dl                                   # low input support |m| <= L
x11 = {0: .5, 2: .25, -2: .25}; x22 = {0: .5, 2: -.25, -2: -.25}; x12 = {2: -.25j, -2: .25j}
comps = [{s: -c for s, c in x12.items()}, {s: -c for s, c in x22.items()}, x11, x12]

def ratio(lam, m, mp, one, mk):
    """C(lam,m)/C(lam,mp), |m-mp| in {0,2}; generic arithmetic (arb acb or complex)."""
    a, b = abs(m), abs(mp)
    if a == b: return one
    if a + 2 == b:                        # C(a)/C(a+2)
        return -(a - lam) / (a + lam + 2)      # a=0,b=2 (crossing 0 -> +-2) gives lam/(lam+2), same formula
    return 1 / ratio(lam, mp, m, one, mk)

def check_crossing():   # a=0 -> b=2: C(0)/C(2) = -(0-lam)/(0+lam+2) = lam/(lam+2): same formula, consistent
    lam = complex(-1.5, .7)
    assert abs(-(0 - lam) / (0 + lam + 2) - lam / (lam + 2)) < 1e-15
check_crossing()

def build(tau, arbmode=False):
    """returns dict out_m -> list of (col, value) ; cols = (c, m) with |m| <= L."""
    if arbmode:
        lam = acb(arb(-1.5), arb(tau)); one = acb(1)
        coef = lambda z: acb(z.real, z.imag)
    else:
        lam = complex(-1.5, tau); one = 1.0; coef = lambda z: complex(z)
    rows = {}
    for ci, mult in enumerate(comps):
        for m in range(-L, L + 1):
            for sh, c in mult.items():
                mp = m + sh
                rows.setdefault(mp, []).append(((ci, m), coef(c) * ratio(lam, m, mp, one, None)))
    return rows

outs = list(range(-L - 2, L + 3)); ncol = 4 * (2 * L + 1)
def dense(tau):
    rows = build(tau); A = np.zeros((len(outs), ncol), complex)
    for mp, lst in rows.items():
        for (ci, m), v in lst: A[mp + L + 2, ci * (2 * L + 1) + m + L] += v
    return A

def certify(tau, mu):
    """rigorous: lambda_max(A P_L A^*) < mu  via Hermitian banded LDL* of mu I - K per parity, in arb."""
    rows = build(tau, True)
    for par in (0, 1):
        idx = [m for m in outs if (m - par) % 2 == 0]
        # K(m1,m2) = sum_col A(m1,col) conj A(m2,col), |m1-m2|<=4
        rd = {m: {} for m in idx}
        for m in idx:
            for col, v in rows.get(m, []): rd[m][col] = rd[m].get(col, acb(0)) + v
        n = len(idx); Kb = {}
        for i in range(n):
            for j in range(i, min(n, i + 3)):
                s = acb(0); r2 = rd[idx[j]]
                for col, v in rd[idx[i]].items():
                    if col in r2: s += v * r2[col].conjugate()
                Kb[(i, j)] = s
        # LDL*: B = mu I - K, bandwidth 2
        Lf = {}; D = []
        for i in range(n):
            for j in range(max(0, i - 2), i):
                s = -Kb[(j, i)].conjugate()
                for k in range(max(0, i - 2), j):
                    s -= Lf[(i, k)] * D[k] * Lf[(j, k)].conjugate()
                Lf[(i, j)] = s / D[j]
            d = acb(mu) - Kb[(i, i)]
            for k in range(max(0, i - 2), i): d -= Lf[(i, k)] * D[k] * Lf[(i, k)].conjugate()
            if not (d.real > 0): return False
            D.append(acb(d.real))
    return True

def lipschitz():
    """rigorous Schur bound of |dA/dtau| (tau-uniform: |d ratio/dlam| maximal at tau=0), on P_L."""
    lam = acb(arb(-1.5), arb(0)); rows = {}; cols = {}
    for ci, mult in enumerate(comps):
        for m in range(-L, L + 1):
            for sh, c in mult.items():
                mp = m + sh; a, b = abs(m), abs(mp)
                if a == b: d = arb(0)
                elif a + 2 == b: d = abs(2 * a + 2) / abs(a + lam + 2) ** 2            # d/dlam of -(a-lam)/(a+lam+2)
                else: d = abs(2 * b + 2) / abs(b - lam) ** 2                          # d/dlam of -(b+lam+2)/(b-lam)
                v = arb(abs(c)) * d
                rows[mp] = rows.get(mp, arb(0)) + v; cols[(ci, m)] = cols.get((ci, m), arb(0)) + v
    R = max(rows.values(), key=lambda z: z.upper()); C = max(cols.values(), key=lambda z: z.upper())
    return (R * C).sqrt()

if __name__ == "__main__":
    import time; t0 = time.time()
    Lip = lipschitz(); Lipu = float(Lip.upper()) * (1 + 1e-12)
    print(f"M={M} Dl={Dl} L={L} T={T} target={TARGET}  Lip(A)<= {Lipu:.6f}")
    # analytic pieces
    epsM = 1 / (M - 1.5); NH = 1 + epsM
    ims = 0.5 * (2 * np.pi / Dl) ** 2 * 3 * (1 + 1 / (M - 7.5)) * (1 + 1 / (M - 5.5))
    Ntau = 1 + 2 / T
    print(f"N_H(|m|>=M) <= {NH:.6f}; |tau|>=T: ||A|| <= {Ntau:.6f}; IMS error <= {ims:.3e}")
    # tau -> -tau symmetry (202 §2): conj A(tau) = R A(-tau) R, R = reflection m -> -m; so cover [0, T]
    A0 = dense(0.0); s0 = float(np.sqrt(np.linalg.eigvalsh(A0 @ A0.conj().T)[-1]))
    assert not certify(0.0, (s0 - 1e-6) ** 2), 'certificate must reject mu below lambda_max'
    tau = 0.0; npts = 0; worst = (0, None)
    while tau < T:
        A = dense(tau); s = float(np.sqrt(np.linalg.eigvalsh(A @ A.conj().T)[-1]))
        mu = (s + 2e-9) ** 2
        assert certify(tau, mu), tau
        sc = np.sqrt(mu)
        if sc > worst[0]: worst = (sc, tau)
        h = (TARGET - sc) / Lipu
        assert h > 1e-7, (tau, sc)
        npts += 1
        if npts % 20 == 0: print(f'  node {npts} tau={tau:.4f} s={sc:.6f}', flush=True)
        tau = tau + h * 0.999   # [tau_k, tau_k + h] covered by node k; next node sits inside it
    print(f"grid points {npts}; max certified ||A P_L|| at nodes {worst[0]:.8f} (tau={worst[1]:.4g}); N_L <= {TARGET}")
    B = max(TARGET, NH); tot = np.sqrt(B ** 2 + ims)
    print(f"||T|| <= max( sqrt({B}^2 + {ims:.3e}) , {Ntau:.4f} ) = {max(tot, Ntau):.6f}   ({time.time()-t0:.0f}s)")
