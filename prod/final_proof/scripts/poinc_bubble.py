"""61 Poincare: rigorous 1-D constant for the (1-s^2)^3 bubble tail of degree > p.
Certifies  sup_{psi in B^{>p}}  int psi^2 w ds / int psi'^2 w ds  <= lam,  w = rho + s  (rho=None: w=1)
where B^{>p} = closure span{(1-s^2)^3 P_n^{(3,3)} : n >= p-5} = {A^3 g : g in span{P_j : j >= p-2}} (relaxed to psi' in span{P_j: j>=p-4}),
A = antiderivative from -1.  Method: exact rational (fmpq) matrices, low/high split with the
Legendre level-1 bound on the high block, Schur complement, PD certified in arb via
float-LDL congruence + Gershgorin.  Usage: python3 poinc_bubble.py
"""
import sys, json, time
import numpy as np
from flint import fmpq, fmpq_mat, arb_mat, arb, ctx
ctx.prec = 256
from scipy.linalg import eigh

def mats(Nmax, rho):
    A = [[fmpq(0)]*Nmax for _ in range(Nmax)]
    for j in range(Nmax):
        if j == 0:
            A[0][0] = fmpq(1); A[1][0] = fmpq(1)
        else:
            if j+1 < Nmax: A[j+1][j] = fmpq(1, 2*j+1)
            A[j-1][j] = fmpq(-1, 2*j+1)
    Gw = [[fmpq(0)]*Nmax for _ in range(Nmax)]
    for i in range(Nmax):
        g = fmpq(2, 2*i+1)
        Gw[i][i] = (rho if rho is not None else 0) * g if rho is not None else g
        if rho is not None:
            # int P_i s P_j = (for j=i+1) 2(i+1)/((2i+1)(2i+3))
            if i+1 < Nmax:
                v = fmpq(2*(i+1), (2*i+1)*(2*i+3))
                Gw[i][i+1] = v; Gw[i+1][i] = v
    return fmpq_mat(A), fmpq_mat(Gw)

def certify(p, rho, L=None):
    # Relaxation (61 sec 3): v = psi' ranges over ALL of span{P_j : j >= K}, K = p-4.
    # This contains the bubble tail: psi''' in span{j >= p-2}, and A shifts the index by +-1.
    K = p - 4
    if L is None: L = 2*p + 24
    Kp = K + L                     # high block: v_H in span{P_j : j >= Kp}
    Nmax = Kp + 12
    A, Gw = mats(Nmax, rho)
    E = fmpq_mat(Nmax, L, [fmpq(1) if i == K+k else fmpq(0) for i in range(Nmax) for k in range(L)])
    AE = A*E
    D_L = E.transpose()*Gw*E; N_L = AE.transpose()*Gw*AE
    Df = np.array(D_L.tolist(), dtype=float); Nf = np.array(N_L.tolist(), dtype=float)
    s_est = eigh(Nf, Df, eigvals_only=True)[-1]
    lam = fmpq(int(s_est*(1+1e-3)*10**12)+1, 10**12)
    wlo = (rho - 1) if rho is not None else fmpq(1)
    whi = (rho + 1) if rho is not None else fmpq(1)
    # high block, orthonormal coords y:  lam*D(v_H) - N(v_H) >= (lam*wlo - whi/((Kp-1)Kp)) |y|^2
    dH = lam*wlo - whi/fmpq((Kp-1)*Kp)
    assert dH > 0, ("dH<=0", p, rho)
    S = lam*D_L - N_L
    for j in range(Kp, Kp+8):
        e = fmpq_mat(Nmax, 1, [fmpq(1) if i == j else fmpq(0) for i in range(Nmax)])
        c = lam*(E.transpose()*Gw*e) - AE.transpose()*Gw*(A*e)
        nz = any(c[i,0] != 0 for i in range(L))
        if j >= Kp+4: assert not nz, ("cross beyond band", j)
        S = S - (c*c.transpose())*fmpq(2*j+1, 2)/dH   # y_j = c_j * sqrt(2/(2j+1))
    Sf = np.array(S.tolist(), dtype=float)
    dsc = 1/np.sqrt(np.diag(Sf))
    Lf = np.linalg.cholesky(Sf*dsc[:,None]*dsc[None,:])
    Xf = np.linalg.inv(Lf)*dsc[None,:]
    X = arb_mat([[arb(float(x)) for x in r] for r in Xf.tolist()])
    Sa = arb_mat([[arb(x) for x in r] for r in S.tolist()])
    M = X*Sa*X.transpose()
    ok = True; mind = 1e300
    for i in range(L):
        off = arb(0)
        for k in range(L):
            if k != i: off += abs(M[i,k])
        d = M[i,i] - off
        if not (d > 0): ok = False
        mind = min(mind, float(d.lower()))
    return dict(p=p, rho=(float(rho) if rho is not None else None), L=L, sigma_est=s_est,
                lam=float(lam), lam_q=str(lam), dH=float(dH), certified=bool(ok),
                C_P=float(p*np.sqrt(float(lam))), gersh_min_lower=mind)

if __name__ == "__main__":
    t0 = time.time()
    edges = [1, fmpq(3,2), fmpq(5,2), 4] + list(range(12, 101, 8))
    ps = [int(x) for x in sys.argv[1:]] or [8, 12, 16, 24, 32, 48, 64]
    out = {"unweighted": [], "elements": []}
    for p in ps:
        r = certify(p, None); out["unweighted"].append(r)
        print("w=1   p=%3d  sup<=%.6e  C_P=p*sqrt(sup)=%.5f  cert=%s" % (p, r["lam"], r["C_P"], r["certified"]), flush=True)
    for a, b in zip(edges[:-1], edges[1:]):
        rho = (fmpq(a)+fmpq(b))/(fmpq(b)-fmpq(a)); h = (float(b)-float(a))/2
        for p in ps:
            r = certify(p, rho); r.update(a=float(a), b=float(b), h=h, Lambda_r=1/(h*np.sqrt(r["lam"])))
            out["elements"].append(r)
            print("[%5.1f,%5.1f] rho=%.3f p=%3d sup<=%.6e  C_P=%.5f  Lambda_r=%.4f  cert=%s"
                  % (float(a), float(b), float(rho), p, r["lam"], r["C_P"], r["Lambda_r"], r["certified"]), flush=True)
    json.dump(out, open(__file__.replace(".py", ".json"), "w"), indent=1)
    print("all certified:", all(r["certified"] for r in out["unweighted"]+out["elements"]), " time %.1fs" % (time.time()-t0))
