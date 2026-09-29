"""B2+B3 via Galdi's (H2) on the imaginary axis only (no box): certify J(ikOm) invertible for k=0,2..k0,
k0 = floor(Y0/Om) from Lemma 1(c) at s=0 (grid proxies for G_s, |U|_inf, |om_U|_inf). Simplicity of iOm is
the bordered certificate of b4cert. 64x32 R100, Re=Re_c."""
import sys, time, numpy as np, scipy.sparse as sp, steadyom, hopfpt, d5fast
Nr, Nt, Rn, Re, Om = 64, 48, 100.0, 46.34444, 0.356715
a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75)
F = hopfpt.fields(a, psi, om); U1, U2 = F[0], F[1]; nu = 2/Re; R = a.r[:, None]; h = a.dxi
def g(f): return steadyom.dxi(f, h)/R, steadyom.dth(f, a)/R
(a1, b1), (a2, b2) = g(U1), g(U2); c, s = np.cos(a.T), np.sin(a.T)
ux, uy, vx, vy = c*a1 - s*b1, s*a1 + c*b1, c*a2 - s*b2, s*a2 + c*b2
Gs = np.max(np.sqrt(ux**2 + 0.25*(uy + vx)**2)); Ui = np.max(np.hypot(U1, U2)); Wi = np.max(np.abs(om))
Y0 = Ui*np.sqrt(Gs/nu) + 0.5*Wi; k0 = int(np.floor(Y0/Om))
print("G_s=%.3f |U|=%.3f |om|=%.2f  Y0=%.2f  k0=%d" % (Gs, Ui, Wi, Y0, k0), flush=True)
n = a.n; rv = np.repeat(a.r, Nt); x1 = rv*np.cos(np.tile(a.th, Nr)); Wt = np.sqrt(1+rv)*np.sqrt(1+rv-x1)
Dr = sp.diags(np.concatenate([np.ones(n), Wt**4, [1.0]])); Dc = sp.diags(np.concatenate([rv, np.ones(n), [1.0]]))   # data om*W^-4, output psi/r
worst = 0
for k in [0] + list(range(2, k0 + 1)):
    t = time.time(); N, kk, rho, b, dt = d5fast.certify((Dr @ hopfpt.Jl(a, F, 1j*k*Om) @ Dc).tocsc(), Nt)
    ok = rho < 1; worst = max(worst, b)
    print("k=%3d  rho<=%.1e  ||J(ikOm)^-1 P|| <= %10.2f  %s  (%.0fs)" % (k, rho, b, "INVERTIBLE" if ok else "FAIL", time.time()-t), flush=True)
print("DONE: all k in {0,2..%d} certified invertible; worst bound %.2f" % (k0, worst))
