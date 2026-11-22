"""490 (integrator stage 2, float): piecewise-cubic-Hermite-in-time trajectory of the stage-1 stepper and its defect
    d(t) = w'(t) - nu Lap w(t) - N(w(t), t)     at interior collocation nodes (wall vorticity = Lagrange multiplier
                                               chosen at every t so psi = psi_r = 0 holds exactly).
Hermite data at t_n: w_n and f_n = nu Lap w_n + N(w_n, t_n)  =>  d(t_n) = 0; we sample d at s = 1/4, 1/2, 3/4.
Also: theta-aliasing defect = part of U.grad w (from the product) beyond the kept modes, measured on a 3/2-padded grid.
usage: same argv as integ1.py   env NR NT DT PER"""
import os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import integ1 as I
ms, NR, NT, dt, nu = I.ms, I.NR, I.NT, I.dt, I.nu
def rhs(wr, t):
    ps = I.psi_of(wr); f = np.empty_like(wr)
    for j, m in enumerate(ms): f[:, j] = nu * I.Lap[m] @ wr[:, j]
    return f + I.N_of(wr, ps, t)
def Cf(m, v): return (I.Dr @ I.lu_solve(I.LUp[m], np.r_[0, -v, 0]))[-1]       # wall psi_r from interior values
Cl = {m: Cf(m, nu * I.Lap[m][1:-1, -1]) for m in ms}
def defect(ws, wd, t, it=int(os.environ.get('DIT', 4))):
    # wall vorticity of the interpolant is the Lagrange multiplier: pick it so the defect keeps psi_r(1) = 0
    ws = ws.copy()
    for k in range(it):
        d = wd - rhs(ws, t)
        for j, m in enumerate(ms): ws[-1, j] += Cf(m, d[1:-1, j]) / Cl[m]
    return wd - rhs(ws, t)
def herm(w0, w1, f0, f1, s, h):
    h00, h10, h01, h11 = 2*s**3 - 3*s**2 + 1, s**3 - 2*s**2 + s, -2*s**3 + 3*s**2, s**3 - s**2
    d00, d10, d01, d11 = 6*s**2 - 6*s, 3*s**2 - 4*s + 1, -6*s**2 + 6*s, 3*s**2 - 2*s
    return h00*w0 + h10*h*f0 + h01*w1 + h11*h*f1, (d00*w0 + d01*w1) / h + d10*f0 + d11*f1
if __name__ == '__main__':
    shp = (NR + 1, len(ms)); rng = np.random.default_rng(1)
    w = rng.standard_normal(shp) * np.exp(-np.arange(shp[1]) / 6.0)[None, :] * np.exp(-((I.r - 3) / 2) ** 2)[:, None]
    w = w.astype(complex); w[0] = 0; w = I.period_map(w, 1) if os.environ.get('SETTLE', '1') == '1' else w   # smooth start: one period of dynamics
    w /= np.abs(w).max()
    nst = int(os.environ.get('NSTEP', 400)); traj = [w]; wr = w; ps = I.psi_of(wr)
    # re-run nst SBDF2 steps, keep states
    wold = Nold = None
    for n in range(nst):
        Nn = I.N_of(wr, ps, n * dt)
        R, S = (wr / dt + Nn, I.S1) if wold is None else ((2 * wr - 0.5 * wold) / dt + 2 * Nn - Nold, I.S2)
        new = np.empty_like(wr); newp = np.empty_like(ps)
        for j, m in enumerate(ms): new[:, j], newp[:, j] = I.solve_mode(m, R[:, j], S)
        wold, Nold, wr, ps = wr, Nn, new, newp; traj.append(wr)
    F = [rhs(traj[n], n * dt) for n in range(nst + 1)]
    nrm = lambda a: np.sqrt((np.abs(a[1:-1]) ** 2).sum())
    D = {0.25: [], 0.5: [], 0.75: []}; FN = []
    for n in range(5, nst):
        for s in D:
            ws, wd = herm(traj[n], traj[n + 1], F[n], F[n + 1], s, dt)
            D[s].append(nrm(defect(ws, wd, (n + s) * dt)))
        FN.append(nrm(F[n]))
        if n == nst - 1: A = np.abs(defect(ws, wd, (n + s) * dt)); print('defect by r-row (log10):', ' '.join('%.1f' % v for v in np.log10(A.max(1) + 1e-30))); print('by m (log10):', np.round(np.log10(A.max(0) + 1e-30)[::4], 1))
    n = 10; Nn = I.N_of(traj[n], I.psi_of(traj[n]), n * dt); No = I.N_of(traj[n - 1], I.psi_of(traj[n - 1]), (n - 1) * dt)
    lap = np.stack([nu * I.Lap[m] @ traj[n + 1][:, j] for j, m in enumerate(ms)], 1)
    res = (1.5 * traj[n + 1] - 2 * traj[n] + 0.5 * traj[n - 1]) / dt - lap - 2 * Nn + No; print('SBDF2 scheme residual (interior): %.2e' % nrm(res))
    for n in (20, 50):
        cd = (traj[n + 1] - traj[n - 1]) / (2 * dt); e = np.abs(cd - F[n]); print('centred-diff vs f at n=%d: %.3e of %.3e' % (n, nrm(cd - F[n]), nrm(F[n]))); print('   worst rows r=', ' '.join('%.2f:%.0e' % (I.r[i], e[i].max()) for i in np.argsort(-e.max(1))[:6]), ' m=', np.argsort(-e.max(0))[:6])
    print('dt %.4g  |f| mean %.3e' % (dt, np.mean(FN)))
    for s in D: print('  s=%.2f  defect mean %.3e  max %.3e  (rel %.2e)' % (s, np.mean(D[s]), np.max(D[s]), np.mean(D[s]) / np.mean(FN)))
    # theta-aliasing: full product on 3/2 grid vs truncated
    NT2 = 3 * NT // 2; wr = traj[-1]; Ur, Ut, Or, Ot = I.bg(nst * dt)
    up = lambda a: np.fft.irfft(np.pad(a, ((0, 0), (0, NT2 // 2 + 1 - a.shape[1]))) * (NT2 / NT), NT2, axis=1)
    Hc = [np.fft.rfft(q, axis=1) for q in (Ur, Ut)]
    prod = up(Hc[0]) * up(I.Dr @ wr) + up(Hc[1]) * up(1j * ms * wr) / I.r[:, None]
    P = np.fft.rfft(prod, axis=1) / (NT2 / NT); tail = P[:, len(ms):]
    print('theta product tail beyond kept modes: %.3e of %.3e' % (np.sqrt((abs(tail) ** 2).sum()), np.sqrt((abs(P) ** 2).sum())))
