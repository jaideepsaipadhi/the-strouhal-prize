# 62 §5: block sizes for the gluing designs.  Reuses d1_sizes.py's elements, ASSUMED ring sups and energy Jackson rule.
#  S1  47 Schur-norm route, ring Fourier, CORRECTED: Lam_th >= dU_th/(1.6 nu) (RC-28 C6) AND radial Lam_r >= c_loc*|U_r|/nu
#      (62 §2: local radial elements see the full |U_r|; c_loc = 1.33 from glue2d const-U spline rows, S_cert <= 0.5)
#  S2  47 Schur-norm route with angular sectors: angular also sees full |U_th| -> Lam_th >= c_loc*C0/nu
#  E1  62 Schur-coercivity route (gamma_Sigma), ring Fourier: Lam = Lam_P only, with G_full = 2 G_sym (RC-28 C2)
#  E2  62 Schur-coercivity route + wake-aligned angular sectors (local Lam_P; p-FEM overhead 1.25, C2 edges)
# All sups ASSUMED (37 §4/§6); wake geometry ASSUMED.  FLOAT, INDICATIVE.  < 5 s.
import numpy as np
nu = 2/65; q = 0.3; c_loc = 1.33; KGP = 287
edges = [1, 1.5, 2.5, 4] + list(range(12, 101, 8))
def sups(r):                        # d1_sizes.py ring maxima (ASSUMED) + outside-wake Gtot (37 §6 'outside' 0.01)
    if r <= 1.5: return dict(Gtot=5.5, C0=0.5, dUth=0.5, Gout=5.5)
    if r <= 4:   return dict(Gtot=2.5, C0=1.4, dUth=1.5, Gout=2.5)
    if r <= 30:  return dict(Gtot=0.6, C0=1.0, dUth=1.2, Gout=0.01)
    return dict(Gtot=0.07, C0=1.0, dUth=1.0, Gout=0.01)
def wake_halfangle(r):              # ASSUMED wake half-width 1 + 0.05 r (length), as an angle, plus 0.2 rad margin
    return min(np.pi, (1 + 0.05*r)/r + 0.2)
def lamP(G):                        # q2 = (G_sym + G_full)/(nu Lam^2), G_full = 2 G_sym
    return np.sqrt(3*G/(nu*q))
def n_rad(L, a, b):
    t = L*(b-a)/2*np.sqrt(b/a); return max(np.ceil((-3+np.sqrt(1+4*t*t))/2), 1)
def design(kind):
    tot = 0; Nx = 0; Npmax = 0
    for a, b in zip(edges[:-1], edges[1:]):
        s = sups(b); LP = lamP(s['Gtot'])
        if kind == "S1":
            Lr = max(LP, c_loc*s['C0']/nu); Lt = max(LP, s['dUth']/(1.6*nu)); secs = [(2*np.pi, Lr, Lt)]
        elif kind == "S2":
            Lr = max(LP, c_loc*s['C0']/nu); Lt = max(LP, c_loc*s['C0']/nu); secs = [(2*np.pi, Lr, Lt)]
        elif kind == "E1":
            secs = [(2*np.pi, LP, LP)]
        else:
            phi = wake_halfangle(b); Lo = lamP(s['Gout'])
            secs = [(2*phi, LP, LP), (2*np.pi-2*phi, Lo, Lo)] if phi < np.pi else [(2*np.pi, LP, LP)]
        ring = 0; Nmax = 0; P_ring = 0
        for dth, Lr, Lt in secs:
            N = max(n_rad(Lr, a, b), 250/15)
            P = Lt*b*dth/np.pi*(1.25 if kind == "E2" else 1.0)
            ring += N*P; P_ring += P; Nmax = max(Nmax, N)
        if P_ring < 351: ring *= 351/P_ring; P_ring = 351          # x-bar angular floor
        tot += 4*ring; Nx += Nmax; Npmax = max(Npmax, P_ring)
    return tot, Nx, Npmax
print(f"q2={q}, c_loc={c_loc}, G_full=2G_sym; x-bar floor Nx>=250, Np>=351.  n = 4 sum_e sum_sectors N P (ring-variable)")
base = None
for k, lab in [("S1", "47 Schur-norm, ring Fourier (C6 + radial |U_r| rule)"), ("S2", "47 Schur-norm, angular sectors"),
               ("E1", "62 Schur-coercivity, ring Fourier"), ("E2", "62 Schur-coercivity, wake sectors")]:
    n, Nx, Np = design(k); base = base or n
    print(f"{k}  {lab:52s} Nx={Nx:6.0f} Np_max={Np:6.0f}  n={n:9.3g}  (x {n/design('E1')[0]:5.2f} of E1)  cost ~n^2: x {(n/design('E1')[0])**2:6.2f}")
print("47 table for reference: energy q2=0.3 (ring Fourier, no gluing rule) n_var = 7.5e5; ring Fourier + Schur rule 2.0e6")
