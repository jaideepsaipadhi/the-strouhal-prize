# k0dtn — k=0 DtN mismatch analysis (math + two few-second checks)

## 1. Which modes carry the mismatch (VERIFIED, scratch checks < 5 s)
Outer psi row (orbit.resid): G = dp + Lam psi_R - R(sin th + Lam sin th) - R s_src D
= (dp - R sin th) + Lam w - R s_src D, where w = psi_R - R sin th is the disturbance trace at r=R.
So F_exact - F_old = (Le - Lo) w. (The R sin th part cancels against fs. It is not the source.)

Old Lam: Lo = E |m| Ei, where Ei is trapezoid-in-phi quadrature of f(th(phi)) e^{-im th(phi)} th'(phi).
With th = phi - a sin phi and a = 0.75, e^{-im th} = sum_n J_n(m a) e^{i(n-m)phi}. Its phi bandwidth is about m(1+a),
which exceeds Nt/2 = 16 once m >= ~9. Also E (Nt theta modes sampled on a non-uniform grid) is not the inverse of Ei.
So Lo - Le is O(1) relative: ||Lo-Le||_2 = 53.19 while ||Le||_2 = 53.20. Even constants are not annihilated:
|(Lo-Le)1| = 0.63. On pure modes, max|(Lo-Le)cos m th| = 0.63, 1.39, 4.2, 9.5, 15.3, 16.7 for m = 0..5.

The trace w of the old orbit is NOT a smooth Oseen far field. It is an odd, grid-scale sawtooth of amplitude about 6
(e.g. w = -6.34, -0.63, -6.04 at th = 0.64, 0.82, 1.03). Its theta spectrum: m=1: 2.11, m=5: 0.56, and
0.3-0.46 at m = 8, 9, 10, 12, 13, 16. (Le - Lo)w peaks at 52.24 at th = 0.255, which is the reported 5.22e1.
=> The mismatch is carried by the HIGH theta modes (m >~ 5, up to Nyquist) of w. These are the modes where Lo is most
wrong, and under Lo the orbit adopted a spurious trace there. m=1 contributes only O(2).
k=1: psi_1 at R is dominated by theta mode 0 (2.45e-3). Lo does not annihilate constants (0.63), and
0.63*2.45e-3 = 1.5e-3, matching the 1.26e-3 residual. So the k=1 mismatch is the m=0 mode.

## 2. Expected size of the Newton correction (ESTIMATE)
Oseen far field at R=100, Re=50: the disturbance trace should be smooth, O(D) = O(1.5), with a wake step of
width about sqrt(nu R) in theta ~ sqrt(4/100*... ) resolved by the map. So delta psi_R ~ -(sawtooth) ~ O(5-6) in the
high modes and O(1) in m <= 5.
Interior decay: the psi block is Laplace-like, so a boundary correction in mode m decays like (r/R)^m, i.e.
exp(-m*dxi*j) at j rows from the edge (dxi = ln100/63 = 0.073). For m ~ 8-16 it lives in the last ~3-15 radial
rows. Near the cylinder, (1/100)^m is negligible for m >= 2. The m=1 part (about 2) reaches the cylinder only as a
~2% uniform-flow perturbation at order R^{-1}.
=> Expected: delta psi_0 ~ 5 in an outer boundary layer, ~1e-2 or less in the near field. delta omega_0 is small and
driven only through the wake rows at r~R. delta D / D ~ 1e-2 (m=0/1 content). delta Om: similar or smaller.
k=1 correction ~ 1e-3 relative. These are estimates. None is verified.
Caveat: velocity of the correction near R is ~ m*delta psi/R ~ O(0.5-1). It is not small pointwise, but it sits
where omega_0 ~ 0 except inside the wake, and the nonlinearity is only delta u . grad omega.

## 3. Newton vs homotopy (ARGUMENT, NOT A PROOF)
Structure: F(X) = L X + B(X,X), and B acts only in omega rows. The Lam swap changes only the LINEAR psi rows.
Hence F_t = F_1 + (1-t)(Lo-Le)w: the homotopy path is affine in t and enters only linear rows.
(a) An exact linear psi-lift (solve psi rows for (psi_k, D) with omega fixed) removes the entire 52.2 without
    linearization error. That is precisely the t: 0 -> 1 homotopy restricted to the psi block. The remaining residual
    is B-induced: (delta u).grad omega_0 in the outer wake rows plus the drag-row change. Estimate: |F| ~ 1e-2 to 1e-1.
(b) Kantorovich: h = beta^2 * Lip(J) * |F| with beta = ||J^{-1}||. B is bilinear with ||B|| ~ 1/h_grid, and
    beta ~ 1e6/eps (corb comment on cond J). No rigorous h < 1/2 is available: beta is unknown in the right norm.
    So convergence from the old orbit is ESTIMATED likely after the lift (quadratic phase from |F| ~ 1e-1). It is
    not guaranteed. Without the lift, a raw Newton step is still fine in principle: its first step equals the lift
    plus an O(B) coupling. The failure risk is the sawtooth modes, which Le weights heavily (|m| up to 16).
(c) A homotopy in t is therefore unnecessary in theory. It is a cheap fallback (t in 0.25 steps) if the first
    step has |dX|/|X| > 0.2.
IMPORTANT STRUCTURAL POINT: with eps fixed, the complex amp row fixes BOTH Om and Re (Re is an unknown, X[-1]).
"Re = 50 held fixed AND eps = <phi,om1> fixed" is overdetermined. Either Re floats (then a secant in eps restores
Re = 50, as corb does), or eps becomes the unknown. Expected Re drift: small, O(delta D).

## 4. Script
k0dtn_reconv.py (NOT RUN): lift, then Newton at fixed eps, with an optional homotopy switch T['t'].
Caveat: ladjac.analytic_J must pick up a.Lam from the same object (unchecked). If ladjac rebuilds Ann internally,
the Jacobian would use the exact Lam regardless of t.
NO MORNING_RUNS entry: convergence is estimated, not certain, so the standing rule forbids proposing it.
