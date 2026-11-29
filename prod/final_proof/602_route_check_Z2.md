# 602 — Route check before spending more on b: in the period-map formulation, Z₂ is dominated by a Gronwall factor ~e^{λT}, which is fatal. Recommendation: rebuild the certificate as a space-time (time-Fourier) zero-finding problem.

## Why the period-map NK cannot close
The NK conditions for Φ_T(x) − x = 0 need Y = ‖F(x̄)‖, b ≈ ‖(I−DΦ_T)⁻¹‖ (now ≳ 8, 601), and Z₂ ≥ sup‖D²Φ_T‖ on a ball. They also require b²·Z₂·Y < 1/2.

For Navier–Stokes, the only general bound on D²Φ_T goes through the variational equations:

  ‖DΦ_t‖ ≤ e^{λ t},  λ = sup_v [−⟨(v·∇)ū, v⟩ − ν‖∇v‖²]/‖v‖² ≤ max eigenvalue of −sym∇ū,

and D²Φ_T ~ ∫₀^T ‖DΦ_{T−s}‖ · ‖B‖ · ‖DΦ_s‖² ds, which is ≳ e^{λT}·(Sobolev constants).

For flow past a cylinder the strain at the front and rear stagnation points and the shear layers is O(U/a). Potential flow gives |∇u| = 2U/a at the surface. So λ ~ 1–2 in radius units, and with T = 16.4,

  e^{λT} ~ 10⁷–10¹⁴.

The energy estimate is not sharp, because the orbit is stable and contracting on average, but **nothing in the period-map formulation lets the certificate use that average**. To close, Y would have to be below about 10⁻⁹, against today's 10⁻². No amount of tightening the coupled model reaches that. Accurate b values (596–601) do not rescue this route.

## The formulation that works in the literature
van den Berg, Breden, Lessard and van Veen (J. Nonlinear Sci. 31, 41 (2021); arXiv:1902.00384) proved existence of spontaneous periodic orbits of forced Navier–Stokes. They posed F(u, T) = 0 directly in space-time on geometrically decaying Fourier coefficients and applied NK there. In that setting:
- **Z₂ is the norm of the quadratic term in a Banach algebra.** It is O(1)·(1/ν)-type, with no exponential in T.
- **b is the norm of an approximate inverse of DF.** On low space-time modes that is a finite matrix. On high modes it is the explicit diagonal (iωk + νλ_j)⁻¹ tail, which is where the viscous dissipation is used.
- The Floquet content (the complex pair, |1−μ| ≈ 0.2) enters only through the finite block, at the harmonic where it resonates.

That paper is on a torus. The cylinder needs two new ingredients:
1. **Body geometry.** Use a polar/annular Chebyshev–Fourier basis in r, θ, t, with the no-slip condition imposed by the basis. Our p=10 radial basis already does this.
2. **Unbounded exterior.** A space-time DtN at r = R: for each time frequency kω and azimuthal m, use the Oseen exterior resolvent at iωk. This is exactly the per-frequency Oseen row B we already built (integ9c OSEEN, per-frequency DtN). In space-time form it becomes an **exact** boundary operator, instead of a stepped history sum. That removes the PERX/mean-free history machinery and its errors (595–600). The nonlinear exterior coupling (gA, gB from W) stays as a contribution to the Y and Z bounds, which Lemma 1 and Lemma 2 (588) bound analytically.

Galdi, ARMA 222 (2016) 285–315, gives the functional setting for time-periodic flow past a cylinder in the exterior domain. That is the Banach space the space-time map should live in.

## What carries over and what doesn't
- **Carries over:** the orbit (as space-time coefficients, NST=164 samples, so up to ~80 time harmonics), the p=10 radial basis, the Oseen DtN per frequency, Lemmas 1 and 2, and the phase condition. The complex-pair diagnosis of 601 also carries over: expect the finite-block inverse to have norm around 10 near harmonic 1.
- **Dropped:** period-map b estimates by Krylov or DMD (they were diagnostic only), PERX, NPER, and inner strip periods.

## Next
Size the space-time problem. Truncation is (radial 345) × (m ≤ 64) × (time harmonics K). A full Jacobian is too large, so exploit structure: the base flow is time-periodic, and DF is block-Toeplitz in time harmonics and in m (through the products). Decide whether a symmetry-reduced, preconditioned GMRES approximate inverse with a rigorous residual bound is feasible. A first sizing test is how fast the orbit's time-harmonic coefficients decay (sets K) and its m-spectrum (sets M), measured directly from the 164 snapshots.
