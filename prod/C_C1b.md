# C_C1b: spec_ops.py (spectral ops, sine map with a(xi), Fix(S), J v)

Files: spec_ops.py, spec_ops_test.py (0.2 s CPU). No production runs.

## Content
- xi Chebyshev (CGL) on [0, ln R]; phi Fourier (Np odd); tau Fourier NT = 2K+1. Array layout (NT, Nx, Np), same as spec_core.
- delta(xi) is a POLYNOMIAL (delta_poly: deg-4 Chebyshev fit of 0.25e^{-xi/2} on [0, ln 100]; rel. dev. 3e-3, min 0.02508 > 0). The map is exact.
  Note: spec_core still uses the exponential delta. Route B says delta should be a polynomial, so switch spec_core to spec_ops.delta_poly (open item).
- Mapped operators: Dth = Th^-1 d_phi; Dxt = d_xi + c d_phi, where c = a' sin/Th; L2 = r^2 Lap by composition.
  L2x is the expanded form with explicit c_xi = a'' sin/Th + a'^2 sin cos/Th^2 and c_phi = a'(cos - a)/Th^2. This is the check that all the a', a'' terms are right.
- F (interior G, F rows as in spec_core) and the exact J(x)v (the Om column is -dtau om).
- S, projS, basis_index (Fix(S) unknowns).

## Parity (settled)
ASM_R7_PARITY already takes care of the pseudoscalar sign, giving om_k(r,-theta) = -(-1)^k om_k(r,theta). psi has the same parity (the free stream r sin theta is odd, k = 0).
The sine map is odd, so the parity in phi equals the parity in theta:
- k even (incl. 0): psi_k, om_k use sin(m phi), m >= 1.
- k odd: psi_k, om_k use cos(m phi), m >= 0.
- cos(k tau) and sin(k tau) are both free for k >= 1.
- There are 552 real unknowns per xi node at Np = 65, K = 8.
Checked: S^2 = I to 1e-15. The free stream is in Fix(S) to 1e-13. F maps Fix(S) to Fix(S) to 1e-12.

## Test results (max error)
| | R=e, N=16, Np=33 | R=100, N=40, Np=129 |
|---|---|---|
| d_theta | 3.5e-13 | 3.7e-13 |
| d_xi given theta | 2.5e-13 | 3.8e-13 |
| d_tau | 4e-16 | 4e-16 |
| r^2 Lap, rel. (composed and expanded agree) | 5e-11 | 5e-10 |
| J v vs central FD (exact for quadratic F) | 2e-11 | 9e-10 |

The Laplacian misses the 1e-12 target, and this is round-off, not truncation. The error grows with N: 1.4e-11 at N = 14, 1.1e-10 at N = 20, 5e-10 at N = 28. That is the usual N^4 eps floor of collocation second derivatives. First derivatives meet 1e-12.
Consequence for C3: evaluate the rigorous residual by coefficient convolution (Route B item 1). Collocation L2 is not good enough at the 1e-12 level.

## Finding: tau aliasing breaks Fix(S)
With NT = 2K+1 odd, an aliased product harmonic k +/- NT has the opposite (-1)^k. Undealiased tau products therefore LEAVE Fix(S): the defect was 0.16 when K was too small, and 1e-12 when the product fit in K. phi aliasing keeps parity.
So the nonlinearity must be dealiased in tau (spec_core does 3/2 padding), or truncated to |k| <= K in coefficient space.

## Open
- The boundary rows (wall, Oseen DtN) are not in spec_ops. Use spec_core's rows, or port them.
- J is matrix-free and there is no sparse assembly yet.
- spec_core's delta must be switched to the polynomial (see above).

## Referee (C1b)
- Re-ran spec_ops_test.py (0.2 s CPU): reproduces builder numbers.
- Hand-checked: c = a' sin/Th (from dθ=0), c_phi = a'(cos-a)/Th^2, c_xi = a'' sin/Th + a'^2 sin cos/Th^2, d_θ^2 = Th^-2 f_φφ - a sin Th^-3 f_φ: all correct.
- Parity: free stream ψ=r sinθ=y, S: ψ -> -ψ(x,-y,t+T/2) = y, so k=0 odd in θ; ω_k(-θ) = -(-1)^k ω_k: k even sin, k odd cos. Matches ASM_THEOREM.md l.22. Odd map keeps parity.
- Note: the "F Fix(S) defect 1.6e-01" at K=2 in test output is the documented τ-aliasing effect (unpadded products), not a bug; production F must dealias in τ (3/2 rule) or truncate |k|<=K.
- Laplacian 5e-10 rel at N=40: accepted as round-off floor (grows with N ~ N^2 eps cond); C3 bounds must use coefficient sums.
- No patches.
