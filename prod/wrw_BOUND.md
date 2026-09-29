# wrw_BOUND — weighted resolvent estimate for the k=1 wake harmonic (replaces wfr_RATE §3a Gronwall)

Constants: nu=0.04, Omega=0.3825, C_U=1.975, C_om=4.234, c_1=0.0058454 (re-derived, matches frb_BUDGET).
Equation (vorticity, harmonic k=1, exterior r>R):
  i Omega z + (e1+w).grad z + v.grad omega_U - nu Lap z = f,  v = BiotSavart(z),  |w| <= C_U r^{-1/2}.

## 1. The literal weighted *energy* estimate is not coercive for any beta>0 [P]
Multiply by e^{2beta x} conj(z), set phi = e^{beta x} z, take the real part. The term i Omega is purely imaginary. The transport term gives
-beta * integral (1+w1)|phi|^2 plus a boundary term, and viscosity gives nu||grad phi||^2 - nu beta^2 ||phi||^2.
The zero-order real part is therefore -(beta(1+w1) + nu beta^2) < 0. So the Re-part coercivity constant is negative for every beta>0 and every R.
The downstream decay e^{-c_1 x} is a non-self-adjoint (dispersive) effect of i Omega + d_x - nu Lap. A real-part energy identity cannot see it.
The item's premise ("find R0 where the weighted coercivity constant stays positive") has no solution in the energy form.

## 2. Resolvent (symbol) version: works for the constant part [P]
Conjugate L0 = i Omega + d_x - nu Lap on R^2. The symbol of e^{beta x} L0 e^{-beta x} is
  s(xi,eta) = (nu xi^2 + nu eta^2 - beta - nu beta^2) + i(Omega + xi(1+2 nu beta)).
It is nonvanishing iff beta + nu beta^2 < nu Omega^2/(1+2nu beta)^2, i.e. beta < c_1 (this is exactly the c_1 equation). Then on L2(R^2):
  ||phi|| <= ||e^{beta x} f|| / m(beta),   ||grad phi|| <= K(beta) ||e^{beta x} f||,
with m = min|s| and K = sup |(xi,eta)|/|s|. Evaluated on a fine xi-grid at eta=0, which is the worst eta. This is an arithmetic check of seconds; the analytic value at beta=0 is K = 1/(nu Omega) exactly. [P for the formula; grid values E-accurate to about 4 digits]

| beta/c_1 | m(beta) | K(beta) (+beta/m) | R0=(C_U K)^2 |
|---|---|---|---|
| 0 | 0.00585 | 65.4 | 16,700 |
| 0.25 | 0.00439 | 87.5 | 29,900 |
| 0.5 | 0.00293 | 131.7 | 67,700 |
| 0.75 | 0.00146 | 264.4 | 272,700 |

Asymptotically m ~ nu Omega^2 (1-theta), K ~ 1/(nu Omega (1-theta)) with beta = theta c_1.

## 3. Absorbing the wake transport w.grad z [P conditional on |w|<=C_U r^{-1/2}]
||e^{beta x} w.grad z|| <= sup_{r>R}|w| (||grad phi|| + beta||phi||) <= C_U R^{-1/2} K(beta) ||e^{beta x} f||.
A Neumann series closes iff C_U K(beta) R^{-1/2} < 1, i.e.
  **R > R0(beta) = (C_U K(beta))^2, and R0 >= 16,700 even as beta -> 0.**
The natural small parameter is |w|/(nu Omega) = C_U/(nu Omega sqrt R). It is O(1) until R ~ 1.7e4. This is structural: the resolvent of L0 amplifies gradients by 1/(nu Omega) = 65 at the critical wavenumber xi = -Omega.
Treating the wake as a perturbation is therefore worse than the Gronwall route (x ~ 724–1e4). It is not an improvement.
(The exterior cut-off/extension to r>R and the boundary term at r=R add further constants [open]. They only increase R0.)

## 4. Production term v.grad omega_U [P obstruction, E size]
- The conjugated Laplacian symbol -(xi+i beta)^2... vanishes at xi=0, eta=±beta. So e^{beta x} Biot–Savart is **unbounded** on L2 for any beta>0 (log-divergent 1/dist singularity) [P].
- Physically, the k=1 velocity has an algebraic potential part v_pot ~ F_1/(2 pi r) (Eiter–Kyed). So e^{beta x} v.grad omega_U is not in L2: omega_U decays only algebraically along the wake centreline.
- Consequence [P, qualitative]: z_1 has an **algebraic** tail. sigma_1(R) cannot decay like e^{-c_1 R}.
- Size [E]: source ~ (|F_1|/2pi x) * C_om/(x sqrt(4 nu x)) * 0.43 (Gaussian-derivative max). Quasi-static balance i Omega z ~ source gives |z| ~ 0.11 x^{-5/2}, so sigma-contribution ~ 0.11 x^{-3/2}, i.e. ~1e-4 at R=100. It is negligible, like the tau_1 potential part (1.4e-4), but it must be carried as a separate algebraic term in any certificate.

## 5. Resulting bound
If R >= R0(theta) = 16,700/(1-theta)^2 (plus [open] cut-off constants), then [conditional P]:
  ||e^{theta c_1 x} z||_{L2(r>R)} <= (1/m) / (1 - C_U K R^{-1/2}) * ||e^{theta c_1 x}(f - v.grad omega_U)||.
- The production term must be split off as an algebraic piece (section 4).
- Passing from L2 to the sup-weighted tau_1+sigma_1 needs parabolic/elliptic local regularity [open].
- Best statement: tau_1(R)+sigma_1(R) <= A e^{-theta c_1 (R-R0)} + O(R^{-3/2}) for R >= R0 ~ 2e4. [E for A; open for the sup step]
**This is useless for the NK budget (target R ~ 130–800).**

## Verdict
- Replacing Gronwall with a global exponential-weight estimate does not rescue wfr §3a.
  (a) The energy form is never coercive [P].
  (b) The resolvent form needs R >~ 1.7e4 to absorb the wake [P given C_U].
  (c) The weighted Biot–Savart term is unbounded, and sigma_1 has an algebraic tail [P qualitative, E ~0.11 R^{-3/2}].
- What is actually needed is the wake kept in the principal part: an Oseen-about-(e1+w) inverse or a WKB/Floquet model (frb H1'), not perturbation from e1. [open]
- No MORNING_RUNS entry proposed: no small computation closes this gap.
