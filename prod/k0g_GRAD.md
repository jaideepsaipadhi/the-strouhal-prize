# k0g_GRAD.md — leaf N5.7: k=0 gradient rows of ||A||_{Y->X} (item k0-grad-inverse-N57, prefix k0g)
Pure math. The only computation was one check of a few seconds (1-D quadratures and a grid max, recorded in §6). No MORNING_RUNS entry was added.
Labels: [P] proved; [P*] proved except for a float quadrature or grid sup (not interval-certified); [E] estimate or heuristic; [M] missing.
Units B: a=1, nu=0.04, k:=1/(2nu)=12.5. W=sqrt(1+r)sqrt(1+s), s=r-x1. D={1<r<R}, R=100, W_max=sqrt(101*201)=142.48.
Data norm: G := sup_D W^3|g|. Lemma W / exk_EXTERIOR: on B(x, theta W(x)) with theta=0.2588, W(x) <= kappa W(y), where kappa=2 away from the body and 2.742 near it (units B).

## 0. Verdict
- The k=0 rows split into two parts.
  - The free/exterior Oseen part gets explicit bounds. The near-field derivative gain is explicit and has the nu^{-1/2} form (§2).
  - The far field is finite but crude on R=100 (§3). The sharp version has log R growth (§3, [E]), and for the psi row sqrt R growth (§4, [E]).
- Obstruction [P/E]: a pure-kernel k=0 inverse around the ORBIT does not exist in these norms. The mean flow deviates from e1 by O(1) near the body (recirculation), and the wall data cost O(1/nu) (§5). The k=0 rows therefore need the D3 split: a certified FD inverse on r<R0 plus the exterior-kernel rows below. This agrees with k0f_LEMMA §5.

## 1. Kernel [P]
- (-nu Lap + d1)Phi = delta, with Phi(z)=(k/pi) e^{k z1} K0(k|z|). Phi >= 0 and ∫Phi = 1 (Fourier at 0).
- grad Phi = (k^2/pi) e^{k z1}[K0 e1 - K1 zhat].
- Exact identity: |K0 e1 - K1 zhat|^2 = (K1-K0)^2 + 2K0K1(1-cos phi), with 1-cos phi = s/|z|.
- Hence, with t=k|z|, f1=e^t(K1-K0) and f2=e^t sqrt(K0K1):
  |grad Phi(z)| <= (k^2/pi) e^{-ks}[ f1(t) + f2(t) sqrt(2s/|z|) ].   (K)
- This is sharper than k0f's |z|^{-1/2} e^{-ks} bound. It carries the factor sqrt(s/|z|) in the wake, and that factor is where the nu^{-1/2} gain comes from (the k0f bound gives only a nu^{-1} gain).

## 2. Near-field derivative gain (the nu^{-1/2} constant) [P*]
- Angular integrals are exact: ∫_0^{2pi} e^{-t(1-cos)} dphi = 2pi e^{-t} I0(t), and ∫_0^{2pi} sqrt(2(1-cos)) e^{-t(1-cos)} dphi = 8 D(sqrt(2t))/sqrt(2t), where D is Dawson's function.
- Therefore Lambda(rho) := ∫_{|z|<rho} |grad Phi| <= Λ(k rho), with
  Λ(T) = (1/pi) ∫_0^T t[ 2pi f1 e^{-t}I0(t) + 8 f2 D(sqrt(2t))/sqrt(2t) ] dt.
  This is scale-free: Lambda depends only on k rho = rho/(2nu).
- Asymptotics [P]: f1 ~ sqrt(pi/2)/(2 t^{3/2}), f2 ~ sqrt(pi/(2t)), e^{-t}I0 ~ (2pi t)^{-1/2}, D(x) ~ 1/(2x). This gives
  **Λ(T) = 2 sqrt(2/pi) sqrt(T) + (1/2) log T + O(1)**, so **Lambda(rho) ≈ (2/sqrt(pi)) sqrt(rho/nu) = 1.128 sqrt(rho/nu)**.
  This is the explicit derivative-gain constant.
  - Float values: Λ(1)=2.17, Λ(4.575)=5.13, Λ(10)=7.24, Λ(100)=19.42, Λ(1000)=55.12. The asymptotic formula is within about 1.2 of each.
- Weighted near field, with omega_near = Phi*(g 1_{B(x,theta W)}) and |g(y)| <= G kappa^3 W(x)^{-3} on the ball:
  - W^2|grad omega_near(x)| <= kappa^3 W(x)^{-1} Λ(k theta W(x)) G. Since Λ(T) ~ sqrt T, this stays bounded as W grows:
    **sup W^2|grad omega_near| <= 29.0 G (kappa=2), 74.7 G (kappa=2.742, near body)** [P*].
    The worst case is at W=sqrt2, where k theta W = 4.575.
  - W|omega_near(x)| <= kappa^3 W^{-2} G ∫Phi <= **(kappa^3/2) G = 4 G (10.3 G near body)** [P].

## 3. Far field (|x-y| >= theta W(x), y in D)
- From (K), using sqrt(s)e^{-ks} <= (2ek)^{-1/2}: for t >= t0 = k theta sqrt2 = 4.575,
  |grad Phi(z)| <= beta k/|z|, beta = (c1 t0^{-1/2} + c2 e^{-1/2})/pi = **0.341**.
  Here c1 = sup_{t>=t0} t^{3/2} f1 = 0.627 and c2 = sup_{t>=t0} t^{1/2} f2 = 1.285 [P*].
- For Phi: e^t K0(t) <= sqrt(pi/(2t)) [P, classical], so Phi(z) <= sqrt(k/(2pi|z|)).
- Crude rigorous bounds on D, with M3 := ∫_D W^{-3} = **10.64** [P*]:
  - **sup W^2|grad omega_far| <= beta k W_max M3/theta · G = 2.50e4 G** [P*].
  - **sup W|omega_far| <= sqrt(k W_max/(2pi theta)) M3 · G = 352 G** [P*].
  - These discard e^{-ks/2} and wake geometry, so they are useless for NK (||A|| budget about 150).
- Sharp scaling [E, heuristic]: keeping e^{-ks} and the wake-lateral normalisation (∫ Phi across the wake = 1), the only accumulation is W^{-3} data along the wake. That data has mass about y1^{-1} per unit length.
  - This gives W|omega| ~ c k^{1/2} log R and W^2|grad omega| ~ 2 beta k log R ≈ 4 log R ≈ 20 at R=100.
  - Adding §2 gives an expected total of about 50 G (away from the body). NOT proved: making it rigorous needs a KNP-type anisotropic convolution lemma with explicit constants [M].

## 4. psi row: sup W|grad psi_0|
- Rigorous [P, conditional]: by WBS (data omega in W^1), W|u| <= 9.96e4 sup W|omega_0| + 142.5 tau_R. The tau_R-row is open, as in the MASS caveat.
- If omega_0 were in W^2, MASS §3 gives 2.17e3 N + 142.5 tau_R. The k=0 omega is only in W^1 in the wake (k0f §4), so that route does not apply.
- On Fix(S) the mass is M=0 (MASS §1). The leading wake term is then the dipole: u1 ≈ -m1 Phi, with m1 = ∫ y2 g.
  - This is O(1) in W^1, but m1 <= ∫|y2| W^{-3} G ~ sqrt R G [E].
  - So a genuine sqrt R growth in the psi row is expected [E]. It is the steady analogue of the Oseen wake deficit, and it is not an artefact.
- Net effect: the k=0 psi row has no small explicit constant. Its best proved bound is about 1e5 [P, conditional on tau_R].

## 5. Wall/DtN data and why the kernel alone cannot invert the k=0 orbit block
- Write omega_0 = Phi*(g 1_D) + h - Phi*(1_D div(v0 omega_0 + u_0 Omega0)), with U_mean = e1 + v0. h solves the homogeneous Oseen equation in D, with boundary data equal to the (wall, DtN) values minus the traces of the potentials.
- Max principle [P]: -nu Lap + d1 has no zeroth-order term, so |h| <= max_{dD}|h|. Hence W|h| <= W_max max|h|, which is crude.
- Gradient [E]: interior rescaling at scale nu gives |grad h(x)| <= C*/min(d(x), nu) · max|h|, with C* about 2-4 (not derived). So the wall row costs **O(nu^{-1}) = O(25)** times the wall vorticity data. This bounds the constant; it is not a finiteness obstruction.
- Perturbation [P, structural]: the parametrix map omega -> Phi*div(v0 omega) is bounded by about sup|v0| times a Λ-type constant. Near the body sup|v0| >= 1 (reversed flow in the bubble), and Λ >= 2 at every scale >= 1/k. So the Neumann series in the kernel parametrix does not converge. The body region must be carried by the certified FD inverse b_0(R0). The constants in §2-§3 are then the exterior (r>R0) rows of the D3 split.

## 6. Checks run (a few seconds, scipy; float values, not interval-certified)
Λ(T) quadrature at T=1, 4.575, 10, 100, 1000; the sup over W in [sqrt2, W_max] of kappa^3 Λ(k theta W)/W; c1, c2 on a 2e4-point log grid over t in [4.575, 1e5]; M3 by nested quad. No other runs. No MORNING_RUNS entry: none would close the gap, because the missing piece is a lemma, not a number.

## 7. Remains
1. [M] An explicit anisotropic (KNP-type) weighted convolution lemma turning the crude far-field bound 2.5e4 into about 20-50 (log R).
2. [M] The tau_R row (Oseen DtN at r=R) as a bound in terms of the unknown's norms.
3. [M] The certified FD k=0 block on r<R0, and the omann wall rows imposing psi = d_n psi = 0.
4. [E] The sqrt R growth of the psi row (dipole m1). This may force a weaker psi_0 weight or an explicit wake-deficit border mode (drag/lift-type), similar to the D border.
