# wc_NORMS — a weighted norm pair (X, Y) for Route B NK that fits together (item "weight-consistency")

Status legend: **[P]** proved here with an explicit constant. **[C]** proved modulo a cited or standard lemma whose constant is not made explicit here. **[E]** estimated or heuristic, not proved.

## 0. The gap (NIGHT_LOG line 48)
Old pair: the data norm is sup W^4|g|, and grad(omega) carries W^2. With |u| ~ W^-1, the product u.grad(omega) is only O(W^-3), so it misses Y by a factor sup W ~ sqrt(R). The gap cannot be closed by tuning one exponent. The W^4 data weight was never needed for k>=1, because that kernel decays exponentially (GALDI_B section 92). For k=0 the gain of 3 powers that W^4 -> W^1 provides is more than we need. The fix below changes the structure in two ways, and grad(omega) no longer appears in X at all.

1. **Divergence form.** Since div u = 0, (u.grad)omega = div(u omega). Y measures the FLUX F = u omega rather than its divergence.
2. **Velocity in X.** X carries u with weight W directly, so for k=0 no weighted Biot-Savart constant is needed. For k>=1 the local lemma of section 2 bounds the link from the psi-based FD unknowns.

W = sqrt(1+r) sqrt(1+s), s = r - x1 (same as D3). Harmonics |k| <= K, v = (v_k), v_{-k} = conj(v_k).

## 1. Definitions
- X_k, k>=1: ||v_k|| = sup W|u_k| + sup W^2|omega_k|.
- X_0: ||v_0|| = sup W|u_0| + sup W|omega_0|. W^1 on omega_0 is D3's k=0 finding.
- X = l^1 over harmonics: ||v||_X = sum_{|k|<=K} ||v_k||.
- Y_k (all k): ||F_k|| = sup W^2 |F_k| for vector fluxes F_k, where the vorticity-equation datum is g_k = div F_k. Y = l^1 over k.
- B(v,w)_k = div( sum_{j} u_j^{(v)} omega_{k-j}^{(w)} ), with the sum truncated to |j|,|k-j| <= K.

## 2. Lemmas

**Lemma W (Lipschitz weight) [P].** For r >= 1/2, |grad W| <= L := (sqrt2 + sqrt6)/2 = 1.932.
Proof: grad W = (1/2)[sqrt((1+s)/(1+r)) grad r + sqrt((1+r)/(1+s)) grad s]. Also |grad r| = 1 and |grad s| = |e_r - e_1| = sqrt(2s/r). Since s <= 2r, the first term is <= sqrt2. The second is <= sqrt(2(1+r)/r) <= sqrt6 for r >= 1/2. Hence W(y) <= W(x)(1 + L|x-y|/W(x)) <= W(x)(1+L|x-y|), because W >= 1.
Check (a few seconds, grid up to r = 1e5): the observed max is 1.443 < 1.932.

**Lemma BS (local Biot-Savart) [P].** Let Delta psi = omega on a disk B(x,rho) inside the domain, u = grad^perp psi. Then for every constant c,
  |u(x)| <= (4/(pi rho)) sup_{dB}|psi - c| + (2 rho/3) sup_B |omega|.
Proof: use the Green representation on the disk. The harmonic part satisfies the sharp gradient bound |grad h(0)| <= 4M/(pi rho). The volume part has |grad_x G_D(0,y)| = (1/2pi)(1/|y| - |y|/rho^2), whose integral over B_rho is exactly 2rho/3.
Weighted form: take rho = theta W(x) with theta = 1/(2L) = 0.259. By Lemma W, W(y) >= W(x)/2 on B, so sup_B|omega| <= 4 W(x)^-2 ||omega||_{W^2}. This gives
  W(x)|u(x)| <= (4/(pi theta)) sup_{dB}|psi-c| + (8 theta/3) ||omega||_{W^2} = 4.92 osc_B(psi)/2 + 0.690 ||omega||_{W^2}.
So **C_BS = max(4.92, 0.69)** relative to the norm ||psi||_osc + sup W^2|omega|, where ||psi||_osc = sup_x osc_{B(x,theta W)} psi.
- For k>=1, osc psi_k is bounded uniformly. The total circulation of harmonic k>=1 vanishes: d/dt of the integral of omega equals minus the contour integral of d_tau p, which is 0 on the body. So psi_k has no log r term [C: standard far-field expansion; exponential localisation of omega_k from GALDI_B].
- Near the body, where B(x, theta W) is not inside the domain, one needs a boundary gradient estimate. That constant is NOT explicit here [open].
- The old component sup|psi|/r does NOT give |u| <= C W^-1: from Lemma BS it gives only |u| = O(1). This is why X now carries u itself.

**Lemma B (bilinear, R-independent) [P].**
  ||B(v,w)||_Y <= ||v||_X ||w||_X, and ||B(v,v)-B(w,w)||_Y <= (||v||+||w||)||v-w||.
Proof: a pointwise count of the weights W^2 * |u_j| * |omega_{k-j}|:
- j != 0, k-j != 0: W^2 W^-1 W^-2 = W^-1 <= 1
- j = 0, k != 0: W^2 W^-1 W^-2 <= 1
- j != 0, k-j = 0: W^2 W^-1 W^-1 = 1
- j = k = 0: W^2 W^-1 W^-1 = 1
Summing over j (a convolution) gives the l^1 x l^1 -> l^1 bound. There is no sup W factor and no dependence on R. The worst cases carry no margin, but margin is not needed.
Consequence: in the NK Lipschitz constant, 2(C_BS+1) becomes **2** with respect to (X,Y). The C_BS factor moves into the linear link between the FD psi-unknowns and X; see section 4.

**Lemma O1 (k>=1 Oseen inverse in the new pair) [C, constant explicit given the kernel].** Write K_lambda for the time-harmonic Oseen vorticity kernel at lambda = ikOmega, and E_lambda for its velocity kernel. Both decay exponentially: |grad K_lambda(z)|, |grad E_lambda(z)| <= A_k |z|^-1 e^{-c_k|z|}, with c_k ~ nu k^2 Omega^2 (D3 line 88).
Using div-form data and Lemma W, W(x)^m <= W(y)^m (1+L|x-y|)^m. Then
  sup W^m |grad K * F| <= [ int |grad K_lambda(z)|(1+L|z|)^m dz ] sup W^m|F|.
For m=2 this gives ||omega_k||_{W^2} <= M_k^omega ||F||_Y, with
  M_k := A_k * 2pi * int_0^inf (1+Lt)^2 e^{-c_k t} dt = 2pi A_k [1/c_k + 2L/c_k^2 + 2L^2/c_k^3].
The same bound with E gives W|u_k| <= W^2|u_k| <= M_k^u ||F||.
- Base-flow terms (w.grad)zeta and (v.grad)omega_U are treated by the D3 perturbation, now in divergence form: div(w zeta) and div(v omega_U), with W^2|w zeta| <= C_U W^-1 * W^2 ... <= C_U ||v||. The smallness comes from sup_{r>R}|w| -> 0 (GALDI_B section 96), so it survives the change of norm.
- A_k and c_k are cited, not computed. **Warning:** c_k is small (nu k^2 Omega^2 ~ 1e-3 to 1e-2), so the 2L^2/c_k^3 term makes M_k large: roughly 1e6 to 1e9. This is honest but useless as a direct NK constant. The per-k inverse used in NK must be the certified FD inverse on r<R, and the kernel bound is used only for the tail (D3 Delta_R).

**Lemma O0 (k=0 steady Oseen inverse, W^2 flux -> W^1) [E, exponent-level only].** Need: sup W|u_0| + sup W|omega_0| <= M_0 sup W^2|F| for omega_0 = grad K_0 * F and u_0 = grad E_0 * F, with the steady 2D Oseen kernels satisfying |grad K_0|, |grad E_0| <~ W(z)^-2 e^{-c s(z)} away from 0 and |z|^-1 near 0. Region count for x in the wake at distance X:
- y near 0: W(x)^-2 * int_{|y|<X/2} W^-2 ~ X^-1 * sqrt X
- y near x: W(x)^-2 * int_{|z|<X/2}|grad K| ~ X^-1 * sqrt X
- y along the wake: int t^-1 (X-t)^-1 min(sqrt t, sqrt(X-t)) dt ~ X^-1/2
All three are ~ X^-1/2 = W^-1: **bounded, with no margin and no log**. Off the wake every term is <= r^-3/2 << W^-1 = r^-1.
This is the analogue of Farwig's anisotropic convolution lemma (Farwig 1992; Galdi Ch. X), but not a proof. The constant M_0 is NOT explicit. Borderline exponents mean a missing log anywhere would break it. **This is the main open item.**
The net-force (Stokes-paradox) term from the body enters only through the DtN/boundary rows, as a * E_0(x) with |E_0| <~ W^-1, so it lies in X_0 with a finite constant. This matches D3 line 129, where psi/r was the wrong component, not W.

## 3. Verified checklist against the item
- (i) Biot-Savart: [P] Lemma BS with explicit constants 4/(pi theta) = 4.92 and 8 theta/3 = 0.69, theta = 0.259, L = 1.932, for disks inside the domain. It needs the osc-psi norm, which is valid for k>=1 by the circulation argument. For k=0, u_0 is placed in X directly, so no C_BS is needed. The near-body boundary constant is open.
- (ii) Bilinear bounded X x X -> Y independently of R: [P] with constant 1 (Lemma B).
- (iii) Linear estimates still hold:
  - k>=1: [C] Lemma O1 (free weights, explicit formula, cited kernel constants).
  - k=0: [E] only, Lemma O0 (exponents check out, borderline, constant not proved).
  - D3's truncation estimates (the R^-1/2 rates) were derived for W^4 data and must be redone for W^2 flux data. Heuristic: the full-space integrals in O0 converge, so the r>R tail -> 0, but the rate is unproven and could be as slow as R^-1/2 or worse [E].

## 4. What changes downstream
- The FD certificates (d5fast per-k inverses) are in the OLD norms: psi/r and W^2 omega, with data W^4 g. The NK constants b = ||L^-1||_{Y->X} need re-certification with:
  - data = discrete flux F with weight W^2, assembled in conservative form. The discrete identity u.grad(omega) = div_h(u omega) requires div_h u = 0 on the FD grid, and omann.py's discrete convection form has not been checked for this;
  - output W|u_h| + W^m|omega|.
- MORNING_RUNS: **no entry proposed.** A re-certification run would give numbers, but it would not close a stated gap with certainty: the k=0 continuum lemma O0 is unproven and the D3 tail must be redone. Under the standing rule it does not qualify, and there is no referee agreement.

## 5. Remaining
1. Prove Lemma O0 with an explicit M_0: a Farwig-type anisotropic convolution with a weight pair that is borderline in the wake.
2. Redo D3 Delta_R and the DtN-row estimates for W^2 flux data.
3. Get a boundary gradient constant for Lemma BS near r=1/2.
4. Check that the FD convection is in conservative form (div_h u = 0) so that discrete B matches Lemma B.
5. Only then: a MORNING entry re-certifying the per-k inverses in (X,Y), if the referee agrees.
