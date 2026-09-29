# The omega0 grad-perp psi0 Lipschitz term and the k0x inverse, re-posed in the group-A norm (Sept 26, by hand)

## Diagnosis
Both blockers are artifacts of measuring the k=0 EXTERIOR perturbation in weighted-sup norms (W|omega|, W|grad psi| with a capped W-hat):
- The assembly team showed the k0x sup-norm pair has b0 = infinity (whole plane).
- The ratio W/W-hat is unbounded in the wake, so L_ext = infinity for omega0 grad-perp psi0.
Group A no longer uses that norm for x > R0. The k=0 exterior is solved in similarity variables
  (tau = ln x, eta = y/sqrt(nu x), u = x^{-1/2} f, omega = x^{-1} nu^{-1/2} phi)
with the energy norms of Theorem A: sup_tau ||k||_H, the form norm, and the second level Gamma_1, in the three-zone capped weight.

## Claim 1: the k=0 exterior inverse is Theorem A. The k0x pair is retired.
b0 := ||(k=0 exterior block)^{-1}|| in the A-norm = Gamma-chain constants (1.681 / 3.37 / 2.25 at R0=200) plus the f0 part. The data enter through the curl-data norm (|curl g| <= W^{-4}, plus D1).
Option (a) (the k0x sup pair) is not needed.

## Claim 2: the quadratic k=0 term has the SAME structure as the deficit coupling eps M, with eps replaced by the perturbation amplitude.
In similarity variables:
- the base-deficit coupling is A e^{-tau/2} M[G] f;
- the quadratic term u'.grad u' (equivalently omega' u'-perp in vorticity form) is e^{-tau/2} M[f] f, the same bilinear form with G replaced by f.
So D^2F(k=0, k=0) is bounded by
  ||e^{-tau/2} M[f1] f2||_(A-data) <= R0^{-1/2} C_M ||f1||_A ||f2||_A,
where C_M is built from the same Gaussian-moment constants as C_T0 and C_L. The Gaussian factor G is replaced by f1, which is controlled in sup by Agmon (sup|f| <= 1.375 |h|_inf <= ...) and in form norm via Gamma_1.
Lipschitz constant is FINITE and carries a factor R0^{-1/2} = 0.0707.
Why it was infinite before: omega0 grad-perp psi0 ~ x^{-3/2} in the wake, which is not <= W^{-4} ~ x^{-2}. But in similarity variables the extra x^{1/2} is exactly the e^{-tau/2} that the OU energy method absorbs; the sup-W^{-4} data norm is the wrong norm for the k=0 exterior.

## Claim 3: cross-harmonic couplings
- (k = +-1) x (k = -+1) -> k=0 (Reynolds stress): the k != 0 wake modes decay like e^{-x/(2 nu Omega^2 ...)}, with length ~91-182. So their products lie in any polynomial data norm, including curl plus D1. The constant is fixed by sup of W^p |v1| |grad v1| on r >= R0 (from xbar and the k != 0 X-norm).
- k=0 x k=+-1 -> k=+-1: the k=0 exterior perturbation is bounded pointwise (x^{1/2}|u| <= sup|f| via Agmon), so multiplying a k != 0 sup-weighted function stays in the k != 0 data space. The gain is x^{-1/2}.
These give L_ext as an explicit sum. The interfaces between the A-norm (x > R0, k = 0) and the X-norm (interior, k != 0) are the item-5 trace constants.

## To do (constants)
(i) C_M for M[f1] f2 in the phi-variable, first and second level.
(ii) Agmon/sup conversions for the A-norm (have 1.375 and |h|^2 <= 2||h|| ||h'||).
(iii) the Reynolds-stress curl + D1 data constant in terms of the k=+-1 X-norm.
(iv) the k=0 -> k != 0 multiplier constant.
(v) re-audit which ASSEMBLY_LOG items (E1, E2, R1/R2, B_out, E_n0) become moot.

## Constants (round 1)
(Sept 26, by hand + `lipk0_consts.py`: sympy/mpmath, plus scipy float quadrature for one mass integral, about 4 s.) R0 = 200, nu = 0.04, A = 2.14392, eps0 = 0.15160. phi-variable, capped gap g = 0.9078, a_g = 0.533 (Round 7a). The gap-1 values are given in brackets.

### 1. Claim 2: verified exactly at BL level, in polarised form
Deficit U = 1 - x^{-1/2}F(tau,eta), with F = A G + f, and V = int_0^y w_x. Exactly:
  F_tau - L F = e^{-tau/2} N(F),   N(F) = -F^2/2 + F F_tau - F' int_0^eta F_tau.
This was checked in sympy at 4 points (residual 1e-33), using an odd stream profile so that no integrals appear. N is quadratic, N(F) = B(F,F), with
  2B(a,b) = -ab + a b_tau + b a_tau - a' int b_tau - b' int a_tau.
- Linear part: since G_tau = 0, 2B(AG,f) = A M[G] f. This is the round-3 coupling.
- Quadratic part: e^{-tau/2} B(f,f), so D^2F(f1,f2) = e^{-tau/2} 2B(f1,f2).
- Claim 2 therefore holds with M[f1] f2 read as the POLARISED form. There are two extra terms, f2 d_tau f1 and -f2' int d_tau f1, which vanish when f1 = G. They have the same type as the other terms.

phi form (d_eta):
  D^2F_phi(f1,f2) = e^{-tau/2} [ -(phi1 f2 + f1 phi2) + f1 phi2_tau + f2 phi1_tau - phi1' int_0^eta f2_tau - phi2' int_0^eta f1_tau ].
Taking f1 = AG recovers eps (T~ phi_tau - G~ phi). This matches Round 6.
Scope: this is BL level. The Biot-Savart defect of v' inside the quadratic term (relative O(sqrt(nu/x)), as in item 3) is NOT included.

### 2. C_M (energy part x energy part). Only three constants enter, and all are weight-robust.
(phi is odd and f = -int_eta^inf phi. Each constant is dominated by zone 1 of the capped weight. The zone-2 and zone-3 contributions are < e^{-100} for gamma > 3.)
- sup|f| <= c_f ||phi||_w, with c_f = pi^{1/4}/sqrt2 = 0.941396.
- sup_eta |int_0^eta f_tau| <= int_0^inf t|phi_tau| <= c_T5 ||phi_tau||_w, with c_T5 = (int_0^inf t^2 e^{-t^2/4})^{1/2}/sqrt2 = 1.331335.
- ||phi'||_w^2 <= Q_w(phi) + ||phi||_w^2. This is exact in zone 1. In zones 2 and 3 the ground-state form gives 2m'^2 + m'' - eta m'/2 + 3/4 <= 1. The m' jump at eta_3 has the right sign.

A-norm components: n0 = sup_tau ||phi||_w, n1 = sup_tau ||phi'||_w, m2 = sup over unit windows J of (int_J ||phi_tau||_w^2)^{1/2}.
Data norm D = sup_J (int_J ||S||_w^2)^{1/2}. This one norm feeds both levels, since ||Lam'^{-1/2}S|| <= g^{-1/2}||S||.

Bound:
  ||D^2F(f1,f2)||_D <= R0^{-1/2} [ c_f(2 n0 n0' + n0 m2' + n0' m2) + c_T5(n1 m2' + n1' m2) ].
Constants:
- max-norm: C_M = 4c_f + 2c_T5 = 6.428, which gives 0.4545 after the factor R0^{-1/2}.
- sum-norm n0 + n1 + m2/lam, with lam = sqrt2 optimal: C_M = 2c_f = 1.8828, which gives **0.1331**.
First level: the same bound applies divided by sqrt g (1.050). No Agmon step is needed for sup|f|. The level-2 Agmon step appears only in the multiplier constants of section 3.

**b0 replacement (window data D -> A-norm, homogeneous trace).** Derivation:
- sup Q_k^{1/2} <= Gw D, with Gw = [(1-a)(1-e^{-(1-a)g})]^{-1/2} = 2.489 [2.305].
- n0 <= Gw/(sqrt g (1 - eps0 T~)) = **3.502 [3.090]**.
- n1 <= (Gw^2/(1 - eps0 C_T~)^2 + n0^2)^{1/2} = **4.953 [4.480]**.
- int_J ||L_phi k||^2 <= (Gw^2 + 1/(1-a))/(1-a), so window ||L_phi k|| <= 4.226.
- phi_tau = (I - eps T~)^{-1}(k_tau - (eps/2) T~ phi) and ||k_tau|| <= (1+a)||Lk|| + ||S||. Hence m2 <= **11.085 [10.106]**.
Resulting constants:
- b0_A = n0 + n1 + m2/sqrt2 = **16.30 [14.72]** (sum norm).
- Z2_00 := b0_A C_M R0^{-1/2} = **2.17 [1.96]**. In the max norm it is 5.04.
The flux-mode leak is not in n0: k is flux-free, and ||phi|| <= ||k||/(1 - eps0 T~) is taken in H.

### 3. Claim 3 constants
**(3a) k=0 -> k=+-1 multiplier (energy part).** This is the R-b flux monomials of the k=+-1 row, "<= d a0" and "<= a1 e". Per unit D:
- sup|u'| <= R0^{-1/2} c_f n0 = 0.0666 n0 = **0.233 D**.
- sup|v'|. Since int_0^eta L f = phi + eta f/2, the BL transverse velocity is v' = nu^{1/2} x^{-1} V, with V = phi + eps int_0^eta M[G]f + int_0^eta s. Using int_0^eta (G f_tau - G' int f_tau) = G Phi - 2 int_0^eta G' Phi:
  sup|V| <= [sqrt(n0 n1) + 0.4272 n0 + sup|int s|]/(1 - 3 eps0),  1 - 3 eps0 = 0.5452.
  This is pointwise in tau at level 2, with sup|phi|^2 <= n0 n1, and it needs no phi_tau. So sup|V| <= 10.38 D and **sup|v'| <= 1.0e-3 sup|V| = 0.0104 D**.
- Energy-part v0 is FINITE, and it gains nu^{1/2}/R0. This is the energy-part half of E_n0.
- e = sup W|omega'| <= nu^{-1/2} R0^{-1/2}(1 + 1/R0) sqrt(n0 n1 + 0.0715 n0^2/2) = 0.3553 x 4.218 = **1.50 D**. This is the weighted Agmon step, with p = (1 + nu eta^2/2)^2 <= w.
- Free part: sup|u0| <= C_W/sqrt(1+R0) = 0.158 ||g|| (7c.2).
- FAILS / OPEN:
  - sup W|omega0_free| needs an eta-weighted version of 7c.1's d_eta bound. It is not done.
  - v0_free needs the velocity of the free vorticity. This is Thm V C_v = 48.35 (W^2 flux data) together with the A1 source routing. It is not reconciled with the curl-data norm.

**(3b) Reynolds stress into k=0.** Use the Lamb momentum data g = sum_j omega_{-j} u_j^perp. Its curl is the vorticity source, and no derivatives appear.
- Lipschitz (h x h, R-b weights d = Ŵ^3 V, a1 = Ŵ^2 V, sigma = 1/4, h = 1): ||g||_{W^{-4}} <= sup [W^4/(Ŵ^5 V^2)] (d_h a_k + d_k a_h).
  - The ratio is 0.005 on the wake axis at x = 200.
  - Off the wake it is 35.5 at (0,200) and 141 at (-200,0). Upstream it grows like 0.707 r, so it is **UNBOUNDED**.
  - **This FAILS as posed.** The weight-7c data norm is too strong off-wake for R-b k != 0 products.
  - Repair (proposed): k=0 data weight min(W^4, Ŵ^5 V^2). With this weight C_RS = 1 exactly (Wiener sum, polarised).
  - Cost of the repair to 7c (FLOAT quadrature, not arb):
    - the upstream mass rises from 1.6e-4 to 2.68e-3, and the side mass from 8.0e-4 to 1.55e-3;
    - M_tot goes from 0.31512 to 0.31839;
    - sup|f0| goes from 0.6993 to **0.7058**, and sup|d_eta f0| from 0.6081 to **0.6120**;
    - the near parts are unchanged, because the off-axis weight is <= (1+s)^{-3} on the near slices.
  - 7c.2 (sup W|u0|) must be redone for the weaker upstream weight. OPEN.
- DtN-type linear coupling E_0n (x̄ x h). Here the exponential decay of x̄ can be used:
  C_RS(x̄) = sup_{r >= R0} W^4 (|omega̅_1|/(Ŵ^2 V) + |u̅_1|/(Ŵ^3 V)).
  On the axis, with decay e^{-(x-R0)/L} and L = 91-182, the prefactors are x^{3/4} -> 53.2 and x^{1/4} -> 3.76 at x = R0. This gives C_RS(x̄) <= 53.2 K_omega + 3.76 K_u, where K_* is the amplitude of the x̄ mode at r = R0 (not certified; x̄ is needed). Off-axis x̄ decay is ASSUMED.
- D1 part of the data norm, D1 <= sqrt(nu)(2 sqrt pi)^{1/2} sup_wake x^2 |d_y g|. It needs weighted sups of grad omega_{+-1} and grad u_{+-1}. The R-b X has only a C^alpha part, and grad u is a CZ-type quantity. **OPEN**: a k != 0 gradient row (Ŵ^3 V|grad omega_k|, plus H^1_loc on the wake strip) is required.

### 4. Assembly of L_ext (k=0 exterior contribution)
Norm: X_A = (energy: n0 + n1 + m2/sqrt2) ⊕ (free: M0 = sup|f0|, M1 = sup|d_eta f0|) ⊕ (flux border C).

**Linear inverse (the b0 replacement).**
- Energy sources: D -> 16.30.
- Data g in min(W^4, Ŵ^5 V^2):
  - free part: M0 + M1 <= 0.706 + 0.612;
  - energy part driven by eps M f0 (7a/7c, K_sup = 5.980, window W = 194.6): D_f0 = eps0 sqrt(W) = 2.115, so sup Q^{1/2} <= **5.27 ||g||** (was 7.2), and the energy part is 16.30 x 2.115 = 34.5 ||g||.
  - Total: b0_A(g) <= **35.8** (sum norm).
- The interface/A1 border and D1 are extra additive columns (Round 7b; ||b_Q|| <= 2.0e-3 |C|).

**Lipschitz pieces.**
| pair | constant | status |
|---|---|---|
| E x E -> k=0 | 0.1331 (sum norm); composed Z2_00 = 2.17 | PROVED (BL level; capped-weight transfer caveat (i) of 7a) |
| E x F -> k=0 | e^{-tau/2}[M0(n0 + m2) + M1 sqrt2 n0 + n1 sup\|int f0_tau\|]; sup\|int_0^eta f0_tau\| <= M1 + sup\|eta f0\|/2 + int\|g_s\| <= 0.61 + 7.9 + 0.39 (crude, via 7c.2) | PARTIAL. The term f1 phi0_tau needs window-L2(d eta, unweighted) of phi0'' (a strengthened D1'). The nu N f0 term is omitted. |
| F x F -> k=0 | must go to the Oseen side: sup min(W^4, ...) x^{-5/2} nu^{-1/2} \|q00\| <= 0.355 sup_eta (1 + nu eta^2/2)^2 \|q00\| | **FAILS as stated**: q00 contains phi0', phi0_tau (free vorticity gradients), which are not sup-bounded from L^inf data (BMO). The needed input is a Schauder/C^alpha constant for the free part. Putting it in the energy space instead costs e^{eta_c^2/8} (e^{50} at eta_c = 20), which is astronomical. |
| k != 0 x k != 0 -> k=0 | C_RS = 1 into min(W^4, Ŵ^5 V^2), then 35.8 | PROVED given the weight repair; D1 part OPEN |
| k=0 x k != 0 -> k != 0 | u: 0.0666 n0 (+0.158 free); v: 1.0e-3 sup\|V\|; e: 0.355 sqrt(n0 n1 + 0.036 n0^2) | energy part PROVED; free-part e and v OPEN |

**Statement.** b0 = inf is replaced by b0_A <= 16.3 (energy data) / 35.8 (Y_A data), and the E x E Lipschitz constant is 0.133 R0-scaled. It is finite, and the R0^{-1/2} factor is confirmed. L_ext is NOT yet finite in full, because the pieces F x F and E x F (f1 phi0_tau) need one derivative of the free part.

Suggested fix (not verified): shrink the Gaussian core to eta_c in [5.3, 8] and go straight to the polynomial zone |eta|^gamma with gamma in (7, 9).
- The Gaussian factor on free-part tails is then e^{eta_c^2/8} in [34, 3000].
- The whole free part enters the energy space, so the split f0/f1 is no longer needed for the quadratic term.
- The zone-3 potential (gamma-3)/4 - gamma^2/(4 eta_c^2) is >= 0.87 at eta_c = 6, gamma = 8.5.
- It needs a re-run of IMS and Gamma, and an eta-decay bound for phi0 (7c weighted).

### 5. ASSEMBLY_LOG open items: moot vs surviving
MOOT (the reason in every case: the x > R0 k=0 unknown is no longer measured in sup-W norms):
- asm-k0n-whatcap Ĉ_I = Ĉ_N = inf, and its log upper bound.
- R2 (log-weakened output).
- asm-rb-decide-weight and the rbw-optA / rbw-optB negatives (option (a) a0 in W, option (b) Ŵ(1+l)).
- The "j=0 Lip monomial W^2|omega0 grad psi0|" blocker, for the E x E part (now C_M).
- NIGHT k0-ls-dipole-oseen: b0 = inf in the k0x pair. The k0x pair is retired (Claim 1).
- asm-oseendtn E2 (c#_0 = 0 gives no k=0 bound): the k=0 exterior inverse is now Theorem A.
- ASM_THEOREM E1 (flux norm mismatch at k=0) on x > R0: the k=0 exterior bilinear is now measured in D / Y_A.

SURVIVING (with reasons):
- R1 (uncapped W data), as the data weight of the free part: 7c and Thm V use it. It is now modified to min(W^4, Ŵ^5 V^2), which is a NEW item from section 3b.
- The j=0 monomial for the free part (F x F, part of E x F): derivative loss, as above.
- E1 (What convention, asm-lip-weighted-residual) and the E1/Lemma-P interior k=0 rows. These concern r < R0 and k != 0, which the A-norm does not touch.
- E2 (R7 near-kernel, 1.8e-7 / 5.07e-8): unrelated to k=0 exterior.
- asm-oseendtn E1 (eps_k independent of k): k != 0.
- B_out. The k=0 exterior part of B_out is replaced by b0_A. What survives is the interface item, "f0 as a boundary-value object", i.e. report 8 item 1 together with the Lemma-C trace correction h. The cylinder term also stays.
- E_n0. The energy-part v0 is now finite with gain nu^{1/2}/R0 (section 3a). The free-part v0 (C_v and the A1 source routing), the velocity of h, and the C^alpha part of v0 survive. theta_0n (joint k in {0, +-1}) must be re-evaluated with b0_A = 35.8, C_RS(x̄) and ā1. This needs x̄.
- New: the D1 part of the Reynolds stress needs a k != 0 gradient row.
- New: 7c.2 redo under the weaker upstream weight.
- New: the quadratic Biot-Savart defect.
