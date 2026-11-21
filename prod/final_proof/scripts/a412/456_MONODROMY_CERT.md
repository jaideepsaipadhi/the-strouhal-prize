# 456 — The monodromy certificate: consolidated statement, proofs, status (supersedes the sketches in 446–455)

Status labels: **[P]** proved here (complete argument), **[C]** proved conditional on a stated hypothesis,
**[N]** numerical/estimate only, **[O]** open.  Every item of 446–455 is re-stated here; corrections are flagged **(corr.)**.

---------------------------------------------------------------------------------------------------------------
## 0. What the certificate has to deliver

The Newton–Kantorovich proof of the periodic orbit needs, besides the residual Y = |F(x̄)|, a bound
b ≥ |DF(x̄)⁻¹| for the bordered (phase + Ω) linearisation about the approximate orbit x̄. The space-time route bounds
DF⁻¹ in a harmonic basis; its certified core was estimated at 5·10⁵–10⁶ unknowns (446). This document replaces that by a
bound obtained from the one-period map (monodromy) of the linearised equation.

Linearisation (velocity form): v_t + U·∇v + v·∇U − νΔv + ∇p = f, div v = 0, v = 0 on r = 1, v → 0 at ∞,
U(t,x) = Ū(t,x) the orbit's total velocity (T-periodic, T = 2π/Ω). Vorticity form: w = curl v,
w_t + U·∇w + v·∇Ω̄ − νΔw = curl f, v = BS(w) with no-slip.

---------------------------------------------------------------------------------------------------------------
## 1. Reduction of the periodic problem to the monodromy  [P]

Let X be a Banach space of disturbance states on which the linear evolution Φ(t,s) of the homogeneous equation is a
strongly continuous evolution family, and let M = Φ(T,0).

**Lemma 1.1 (Floquet reduction).** For f with ∫₀ᵀ|Φ(T,s)f(s)|_X ds < ∞, the T-periodic problem has a unique mild
solution iff 1 ∉ σ(M); then v(0) = (I − M)⁻¹ g, g = ∫₀ᵀ Φ(T,s) f(s) ds, and
  sup_t |v(t)|_X ≤ Φ* ( |(I − M)⁻¹| Φ* + 1 ) T sup_t |f(t)|_X,   Φ* = sup_{0≤s≤t≤T} |Φ(t,s)|.
*Proof.* Mild solutions satisfy v(T) = Mv(0) + g; periodicity v(T) = v(0) ⇔ (I − M)v(0) = g. Uniqueness/existence of
v(0) ⇔ invertibility of I − M; the bound is Duhamel's formula. ∎

**Lemma 1.2 (bordering the phase).** For the exact orbit, ∂_tŪ gives Mφ = φ. If 1 is an algebraically simple
eigenvalue of M and the phase functional ℓ satisfies ℓ(φ) ≠ 0, the bordered map (v(0), δΩ) ↦ ((I − M)v(0) − δΩ ψ, ℓ(v(0)))
(ψ = ∂_Ω of the period map) is invertible, with inverse bound computable from |(I − M)⁻¹| on ker ℓ and |ℓ|, |ψ|.
For the approximate orbit x̄ the eigenvalue sits near 1 and the same bordered inverse is obtained by perturbation.
*Proof.* Standard Lyapunov–Schmidt on the simple eigenvalue (Vanderbauwhede); the perturbation is finite rank. ∎

**Lemma 1.3 (finite-rank splitting).** If M = M_c + R with M_c of finite rank on a subspace E and |R| ≤ ρ < 1, then
(I − M)⁻¹ exists iff the n×n Schur complement S = I_E − Π_E M_c (I − R)⁻¹|_E… is invertible, and
|(I − M)⁻¹| ≤ (1 + |M_c| |S⁻¹| / (1 − ρ)) / (1 − ρ).  *Proof.* Woodbury identity. ∎

So the certificate is: (a) enclose M on a finite-dimensional part (validated integration of finitely many columns),
(b) prove |R| ≤ ρ < 1 on the rest, (c) invert a small dense S in interval arithmetic.

---------------------------------------------------------------------------------------------------------------
## 2. Zones

  Z1 near field 1 ≤ r ≤ b (b ≥ 7, see §6), Z2 mid field r ≥ a (a < b), x ≤ X (X = 100…200), Z3 far wake x > X.

### 2.1 Z3: far wake as a periodic slave  [C]
Z3 has no per-period contraction (OU decay e^{−T/(2x)} ≈ e^{−0.04} at x = 200) but is causal (receives data at x = X,
feeds back only through Biot–Savart). It is inverted in the time-periodic frame by the group-A far-wake inverse
(ledger: Γ ≈ 1.68 at R0 = 200; constants rigorous per referees 3–8, Theorem A still conditional on its own open items).
Hypothesis H3: Theorem A holds with the interface data (w, w_y, w_yy, w_x, u′ on |y| ≤ 22.6) at x = X.

### 2.2 Z2: weighted vorticity energy  [P] for the identity, [C] for the contraction
Weight ρ = e^{−φ}, φ = η·min(x, X) (capped: **(corr.)** an uncapped e^{−ηx} admits vorticity growing like e^{ηx}
downstream, whose Biot–Savart velocity diverges).

**Lemma 2.1 (weighted identity).** For w supported in Z2 (smooth, decaying),
  ½ d/dt ∫ρ²w² = −η∫_{x<X} U_x ρ²w² − ν∫ρ²|∇w|² + 2ν∫ρ² w ∇φ·∇w − ∫ρ² w (v·∇Ω̄) + (cutoff terms)
and 2ν∫ρ²w∇φ·∇w ≤ ν θ∫ρ²|∇w|² + (νη²/θ)∫ρ²w².
*Proof.* Multiply by ρ²w; advection: −∫ρ²wU·∇w = ½∫w²U·∇ρ² = −∫ρ²w²U·∇φ (div U = 0), and U·∇φ = ηU_x on x < X,
0 beyond; diffusion by parts with ∇ρ² = −2ρ²∇φ; Young. ∎

Consequence (free part): with U = e₁ the weighted operator's spectrum is shifted by η(1 − νη) (conjugation w = e^{φ}q:
νΔq − (1 − 2νη)∂ₓq − η(1 − νη)q on x < X)  [P].

**Obstruction to contraction at low modes [N].** The coupling −∫ρ²w(v·∇Ω̄) is not absorbed by ηU_x at low
wavenumbers: measured sup|∇Ω̄| = 0.67 (wake, x 6–20), 0.23 (20–50), 0.058 (50–97) vs ηU_x ≈ 0.014 (η = 0.02).
**Lemma 2.2 (high-mode absorption) [C].** If w_Q has local wavenumber ≥ ξ in the sense |BS(w_Q)|_{L²(ρ)} ≤ ξ⁻¹|w_Q|_{L²(ρ)}
(hypothesis HQ: a localised Fourier/Littlewood–Paley split compatible with the weight), then the coupling on Q is
≤ sup|ρ∇Ω̄| ξ⁻¹ |w_Q|², absorbed when νξ³ > sup|∇Ω̄| (with the dissipation νξ²|w_Q|² from Lemma 2.1).
Thresholds ξ = 2.6 / 1.8 / 1.1 on the three bands → Weyl count of the complementary low part ≈ 270  [N].

### 2.3 Z1: near field — fully discretised, NOT handled by energy
**Finding (455) [P, negative].** A partition-of-unity glue produces J_pres = 2∫χχ′ p v_r on the annulus. Its wall part
p_w (harmonic, ∂ₙp_w = ν∂_τω on r = 1, modes c_m r^{−|m|}, |c_m| = ν|ω_m(1)|, m = 0 absent) depends on the WALL VORTICITY,
which is not bounded by the energy norm (needs ~3/2 derivatives), and cannot be recovered by smoothing: at the H¹
level advection is not dissipative (growth rate 2U²/ν ≈ 71; Duhamel around the decaying semigroup with B^{1/2}-bound
U/√ν ≈ 6 gives Mittag-Leffler growth). **(corr.)** 454's "O(ν) additive" claim is withdrawn.
**(corr. of 455)** Discretising Z1 does not by itself remove this: the discretisation tail also has wall vorticity.
What does remove it: **glue by overlapping Dirichlet subproblems, not by a cutoff energy** (§3) — the pressure then never
enters an energy identity (test functions are divergence-free and vanish on every boundary of Z1).

**Lemma 2.3 (Z1 tail on a Dirichlet annulus) [P].** On D = {1 < r < b} with v = 0 on BOTH circles, let Π_N be the
spectral projector onto the first N Stokes eigenfunctions, λ_{N+1} the next Stokes eigenvalue, T = I − Π_N. Then for
the homogeneous Dirichlet problem,
  ½ d/dt |Tv|² ≤ −(νλ_{N+1} − s̄)|Tv|² + |⟨U·∇Π_N v + Π_N v·∇U, Tv⟩|,   s̄ = sup_{D,t} λ_max(S),
with NO term in U (advection U·∇Tv is skew in L² because U·n = 0 is NOT needed: Tv = 0 on ∂D).
*Proof.* Pair the Leray-projected equation with Tv ∈ V (div-free, zero trace): pressure drops; ⟨−νΔv, Tv⟩ =
ν⟨A_S v, Tv⟩ = ν⟨A_S Tv, Tv⟩ ≥ νλ_{N+1}|Tv|² (T commutes with A_S); ⟨U·∇Tv, Tv⟩ = ½∫ U·∇|Tv|² = −½∫|Tv|² div U = 0
(boundary term vanishes since Tv = 0 on ∂D); ⟨Tv·∇U, Tv⟩ = ⟨S Tv, Tv⟩ ≤ s̄|Tv|²; the rest is the Π_N v coupling. ∎
Size: s̄ = 3.26 (wall) → need νλ_{N+1} > 3.26 + δ, λ_{N+1} > ~83; Weyl λ_N ≈ 4πN/|D|: |D| = π(b²−1) = 25 (b = 3)
→ N ≈ 165; b = 6: |D| = 110 → N ≈ 730; b = 7 (required by the bubble, §6): |D| = 151 → N ≈ 1.0·10³ [N].  **This replaces 455's "U/ν = 30 resolution" estimate (1.8·10³–7·10³):
the U ξ term was an artefact — at the L² level it is skew.**  Certified Z1 size ≈ 1.0·10³ columns (b = 7).

---------------------------------------------------------------------------------------------------------------
## 3. Gluing by overlapping Dirichlet subproblems  [C]

Z1 problem on D = {1 < r < b} with Dirichlet data v = g on r = b; Z2∪Z3 problem on {r > a} with data from Z1 at r = a.
**Lemma 3.1 (interface data are finite rank + small) [P].** On r = b the velocity induced by vorticity outside r ≥ c
(c > b) is harmonic in r < c; its complex expansion u₁ − iu₂ = Σ_{n≥0} c_n z^n, c_n = −(1/2πi)∫ w(y) y^{−n−1} dA, has
remainder after n₀ terms ≤ (b/c)^{n₀+1}/(1 − b/c) · (1/2π)∫_{|y|≥c}|w|/|y|. In the capped weight
∫_{|y|≥c}|w|/|y| ≤ (∫_{Z2,|y|≥c} ρ⁻²|y|⁻²)^{1/2} |ρw| < ∞ (ρ⁻² = e^{2η min(x,X)}: decays upstream, bounded
laterally, the integral converges); for the Z3 part the algebraic group-A norm gives the same.
**(corr.)** The circulation argument of 452 is unnecessary: a point vortex outside induces a regular field inside,
captured by c₀. (It is still true and used nowhere: for v ∈ L²(exterior), ∫w = 0.)
So the far→near coupling is rank 2n₀+2 (c = 2b gives (1/2)^{n₀+1}; n₀ = 20 → 10⁻⁶) plus a small remainder. The
vorticity in a < r < c is in the overlap: computed by Z1 in its part, by Z2 in the rest.
**Hypothesis H4 (Schwarz contraction):** the overlapping Dirichlet–Dirichlet iteration between Z1 and Z2∪Z3 contracts
over one period. **[O]** — needs: the time derivative of interface data enters the Z1 lift (∂_t g), to be handled in the
weak (H^{1/2}, L²(0,T)) setting; the Z1→Z2 data at r = a are computed (Z1 is enclosed).

---------------------------------------------------------------------------------------------------------------
## 4. Size of the certificate (current best, all [N])
  Z1 Stokes-tail block (Lemma 2.3) with b = 7 (bubble, §6): |D| = 151, λ_{N+1} > 83 → N ≈ 1.0·10³ columns;
  Z2 low wake modes (Lemma 2.2): ≈ 270;  multipole coupling: ≈ 40 functionals;  phase border: 1.
  TOTAL ≈ 1.3·10³ validated one-period linear integrations + a ≈ 1.3·10³ dense Schur block.
  Numerical monodromy (447, scoping FD model): multipliers 0.63, 0.47, 0.42 … off the phase pair; ‖M‖ ≈ 6.5;
  ~5 singular values > 1.  On 256 cores: minutes (float), ~hours validated.

## 5. Open items, in order
1. H4: Schwarz contraction for the Z1 / Z2∪Z3 overlap over one period (the one structural gap left).
2. HQ / Lemma 2.2: a rigorous high/low split in Z2 compatible with the capped weight (localised Littlewood–Paley or
   a weighted Stokes-type comparison operator), with an eigenvalue count replacing Weyl.
3. Rigorous Stokes eigenvalue enclosure on the annulus D (λ_{N+1}) — standard (Bessel + interval).
4. Interval-rigorous orbit sups: s̄ on D, sup|ρ∇Ω̄| on Z2, U_x lower bound on Z2 (453 has sampled values).
5. H3 (group-A Theorem A) remains conditional on its own ledger items.
6. Validated linear integrator for one period (columns of M on E) — the main code.
7. Phase-mode sanity in a consistent model (the FD scoping model has the pair 1.013 ± 0.178i).

## 6. Self-referee notes
- Lemma 2.3 is the key correction of this round: it removes the U/ν resolution requirement and also the wall-trace
  obstruction inside Z1, because Z1 is a Dirichlet domain (no cutoff, no pressure in the identity). The price is H4.
- Lemma 2.1's capped weight makes U·∇φ discontinuous at x = X (φ is Lipschitz, not C¹): the identity holds in the weak
  sense; a smoothed cap φ = η·g(x), g′ ∈ [0,1], gives damping ηg′U_x ≥ 0 and changes nothing.
- U_x < 0 (recirculation, Lemma 2.1 anti-damping): CHECKED on the orbit — U_x < 0 at some phase for x ∈ [1.01, 6.15],
  r ≤ 6.16; mean-flow bubble ends at x = 6.01 on the axis.  => b ≥ 7 is REQUIRED (b = 3…6 of §2.3/§4 is too small).
- Lemma 1.3's Woodbury bound needs |R| < 1 in the SAME norm in which M_c is enclosed; Z1 (L² velocity), Z2 (weighted L²
  vorticity), Z3 (sup-type) are different norms — the composite norm is a weighted sum; the cross-norm constants
  (velocity ↔ vorticity via Biot–Savart on the overlap) must be written out with H4.
