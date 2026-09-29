# 13 — B4 L∞ step: k-scaling of the tail inverse in weighted sup norms

2026-09-27. x̄-free. Pure mathematics plus one float quadrature script, `scripts/b4_linf.py` (scipy, 0.6 s). Its numbers are labelled NUM: they are float, not interval, and are re-derivable in arb in the same way. No other file was edited.
Inputs: 09 §1 (Lemma CT, obstructions A/B, G1–G4), 04 (Lemma T), 02, B_REDUCTION B4, ASM_THEOREM §8.3–8.4 and §9.1 (rows a, b, c, d). 12_NORM_A1.md did not exist when this was written, so everything below is stated for a generic weight.

## 0. Verdicts

| item | status |
|---|---|
| K: kernel constants of (ikΩ − νΔ)⁻¹ in L∞ (N₀ = 1.7386, N₁ = 2.3901, exact identity for the velocity kernel) | PROVED (NUM constants) |
| S1: the \|k\|-weighted d-row is **not affordable** under flux-form data. Sharp loss √(\|k\|/νΩ) (Fourier lower bound) | PROVED (free space; transfers to QLQ for k ≥ K*) |
| S2: the \|k\|-weighted d-row is **not affordable** at the no-slip wall, even for pointwise data. The Stokes-layer vorticity is ∝ (νkΩ)^{-1/2} | PROVED (flat half-plane, exact Fourier solution); scaling-sharp |
| X-fix: replace d = Σ\|k\| sup w\|ω_k\| by **e = Σ\|k\| sup w_u\|u_k\|** (velocity) plus **d½ = Σ\|k\|^{1/2} sup w\|ω_k\|**, and write the Ω-term in flux form | PROVED consistent (Lip ≤ 1 structure kept; every data → row map k-uniform in the frozen model) |
| L: weighted-sup ω-rows for \|k\| ≥ K*, uniform in k, including the time-dependent drift U(t) (Neumann series in divergence form) | PROVED for the whole plane (far field). K* = (2 C_U^W N₁)²/(νΩ) ≈ 1.4e3–3.7e3 (INDICATIVE sups) |
| Window k₀ ≤ \|k\| < K* (k₀ ≈ 26–30) | **GAP.** The frozen-coefficient parametrix does NOT close at k₀: the drift is not small at the viscous scale (Péclet C_U ℓ_k/ν ≈ 2.5, Doppler parameter γ ≈ 6, frozen Oseen kernel range ≈ 17 ℓ_k ≈ 0.9) |
| Wall layer (G3) | route made exact at leading order (flat-layer formula; the wall drift IS small, G/(kΩ) ≈ 0.19). The Hölder remainder and the curvature term remain OPEN |

**Bottom line.**
- The premise "small transport at scale δ_k for large k" is false at k₀ ≈ 26. It holds only for k ≳ 10³.
- Independently of the drift, the |k| factor in the d-row is not affordable, for two reasons (S1, S2). X must be changed as in X-fix.

---

## 1. Setting and the generic weight
- The tail equation, vorticity row, harmonic k with |k| ≥ k₀: ikΩω_k − νΔω_k + Σ_j ∇·(U_j ω_{k−j}) + (u·∇Ω_U)_k = f_k + ∇·G_k.
  - f is the pointwise part of the Y data; G is the flux part (09 §1.3 option (i)).
  - U_j are the harmonics of x̄'s velocity. The zero extension of U into the disc is divergence-free (09 §1.4).
  - The stretching/nonlocal term u·∇Ω_U is kept in the data (it is G4 in 09 and waits on the a₁/e row). It is not treated here.
- The weight w: R² → [1, ∞) is only required to satisfy **(SM)**: w(x) ≤ c_w w(y) w(x−y). For Ŵ³V this is 09 §1.4 with c_w = (1+h)^{3/2}. For w = (1+|x|)^m, c_w = 1.
- For a kernel K put ‖K‖_{1,w} := ∫|K(z)| w(z) dz. Then by (SM), sup w|K*g| ≤ c_w‖K‖_{1,w} sup w|g|. This is the only property of w used, so every result below is norm-agnostic in this sense.

## 2. Lemma K (resolvent kernel constants) [PROVED; constants NUM]
Put ℓ_k := √(ν/(|k|Ω)). The whole-plane kernel of (ikΩ − νΔ)⁻¹ is G_k(x) = (2πν)⁻¹ K₀(e^{±iπ/4}|x|/ℓ_k). Scaling gives:
- ‖G_k‖₁ = N₀/(|k|Ω), with N₀ = ∫₀^∞|K₀(e^{iπ/4}s)| s ds = **1.7386**.
- ‖∇G_k‖₁ = N₁/√(ν|k|Ω), with N₁ = ∫₀^∞|K₁(e^{iπ/4}s)| s ds = **2.3901** (this agrees with B_REDUCTION).
- Weighted versions for w = (1+|z|)³ (NUM):
  - ‖G_k‖_{1,w}/‖G_k‖₁ = 1.406 at k = 26 and 1.090 at k = 400;
  - ‖∇G_k‖_{1,w}/‖∇G_k‖₁ = 1.340 and 1.076. Both → 1 as ℓ_k → 0.
- Lower bounds, from sup|multiplier| ≤ L∞ operator norm (test on plane waves):
  - ‖(ikΩ − νΔ)⁻¹‖_{∞→∞} ≥ 1/(|k|Ω);
  - ‖(ikΩ − νΔ)⁻¹∇·‖_{∞→∞} ≥ sup_ξ |ξ|/|ikΩ + ν|ξ|²| = 1/(2√(ν|k|Ω)).

  So N₀ and N₁ are within factors 1.74 and 4.8 of optimal.
- **Velocity identity (exact).** 1/(|ξ|²(ikΩ + ν|ξ|²)) = (ikΩ)⁻¹(|ξ|⁻² − ν(ikΩ + ν|ξ|²)⁻¹). Hence

  u_k = ∇^⊥Δ⁻¹ω_k = (ikΩ)⁻¹[K_BS*(f_k + ∇·G_k) − ν∇^⊥G_k*(f_k + ∇·G_k)],

  with K_BS the Biot–Savart kernel. **The velocity carries the full 1/(|k|Ω) gain in front of a k-INDEPENDENT static operator.** For pointwise data:

  |k|Ω sup w_u|u_k| ≤ C_BS(w_f → w_u)·sup w_f|f_k| + c_w N₁^w √(ν/(|k|Ω))·sup w|f_k|.

  C_BS(w_f → w_u) is the static weighted Biot–Savart constant, finite iff w_u/w_f decays fast enough (e.g. w_f = r³, w_u = r). It is a k-free symbol. For flux data, K_BS∇· is a Calderón–Zygmund operator. It is bounded on weighted C^α, not on L∞, so the constant C_R,α(w) is needed; it is k-free and is a symbol here.

## 3. The d-row verdict

### S1 (flux data) [PROVED in free space]
With data ∇·G_k, the multiplier bound in §2 gives

  sup |k||ω_k| ≥ (1/2)√(|k|/(νΩ)) · sup|G_k|

for suitable G (a plane wave at |ξ| = ℓ_k⁻¹). So **d = Σ|k| sup w|ω_k| cannot be bounded by any flux-form Y norm uniformly in k**. The loss is exactly √k, and it matches the Agmon loss recorded in 09 G2: that loss is not an artefact of the method.
- For k ≥ K*, the drift is a contraction perturbation (§5). So the lower bound transfers to QLQ with factor (1−q)/(1+q), using a wave packet supported far from the wall.
- Flux form is not optional: 09 §1.3 option (i), the only live NORM-a₁ repair, moves the bilinear monomials into G.

### S2 (no-slip wall, pointwise data) [PROVED on the flat half-plane]
Half-plane {y > 0}, vorticity/stream form: ikΩω − νΔω = f, Δψ = −ω, ψ = ∂_yψ = 0 at y = 0. Fourier in x (variable ξ), with κ(ξ) = √(ikΩ/ν + ξ²), Re κ > 0.
- ω = ω_free + ω_L. Here ω_free = even-reflection resolvent of f; its L∞ bound is N₀/(|k|Ω), with the same kernel mass.
- ω_L = A(ξ)e^{−κy}, a homogeneous solution.
- ψ_L(0) = 0 and ∂_yψ_L(0) = −A/(κ + |ξ|). So no-slip forces **A(ξ) = (κ + |ξ|)·s(ξ)**, where s = ∂_yψ_free(0) is the slip of the free part.
- At ξ = 0 this reduces to: ∫s dx = ∫∫ω_free = ∫∫f/(ikΩ) (Neumann resolvent conserves mass). Hence

  ∫ω_L(x,0) dx = √(ikΩ/ν) · ∫∫f/(ikΩ),  |·| = |∫∫f|/√(ν|k|Ω).

So for a fixed bump f with ∫f ≠ 0, the wall vorticity has integral of size (ν|k|Ω)^{−1/2} spread over an O(1) x-interval. That forces sup|ω_k| ≳ (ν|k|Ω)^{−1/2}, while the interior value is only ≈ 1/(|k|Ω).
- This is the Stokes layer: slip O(1/(kΩ)), thickness ℓ_k, vorticity slip/ℓ_k.
- **|k| sup|ω_k| ~ √k again. S2 needs no flux data and no drift.**

For the real cylinder the curvature and drift corrections are relatively O(ℓ_k) and O(G/(kΩ)) (§6), so they cannot cancel the leading term.

## 4. X-fix: the consistent row set [PROVED consistent at the level of k-scaling]
Replace the row d with two rows:
- **e := Σ_{k≠0} ρ^{|k|} |k| sup w_u|u_k|** (the |k|-weighted velocity row that 09 §1.3(i) already needs);
- **d½ := Σ_{k≠0} ρ^{|k|} |k|^{1/2} sup w|ω_k|**.

Also write the Ω-coupling in flux form, using ω = ∇·(−u^⊥): h_Ω∂_sω = ∇·(−h_Ω ∂_s u^⊥). The same holds for the column h_Ω∂_sω̄, which then needs Σ|k| sup w|ū_k| of x̄, a finite number.

Checks:
1. **Lip structure (ASM §9.1).** ‖h_Ω∂_s k_u‖_{flux} ≤ |h_Ω|·e(k). The J-monomials in flux form ω_j∇ψ_l need only unweighted-in-k sups (a, d½ ≥ Σ sup|ω|), and the Wiener product is unchanged. So Lip(DF) ≤ 1 survives, provided the weights w, w_u satisfy the pointwise product rules of whatever NORM-a₁ adopts. The time-weights are no longer (1+|k|) on ω, which removes the only |k| demand.
2. **Inverse scaling (frozen model, both data types, interior and wall):**

| data → row | interior | wall layer | uniform in k? |
|---|---|---|---|
| pointwise f → e (\|k\|u) | C_BS/Ω + O(k^{−1/2}) | slip is O(1/(kΩ)), layer u = O(slip) | yes |
| pointwise f → d½ | N₀/(Ω√k) | ~ 1/√(νΩ) (S2) | yes |
| flux G → e | C_R,α/Ω (Hölder) | same order | yes |
| flux G → d½ | N₁/√(νΩ) | same order | yes |
| either → b (sup w\|∇ω\|, no k weight) | ≤ N₁/√(νkΩ) resp. CZ(α) | ~ slip/ℓ_k² = O(1/ν) | yes (b is not k-weighted) |

So **X must be changed: the |k| factor moves from ω to u, and ω keeps |k|^{1/2}.** This is the maximal k-power the wall allows: |k|^{1/2} is sharp by S2, and |k| on u is sharp by the 1/(kΩ) lower bound. It is compatible with any spatial weight pair satisfying (SM) and the Biot–Savart pair condition.

## 5. Lemma L (far-field L∞ for |k| ≥ K*, uniform in k) [PROVED, whole plane]
Let Q_{K*} be the projection onto |k| ≥ K*. Put

  C_U^W := Σ_j ρ^{|j|}(1 + √(|j|/K*)) sup|U_j|,  q := c_w N₁^w C_U^W/√(νK*Ω).

If q < 1, then for ω = Q_{K*}ω solving the §1 equation on R² (no wall) with data (f, G):

  d½(ω) ≤ (1−q)⁻¹[ c_w N₀^w/(Ω√K*)·‖f‖_{pt} + c_w N₁^w/√(νΩ)·‖G‖_{fl} ],

where ‖f‖_pt := Σρ^{|k|} sup w|f_k|, and similarly for G.

*Proof.*
- ω_k = G_k*f_k + ∇G_k*(G_k^{data} − Σ_j U_jω_{k−j}), using div U_j = 0.
- Multiply by |k|^{1/2}, and use |k|^{1/2} ≤ |k−j|^{1/2}(1 + √(|j|/K*)) for |k−j| ≥ K*.
- Apply (SM) with the kernel norms of §2 and sum with ρ^{|k|} (submultiplicative).
- The drift term is ≤ q·d½(ω). Absorb it. ∎

**Size (INDICATIVE sups).** q = ½ needs K* = (2C_U^W N₁)²/(νΩ):
- 1650 (C_U = 1.0) and 3713 (C_U = 1.5) at Ω = 0.45;
- 1428 and 3213 at Ω = 0.52.

At k = 26, q = 3.7–6.0. This reproduces B_REDUCTION's "k ≳ 2000".

The e-row follows from the velocity identity (§2), applied with data f + ∇·(G − Uω). It needs C_R,α(w) and the b-row for the Hölder norm of Uω: PARTIAL, symbol-level.

## 6. Why the parametrix fails in the window k₀ ≤ |k| < K*, and what is left [GAP]
Freeze the drift U₀ = U(x₀). The kernel of ikΩ + U₀·∇ − νΔ is e^{U₀·x/2ν}(2πν)⁻¹K₀(|x|√(ikΩ/ν + |U₀|²/4ν²)).

In ℓ_k units it depends only on the **Doppler parameter γ := |U₀|²/(ν|k|Ω)**. Its L¹ mass is M₀(γ)/(|k|Ω) with M₀(γ) = ∫₀^∞ I₀(√γ r/2)|K₀(√(i+γ/4) r)| r dr (NUM):

| γ | 0 | 0.5 | 1 | 2 | 2.78 | 6.25 |
|---|---|---|---|---|---|---|
| M₀ | 1.739 | 2.011 | 2.317 | 3.015 | 3.624 | 6.704 |
| downstream range / ℓ_k | 1.41 | 2.51 | 3.33 | 5.20 | 6.93 | 17.5 |
| Fourier lower bound max(1, γ) | 1 | 1 | 1 | 2 | 2.78 | 6.25 |

At k = 26 and Ω = 0.45, γ = 2.8 (|U₀| = 1) or 6.25 (|U₀| = 1.5).

Two facts follow:
- **(i) The size is harmless for uniformity.** M₀ ≈ γ for large γ, i.e. ‖kernel‖₁ ≈ |U₀|²/(νk²Ω²). This DEcays in k. The Doppler resonance (U₀·ξ = −kΩ) costs a constant, not a power of k.
- **(ii) The locality is lost.** The kernel range is 17.5 ℓ_k ≈ 0.9 at k = 26. On that length the drift varies by G·0.9 ≈ 2. So the freezing error is not small, and the parametrix does not close.
  - Heuristic (ESTIMATE, not proved): the freezing error scales like G·L_w·N₁/√(νkΩ) with L_w ≈ 2.8γℓ_k, i.e. ∝ k^{−2}. It is ≈ 8 at k = 26, which suggests a Galilean parametrix closes only around k ≈ 100–150.

What would close the window (each is x̄-free):
- **(W1)** Enlarge the certified harmonic core to K_par ≈ 150 (if the Galilean parametrix is written and closes there) or to K* ≈ 2000. Cost: harmonic count × spatial size. The latter is likely infeasible.
- **(W2)** Finite-window lemma. For finitely many k, uniformity is not needed. Lemma CT gives local L² on unit discs, with decay inherited from the data weight. Then a local sup bound on discs of radius ℓ_k, with drift Péclet P = C_Uℓ_k/ν = √γ ≈ 2.5, via an explicit Moser/Green-function bound whose constant grows like e^{O(P)}.
  - The ℓ¹_k sum over the window costs at most √(K − k₀) by Cauchy–Schwarz from CT's ℓ².
  - This is the most promising route. Its explicit local constant is OPEN.
- **(W3)** A Lagrangian (characteristics) parametrix: transport by U exactly, viscosity perturbative at scale ℓ_k. It is natural because the obstruction is advective, but it is not started.

## 7. Wall (G3): what is now exact, what is open
- Near r = 1, |U| ≤ G·(r−1). So on the layer the local Péclet is G ℓ_k²/ν = G/(|k|Ω) ≈ 0.19 at k = 26 (G = 2.2, Ω = 0.45). **Unlike the interior, the wall drift IS perturbative at k₀.** With the relative curvature correction ℓ_k/1 ≈ 0.05, a flat-layer parametrix is locally justified at k₀. This is good news for G3.
- Leading term (exact, §3 S2): ω_L(·,0) = κ₀s + [(κ(ξ) − κ₀) + |ξ|]s, with κ₀ = √(ikΩ/ν).
  - The first term gives sup|ω_L| ≤ ℓ_k⁻¹ sup|s|.
  - The bracket is an order-1 multiplier in ξ, so it needs a Hölder or C¹ bound on the slip s. That bound is available because s is a Biot–Savart trace of the free part.
- OPEN: the explicit constant of the bracket in C^α and the curvature commutator. Also, the slip s must come from the full exterior (Lemma T/CT plus §2 identity), not from the half-plane.

## 8. Self-referee
- R1. §2 lower bounds: a translation-invariant operator bounded on L∞ maps e^{iξ·x} to m(ξ)e^{iξ·x}, so its norm is ≥ sup|m|. ✓ S1 is therefore sharp in free space. The transfer to QLQ requires k ≥ K* (contraction), so S1 is rigorous for the real operator only in the Neumann regime. For the window it is a statement about the frozen model. This is honest, and it is enough to condemn the d-row, because a norm must work for all |k| ≥ k₀ including large k.
- R2. S2 uses ∫ω_free = ∫f/(ikΩ). This holds for the even-reflection (Neumann) resolvent: integrate, and the flux ∂_yω = 0. ✓ The decomposition is legitimate: ω_L is homogeneous, and ψ_L(0) = 0 holds by construction. ✓ The conclusion "sup ≳ (νkΩ)^{−1/2}" needs ω_L(·,0) to be spread over O(1) in x. That holds for smooth s at scale 1, because the multiplier ≈ κ₀ for |ξ| ≪ ℓ_k⁻¹. It is scaling-sharp, not a constant-sharp theorem. ✓
- R3. X-fix vs Obstruction B (09 §1.3): the fix adds e, which is exactly the row that repair (i) requires. It does not by itself settle NORM-a₁'s spatial weights. This file is agnostic to them. ✓
- R4. Lemma L ignores the u·∇Ω_U coupling (G4) and the pressure. In vorticity form there is no pressure. ✓ G4 needs e plus a Biot–Savart weight pair and remains with NORM-a₁. ✓
- R5. The numbers are float quadrature (NUM). N₁ agrees with B_REDUCTION to 4 digits. M₀(0) = N₀ is an internal check. ✓ The sups C_U, G and Ω are INDICATIVE, so K* and the window bounds are INDICATIVE.
- R6. Could a smarter X keep |k| on ω? Only by adding a k-weighted Y (data pointwise with |k|^{−1/2}). But then the Ω-term h_Ω k ω_k needs d ≥ |k|·|k|^{−1/2}, i.e. |k|^{1/2} on ω, which is the same d½. Or pointwise Y with weight 1 and d = |k| on ω, which S2 kills. So d½ + e is forced. ✓

## 9. Proposed ledger lines (for 02; not edited here)
| leaf | status |
|---|---|
| B4-Linf-scaling | DECIDED: the \|k\| d-row is not affordable (S1 flux, S2 wall). Replace it by e (\|k\|·u) + d½ (\|k\|^{1/2}·ω), with the Ω-term in flux form (13 §4) |
| B4-Linf-far (k ≥ K*) | PROVED (13 §5). K* ≈ 1.4e3–3.7e3, INDICATIVE |
| B4-Linf-window (k₀ ≤ \|k\| < K*) | GAP. The parametrix is nonlocal at k₀ (γ ≈ 3–6). Route W2 (CT + explicit local sup at scale ℓ_k) is recommended |
| B4-wall / G3 | PARTIAL: flat Stokes-layer formula exact; wall drift perturbative at k₀ (0.19); Hölder remainder and curvature OPEN |
| NORM-a₁ | input: the e-row is deliverable in k-scaling (13 §2 identity); tell the NORM-a1 agent that d must become d½ |
