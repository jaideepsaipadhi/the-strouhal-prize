# Galdi's hypotheses for the cylinder — B1–B6, by hand

The written-out proofs behind the B-reductions. No computation is used. Items that still need a certified number are named explicitly at the end (§7).

**Correction to the previous sketch.** Last run's bootstrap for B5 treated the velocity resolvent as exponentially decaying. It is not: pressure and Biot–Savart are nonlocal, so the velocity kernel has an algebraic tail. The circulation at infinity then becomes the crux, because a nonzero circulation Γ gives v ~ Γ/(2πr), which is **not** in L². The proof below goes through the vorticity instead and kills Γ with Kelvin's theorem (Lemma 2, Step 3). The conclusion stands; the old argument had a hole.

---

## 0. Setting

- **Domain.** Ω = {|x| > 1}.
- **Steady solution.** U = e₁ + w, with w → 0 at infinity and U = 0 on |x| = 1. Viscosity ν = 2/Re.
- **Linearised operator.**

  L v = νΔv − (U·∇)v − (v·∇)U − ∇p,  div v = 0,  v = 0 on ∂Ω.

- **Base-flow constants.**
  - G_s = sup_x ‖sym ∇U(x)‖, the largest strain rate.
  - ω_U = curl U.
  - ‖U‖_∞.
- **The Oseen set.** Σ = closure{ −ν|ξ|² − iξ₁ : ξ ∈ ℝ² }.

  **Fact 0.** If s + iy ∈ Σ then s ≤ −νy². Indeed, Im = −ξ₁ forces ξ₁ = −y, and then s = −ν(ξ₁² + ξ₂²) ≤ −νy². In particular Σ ∩ iℝ = {0}.
- **Imported from Galdi** (ARMA 2016; 1507.07903, Props 4.1–4.3). In his L²-based Hilbert setting, the spectrum of L outside Σ consists of isolated eigenvalues of finite algebraic multiplicity, and L₁ is Fredholm of index 0.
- **Our certificate's space.** X is the weighted sup space with weight W = (1+λ̃r)^{1/2}(1+λ̃s)^{1/2}, where λ̃ = 1/(2ν) and s = r − x₁.

---

## 1. Lemma 1 — energy localisation (L²)

**Statement.** Let v ∈ H¹ satisfy Lv = λv with λ = s + iy. Then:

- (a) s ≤ G_s;
- (b) ν‖∇v‖² ≤ (G_s − s)‖v‖²;
- (c) |y| ≤ ‖U‖_∞ √((G_s − s)/ν) + ½‖ω_U‖_∞.

**Proof.**

1. Pair the eigen-equation with v̄ over Ω. This is justified by a cutoff φ_R: the boundary terms ∫|∇φ_R||U||v|² and ∫|p||v||∇φ_R| vanish along a sequence R → ∞, because v, ∇v ∈ L² and U is bounded. It gives

   λ‖v‖² = −ν‖∇v‖² − ⟨(U·∇)v, v⟩ − ⟨(v·∇)U, v⟩.

   The pressure term drops out since div v = 0 and v = 0 on ∂Ω.
2. **Advection is skew.** Since div U = 0 and U·n = 0 on the body, Re⟨(U·∇)v, v⟩ = ½∫U·∇|v|² = 0. Its imaginary part obeys |Im⟨(U·∇)v, v⟩| ≤ ‖U‖_∞ ‖∇v‖ ‖v‖.
3. **Split the stretching term.** Write ∇U = S + A, with S symmetric and A antisymmetric (both real). Then v̄ᵀSv is real with |v̄ᵀSv| ≤ ‖S‖|v|². And v̄ᵀAv is purely imaginary with |v̄ᵀAv| ≤ ‖A‖|v|² = ½|ω_U||v|², since in 2D ‖A‖ = |ω_U|/2.
4. **Real part.** s‖v‖² = −ν‖∇v‖² − ⟨Sv, v⟩ ≤ −ν‖∇v‖² + G_s‖v‖². This gives (a) and (b).
5. **Imaginary part.** |y|‖v‖² ≤ ‖U‖_∞ ‖∇v‖ ‖v‖ + ½‖ω_U‖_∞ ‖v‖². Substituting (b) gives (c). ∎

This is sharper than the earlier k₀ bound: only the *strain* enters the real part, and only *half the vorticity* enters the imaginary part.

**Corollary (the box).** Fix 0 < ε < Ω₀ and 0 < δ < νε². Let

  Y₀ = ‖U‖_∞ √((G_s + δ)/ν) + ½‖ω_U‖_∞,
  Q = [−δ, G_s + 1] × [ε, Y₀ + 1].

- Every L²-eigenvalue with s ≥ −δ and y ≥ ε lies in the interior of Q.
- Q ∩ Σ = ∅: on Q we have s ≥ −δ > −νε² ≥ −νy², so Fact 0 excludes every point.

Rough scale at Re ≈ 47: ν ≈ 0.043, Ω₀ ≈ 0.38, ε = Ω₀/2, δ ≈ 10⁻³, Y₀ ≈ 60–70 Ω₀.

*Optional widening:* replace the left edge by the curve s = −νy²/2. That still avoids Σ, and it widens the strip as y grows.

---

## 2. Lemma 2 — space independence off Σ (closes B5)

**Statement.** Let λ ∉ Σ. If v ∈ X solves Lv = λv, then v ∈ L² and ∇v ∈ L². The same holds for the inhomogeneous equation (λ − L)v = g with g ∈ L² and decaying at least like W⁻², so Jordan chains transfer as well.

**Step 1 — the scalar kernel.**

- The vorticity ζ = curl v satisfies

  (λ − νΔ + ∂₁)ζ = −(w·∇)ζ − (v·∇)ω_U.

- The operator λ − νΔ + ∂₁ has fundamental solution

  K(x) = (1/2πν) e^{x₁/2ν} K₀(κr),  κ = (1/2ν)√(1 + 4νλ).

- K decays exponentially in every direction, with rate at least

  c(λ) = (1/2ν)(Re√(1 + 4νλ) − 1).

- Take z = 1 + 4νs + 4iνy. Then Re√z > 1 ⇔ Re z > 1 − (Im z)²/4 ⇔ s > −νy².

  So **c(λ) > 0 exactly when λ is off the parabola Σ.** On the axis, c(iy) ≈ νy²: small but strictly positive. (This reconciles HOPF_ROUTE §9c, which claimed "no decay at onset" by dropping the second-order term λ_e²/(2λ̃). The sixth closeout's J ~ e^{−νk²Ω²x₁} was right.)

**Step 2 — decay of ζ (localise, then a Neumann series).**

- Cut off near the body. The far field ζ̃ = (1−χ)ζ solves the whole-plane equation with a compactly supported error plus the source.
- **Stretching source.** With v ∈ X we have |v| ≲ W⁻¹, which is ~ r^{−1/2} in the wake. The wake asymptotics give ∂₂ω_U ~ x₁^{−3/2} with a Gaussian profile in η. So |(v·∇)ω_U| ≲ r⁻² in the wake, and it is Gaussian-small off the wake.
- **Advection source.** Since div w = 0, (w·∇)ζ = div(wζ). Hence K*[(w·∇)ζ] = (∇K)*(wζ). ∇K is locally ~1/r, so integrable in 2D, and it decays exponentially.
- **Weights are free.** For any algebraic weight ρ, the map g ↦ ρ(∇K * ρ⁻¹g) is bounded on L^∞ with norm C(λ, ρ). The exponential decay absorbs polynomial weights.
- **Smallness.** The w-term on {r > R} therefore has norm ≲ C(λ) sup_{r>R}|w| → 0 as R → ∞.
- **Conclusion.** A Neumann series in the far region gives: ζ and ∇ζ decay like the source, i.e. ≲ r⁻² in the wake, faster elsewhere. Hence ζ ∈ L¹ ∩ L^∞ and ∫|x|^α|ζ| < ∞ for every α < ½.

*Why the old criticality does not bite:* it came from W|w| = O(1) against a kernel that is critical in the X weight at frequency 0. Here the kernel decays exponentially, so the relevant smallness is sup|w| far out, which tends to 0.

**Step 3 — Kelvin: the circulation at infinity is zero.**

- Let Γ(R) = ∮_{|x|=R} v·dl. By no-slip the body circulation is 0, so Γ(R) = ∫_{1<|x|<R} ζ.
- Use the 2D identity (U·∇)v + (v·∇)U = ∇(U·v) + ζ U^⊥ + ω_U v^⊥, obtained by polarising (a·∇)a = ∇|a|²/2 + (curl a) a^⊥.
- Also Δv = ∇^⊥ζ. Integrating the momentum equation around C_R kills the gradient terms:

  λ Γ(R) = ν∮ ∂_n ζ ds − ∮ (ζ U^⊥ + ω_U v^⊥)·τ ds.

- Each term on the right tends to 0:
  - ∂_nζ ≲ R⁻² across a wake of width √R, so the term is ~ R^{−3/2};
  - the ζU term is the same order;
  - ω_U ~ R⁻¹ over width √R, times v ~ R^{−1/2}, gives ~ R⁻¹;
  - everything off the wake is Gaussian-small.
- So λΓ(R) → 0. Since λ ≠ 0 (because 0 ∈ Σ), **Γ = ∫_Ω ζ = 0.**

**Step 4 — Biot–Savart gives L².**

- Extend v by 0 inside the disk. No-slip means the extension lies in H¹ and its curl is ζ extended by zero, with no vortex sheet.
- Then v = ∇^⊥Δ⁻¹ζ on ℝ². No harmonic remainder appears, because v → 0 (Liouville).
- Since ζ̂(0) = Γ = 0 and the α-moment is finite, ζ̂(ξ) = O(|ξ|^α). So

  ‖v‖² = ∫ |ζ̂|² / |ξ|² dξ < ∞,

  because ∫_{|ξ|<1} |ξ|^{2α−2} dξ converges in 2D for α > 0.
- Finally, ‖∇v‖ = ‖ζ‖ < ∞. ∎

**Why it must fail at λ = 0, and why that is correct.** There c(0) = 0, so the kernel does not decay along the wake, and Kelvin reads 0·Γ = 0, which says nothing. The steady Oseen tail, with Γ ≠ 0 and v ~ r⁻¹, is exactly what separates X from L² at k = 0. So the lemma holds precisely at the frequencies where it is needed (k ≥ 1) and fails precisely where it should.

**Lemma 2′ (converse).** Let λ ∉ Σ, Re λ ≥ −δ. If v ∈ H¹₀ ∩ L²_σ solves (λ − L)v = g with g ∈ L², |g| ≲ W⁻², then |v| ≲ W⁻¹, i.e. v ∈ X. (g = 0: eigenfunctions; g = previous chain element: Jordan chains, by induction.)

*Proof.* Put w = U − e₁, ζ = curl v, c = c(λ) > 0 (Lemma 2, Step 1).

1. **Local regularity.** Interior/boundary Stokes regularity on unit balls B₁(x): ‖v‖_{H²(B₁(x))} ≤ C(‖v‖_{H¹(B₂(x))} + ‖g‖_{L²(B₂(x))}). Summing over a unit cover, v ∈ H², ζ ∈ H¹, and sup_x ‖ζ‖_{L²(B₁(x))} < ∞.
2. **Vorticity representation.** (λ − νΔ + ∂₁)ζ = f := −(w·∇)ζ − (v·∇)ω_U + curl g outside B_{R₀}, with a cutoff χ supported in r > R₀. The kernel K_λ of λ − νΔ + ∂₁ obeys |K_λ(x)| + |∇K_λ(x)| ≲ e^{−c|x|}(1 + |x|^{−1}) (Lemma 2, Step 1). 
3. **Exponentially weighted estimate.** Let ρ_β = e^{β⟨x⟩}, 0 < β < c. Convolution with K_λ is bounded on ρ_β-weighted L² (Young, since ρ_β K_λ ∈ L¹). The terms in f: |w| ≤ ‖w‖_{L∞(r>R₀)} → 0 as R₀ → ∞ so the first is absorbed for R₀ large (it has a derivative on ζ; move it onto K_λ by parts: ∇K_λ ∈ L¹ with weight); the second has |∇ω_U| ≲ (1+r)^{−3/2} e^{−(r−x₁)/(4ν)} (Oseen wake asymptotics of U, B1 citation), which is bounded by the weight ρ_β⁻¹ only in the wake, so conclude instead with the POLYNOMIAL weight: |ζ(x)| ≤ ∫|K_λ(x−y)||f(y)|dy ≲ sup_{|y−x|<|x|/2}|f(y)| + e^{−c|x|/2}‖f‖, giving |ζ| ≲ |v|·|∇ω_U| + |g|-terms ≲ (1+r)^{−3/2}.
4. **Circulation.** Γ := ∮_{r=R} v·dl. Integrating the vorticity equation over r > R and letting R → ∞ (all fluxes decay): λΓ = 0 up to boundary terms that vanish; λ ≠ 0 (off Σ ∋ 0) gives Γ = 0 (Kelvin).
5. **Biot–Savart with moment split.** With Γ = 0, v = ∇^⊥Δ⁻¹ζ + (harmonic, decaying) and
   |v(x)| ≤ C∫|ζ(y)|/|x−y| dy. Split y: |y| < |x|/2 gives ≲ |x|⁻¹∫|ζ| (plus |x|⁻²∫|y||ζ| after using ∫ζ = Γ = 0); |y| > 2|x| gives ≲ ∫_{|y|>2|x|}|ζ|/|y| ≲ |x|^{−1/2}; the annulus gives ≲ sup|ζ|·|x| ≲ |x|^{−1/2}. Off the wake ζ is exponentially small (factor e^{−(r−x₁)/4ν}), so the annulus and outer terms are ≲ |x|⁻¹ there.
   Hence |v| ≲ r⁻¹ off the wake and ≲ r^{−1/2} in it, i.e. |v| ≲ W⁻¹. ∎

**Status.** Written at proof level; the one external input is the pointwise wake decay of ∇ω_U, which is the same citation as B1.

---

## 3. Theorem A — B2 and B3 from one Riesz rank

Let P = (1/2πi)∮_{∂Q} (λ − L)⁻¹ dλ be the Riesz projection in L². By Galdi's structure off Σ and the Corollary, ∂Q lies in the resolvent set.

**Theorem A.** Suppose rank P = 1 and the eigenvalue inside Q is iΩ₀. Then:

- (i) iΩ₀ is algebraically simple, in L² and in X (using Lemma 2 and Lemma 2′, the latter including Jordan chains);
- (ii) no iy with y ≥ ε, other than iΩ₀, lies in σ(L), in L² or in X;
- in particular ikΩ₀ ∉ σ(L) for all |k| ≥ 2. **This is (H2) in full.**

**Proof.**

1. rank P equals the total algebraic multiplicity of the eigenvalues in Q (Kato).
2. Lemma 1 puts every L²-eigenvalue with s ≥ −δ and y ≥ ε inside Q.
3. Lemma 2 makes X-eigenvalues and their Jordan chains L² ones, so the multiplicities agree.
4. Off Σ, the spectrum is point spectrum.
5. Frequencies with 2 ≤ k ≤ Y₀/Ω₀ fall inside Q, where the only eigenvalue is iΩ₀ ≠ ikΩ₀. Larger k are excluded by Lemma 1(c). Negative k follow by conjugation. ∎

**Consequence.** The ~70 separate non-resonance problems are one contour integral. For Galdi's own theorem Lemma 2 is not even needed, since his (H2) lives in L². Lemma 2 is what makes the same count valid for the X-based Newton–Kantorovich certificate on the direct route.

*Practical caveat:* if some stable eigenvalue has −δ < s < 0 at Re_c, it is counted too, and rank P = 1 + m. The curved left edge (§1) lowers this risk. In any case the count reports it; it cannot hide it.

---

## 4. Theorem B — B4, transversality as one scalar

Assume (H1) and B2. Then:

- Re ↦ U(Re) is analytic near Re_c, by the implicit function theorem using (H1).
- L(Re) is an analytic family, so the simple eigenvalue ν(Re) is analytic (Kato), and

  **ν′ = ⟨q*, L′ q⟩ / ⟨q*, q⟩**,

  where
  - L′q = −(2/Re²)Δq − (U′·∇)q − (q·∇)U′ − ∇p′,
  - L₁U′ = (2/Re²)ΔU − ∇P′.

**Proof.** Differentiate (L − ν)q = 0 and pair with the adjoint eigenvector q*. The term ⟨q*, (L − ν)q′⟩ = ⟨(L − ν)*q*, q′⟩ vanishes. The denominator ⟨q*, q⟩ ≠ 0 is equivalent to having no Jordan chain, i.e. to B2. ∎

**Dependency order:** (H1) gives U′; B2 gives ⟨q*, q⟩ ≠ 0; together they give ν′. The only cost is one extra solve with L₁, the same matrix as (H1).

**Fallback.** Count a right-half box Q₊ = [η, G_s + 1] × [ε, Y₀ + 1] at two Reynolds numbers. Rank 0 at Re₁ and rank 1 at Re₂ proves an odd crossing. That suffices for degree-theoretic Hopf theorems (Alexander–Yorke, Fiedler), but not for Galdi's (H6), which needs a nonzero speed.

---

## 5. Proposition C — B1 is not a separate item

**Why (H1) cannot be closed by hand.** At λ = 0, Lemma 1 gives nothing (0 ≤ G_s trivially). The 2D exterior domain has no Poincaré or Hardy inequality, and 0 ∈ Σ, so Lemma 2 does not apply either.

**Why it costs nothing extra.** A Newton–Kantorovich certificate for the steady state (Y, Z with Z < 1) certifies that F′(U) = L₁ is an isomorphism on the certificate's space, with an explicit bound on the inverse. So (H1) holds on that space as a byproduct of certifying the base flow, which has to be done anyway.

**What is left open (G2).** Galdi's (H1) is stated on *his* pair (X, Y). The steady problem sits at 0 ∈ Σ, where the space genuinely matters (Stokes paradox, Oseen tail), and no Lemma-2-type transfer exists there. So we need a compatibility check: is our certificate space embedded in Galdi's X, or is it equivalent to it? If yes, (H1) is done. This requires reading his definitions, not doing any computation.

**Symmetry.** The base flow is invariant under x₂ ↦ −x₂. So L₁ and L split into a symmetric and an antisymmetric sector. Every certificate and count can be done per sector, which halves the work. The expected counts are 1 in the sector containing the shedding pair and 0 in the other.

---

## 6. Status of B after this run

| Item | Status |
|---|---|
| **B5** (L² → X transfer) | **Closed** by Lemma 2 at the level of a proof; the one hole in last run's sketch (circulation / nonlocality) is repaired. Lemma 2′ (the converse, with Jordan chains) now written at proof level; shares the B1 citation. |
| **B3** (non-resonance, all \|k\| ≥ 2) | **Reduced**: Lemma 1 + Lemma 2 + **one Riesz rank** (Theorem A). |
| **B2** (simplicity) | Same Riesz rank. |
| **B4** (transversality) | **One scalar**, formula proved (Theorem B); fallback via two ranks. |
| **B1** (H1) | Zero extra cost beyond the steady NK certificate; open only as the space-compatibility question with Galdi (G2). |
| **B6** (rigour) | Reduced to the list in §7. |

---

## 7. B6 — the complete remaining certified list

1. **Steady NK certificate** at Re in [Re₁, Re₂]. This gives (H1), and rigorous bounds on G_s, ‖U‖_∞ and ‖ω_U‖_∞, which set Y₀.
2. **Riesz ranks.**
   - rank P = 1 on Q, uniformly for Re in [Re₁, Re₂], per symmetry sector.
   - rank = 0 on Q₊ at Re₁ and rank = 1 on Q₊ at Re₂.

   Certify these via rigorous resolvent bounds along ∂Q. Expect ‖(λ − L)⁻¹‖ ~ 1/δ ~ 10³ near iΩ₀.
3. **An enclosure of Re ν′** that excludes 0 on [Re₁, Re₂]. With item 2 and the intermediate value theorem, this locates a **unique** Re_c ∈ (Re₁, Re₂).

   This matters: the certificate must bracket Re_c by an interval. A floating-point Re_c cannot be certified.

Nothing else in B remains. All three items need certified operator evaluations on the exterior domain, so **B6 is blocked on the interior block (D1)**, as is everything in D and E.

---

## 8. B1 — the citation, pinned (Sept 25)

**What the B-chain actually needs from the literature.** Only one fact: the steady base-flow vorticity ω_U decays exponentially off the wake, and algebraically inside it. The velocity bound |U − e₁| ≲ W⁻¹ is *not* cited. It is part of our own steady certificate: U is certified in the space with |U − e₁| ≤ C W⁻¹, with C explicit.

**Primary citation (verified: bibliographic data and abstract).**
J. Guillod and P. Wittwer, *Optimal asymptotic behavior of the vorticity of a viscous flow past a two-dimensional body*, J. Math. Pures Appl. **108** (2017), no. 4, 481–499. doi:10.1016/j.matpur.2017.04.003 (arXiv:1506.09029).

- **Hypotheses.** Steady incompressible NS in a 2D exterior domain, u∞ ≠ 0, "physically reasonable" solution, u − u∞ = O(|x|^{−1/4−ε}). No smallness assumption.
- **Conclusion.** In their normalisation (u∞ = 2e₁):

  ω(x) = r^{A₁(1−cos θ) − A₂ sin θ} [ μ(θ) r^{−1/2} + O(r^{−1/2−ε}) ] e^{−r(1−cos θ)},

  with A depending linearly on the net force and μ 2π-periodic.
- **Why it matters.** Unlike the older expansions, this remainder is valid *outside* the wake as well as inside it.

**The hypothesis is satisfied by construction.** The certified U has |U − e₁| ≲ W⁻¹ ≤ C r^{−1/2}, which is inside O(r^{−1/4−ε}). So U is physically reasonable in Smith's sense.

**Consequence used, after rescaling to our units.**
- For every δ > 0 and r ≥ r_δ: |ω_U(x)| ≤ C_δ r^{−1/2} exp(−(1−δ)(r − x₁)/(2ν)). The polynomial prefactor r^{A₁(1−cos θ)} is absorbed by the lost δ.
- **Gradient.** Apply interior elliptic estimates for ν Δω = U·∇ω on anisotropic boxes of size √(νr) × r. This gives |∇ω_U| ≲ r^{−1} exp(−(1−δ)(r − x₁)/(2ν)): the lateral derivative gains r^{−1/2}, not r^{−1}.

  **Correction:** Lemma 2′ (Step 3) and D3_EXTERIOR.md both used r^{−3/2}. The correct rate is r^{−1}. Neither conclusion changes:
  - Lemma 2′: one extra bootstrap round (v ≲ 1 ⇒ ζ ≲ r⁻¹ ⇒ v ≲ r^{−1/2} log r ⇒ ζ ≲ r^{−3/2} log r ⇒ v ≲ W⁻¹).
  - D3 exterior lemma: the wake part of Δ_R v is ≲ r⁻², not r^{−5/2}. It still only feeds back through the O(ν) shell and the lateral-dipole term, so η(R) ≲ R^{−1/2} stands.

**Supporting classical references (bibliographic data verified via the 2023 JMFM survey and the Galdi paper's reference list).**
- D. R. Smith, *Estimates at infinity for stationary solutions of the Navier–Stokes equations in two dimensions*, Arch. Ration. Mech. Anal. **20** (1965) 341–372. This is where physically reasonable solutions are defined.
- K. I. Babenko, *The stationary solutions of the problem of the flow around a body by a viscous incompressible fluid*, Math. USSR-Sb. **20** (1973) 1–25. Asymptotics valid in the parabolic wake.
- R. Finn and D. R. Smith, *On the linearized hydrodynamical equations in two dimensions*, Arch. Ration. Mech. Anal. **25** (1967) 1–25.

**Deliberately NOT cited:** specific theorem numbers in Galdi's monograph, Ch. XII "Steady Navier–Stokes Flow in Two-Dimensional Exterior Domains", pp. 797–895. The chapter title and pages are verified; section and theorem numbers could not be checked from an accessible copy. An unverified pointer to a vorticity theorem there is the kind of thing that fails refereeing, and Guillod–Wittwer state that the earlier vorticity expansions were valid only inside the wake.

**Status: B1 CLOSED.** One external theorem (Guillod–Wittwer 2017), with its hypothesis discharged by our own certificate.

## 9. B1 REOPENED (Sept 25): Guillod–Wittwer needs SMALL DATA

Two independent reads of the arXiv text (ar5iv) say the main vorticity formula is proved "under smallness conditions". Their construction is an Oseen fixed point for small data. They also state that their result "contradicts the statement of Theorem XII.8.4 in Galdi 2011 for any solution with F ≠ 0".

Our base flow at Re ≈ 46–50 is **not** small data, so §8's citation does not apply. B1 is reopened.

### Replacement: Lemma V (self-contained, maximum principle)

**Setting.** Let ω solve ν Δω − U·∇ω = 0 in r > R₀, with ω → 0 at infinity. Write U = e₁ + w, s := 1 − cos θ, and fix 0 < β < 1/(2ν).

**Hypotheses.** For r > R₀:
- (V1) w₁ ≥ −δ, with δ < 1 − 2νβ. The wake deficit is less than the free stream.
- (V2) |w₂| ≤ (1 − κ) √(2ν(1 − 2νβ − δ)/r) for some κ > 0.

**Conclusion.** |ω| ≤ C e^{−β(r − x₁)} for r > R₀, with C = max_{r=R₀} |ω| e^{β(R₀ − x₁)}.

**Proof.** Take the supersolution Φ = e^{−β(r − x₁)}. Using |∇(r − x₁)|² = 2s and Δ(r − x₁) = 1/r:

  (νΔ − e₁·∇)Φ = Φ[ −s(β − 2νβ²) − νβ/r ].

The perturbation term is −w·∇Φ = βΦ w·(x/r − e₁) = βΦ[ w₁(cos θ − 1) + w₂ sin θ ] = βΦ[ −w₁ s + w₂ sin θ ]. For the first part, (V1) gives −w₁ s ≤ δ s. For the second, |sin θ| ≤ √(2s) and Young's inequality give

  β |w₂| √(2s) ≤ β(1 − 2νβ − δ) s + β w₂² / (2(1 − 2νβ − δ)),

and the last term is ≤ νβ/r by (V2). Adding up, (νΔ − U·∇)Φ ≤ 0. Φ dominates ω on r = R₀ (by the choice of C) and at infinity, so the maximum principle on r > R₀ gives |ω| ≤ CΦ. ∎

**Gradient.** Interior Schauder estimates on boxes √(νr) × r give |∇ω| ≲ r^{−1/2} C Φ, up to a loss of ε in β.

**Remaining input.** V1 and V2 must hold for our base flow beyond R₀. This is not a citation: it follows from the steady certificate's exterior representation U = e₁ + (Oseen far field of the force F) + a certified remainder. The Oseen field has an explicit deficit ≤ |F|/√(4πν x₁) and transverse part O(|F| √ν / r). So V1/V2 reduce to explicit inequalities in F at R₀, to be checked once the steady exterior certificate exists. That certificate is D3/D5.
