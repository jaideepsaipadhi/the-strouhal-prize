# 203 — Items 9/11: repair of 194 Step 4 (high-k ring-decay lemma), wall trace, Stokes paradox

Inputs: 194 (Steps 1–3, referee), 192/193 (items 9/11 context, 119-U merged), ledger v29–v32 (Thm 1, K_E, Dirichlet edge at R₂ for
|k| ≥ 120, Π_S). Layout: D = {1 < r < R₂ = 100}, data Π₁y = ∇^⊥ψ_f with ψ_f ∈ H¹₀(1, ρ_b), ρ_b = 34.7, S₁ = [37, 50], χ₁ cubic
smoothstep in log r. Exterior: data r ≥ ρ_a = 28.9, S₂ = [20, 24]. ν = 2/65, Ω = 0.436543, U∞ = 1.2355, g = 8 (194 value; the N192
mean flow gives sup|∇Ū| = 5.66), B = ‖f‖_{L²}. Scripts: scripts/pin203b.py (pinning constants), scripts/sweep203.py (the sweep;
run `GW=0.05 GS=0.05 python3 sweep203.py core 1.0 46.5` and `GW=0.06 GS=0.06 python3 sweep203.py ext 3.5 16.1`). All numbers are
floats (IND).

## 0. Verdict
| item | status |
|---|---|
| 194 Step 1 | **WRONG as stated; CORRECTED** (transport resonance in the imaginary part) |
| G1/G1′ wall-trace term (f ∉ H¹₀, f ∉ H¹) | **CLOSED** (density argument; no trace or H¹ hypothesis) |
| Step 4 (pin ψ₁ on the ring) | **REPAIRED, route (a)**: Lemma P (local pinning), proved; constants IND |
| Route (b) (full H⁻¹ + Bogovskii) | **REJECTED** (reasons in §3) |
| Decay lemma 203 | **PROVED modulo G3 (time-dependent coefficients) and certified U∞, g, C_χ**; rate k^{−1/4}, not k^{−1/2} |
| Items 9/11 via this lemma | **NOT CLOSED.** Bound ‖E_c(120)‖ ≤ 54 (measured 0.014); x·y ≤ 2.5 needs k ≳ 4·10⁵ |
| Stokes paradox | **k = 0 only.** No effect at k ≠ 0; Lemma P is uniform in R_e for m ≥ 1 (§5) |

## 1. Corrections to Steps 1–3
**Step 1 (error).** Im⟨(Ū·∇)u, u⟩ is not bounded by g‖u‖². It is ≤ U∞‖∇u‖‖u‖ (e^{iξx} with Uξ ≈ −Ωk is resonant and damped
only by ν). Correct system, with t = ‖u‖:
  Re: ν‖∇u‖² ≤ Bt + gt²;  Im: Ωk t ≤ B + gt + U∞‖∇u‖.
So t is the largest root of Ωk t = B + gt + U∞√(t(B + gt)/ν). This is solvable iff Ωk > g + U∞√(g/ν) = 27.9, i.e. **k ≥ 64**.
| k | 120 | 240 | 960 | 7680 |
|---|---|---|---|---|
| ‖u‖/B (corrected) | 0.0800 | 0.0221 | 3.45e-3 | 3.38e-4 |
| ‖u‖/B (194: 1/(Ωk−g)) | 0.0225 | 0.0104 | 2.4e-3 | 3.0e-4 |
| ‖∇u‖/B | 2.07 | 0.92 | 0.34 | 0.105 |
Asymptotically ‖u‖ ≈ B/(Ωk − U∞√(Ωk/ν)). At k = 120 the loss is ×3.6.

**Step 3 (amended, holds verbatim).** Ωkε² ≤ Pε + Q with ε = ‖u₁‖₋₁ = ‖∇Ku₁‖, b = ‖u₁‖ ≤ t + B/Ωk, P = 2U∞(b + B/Ωk) and
Q = νBb/Ωk, so ε = [P + √(P² + 4ΩkQ)]/(2Ωk). Values: ε(120) = 5.77e-3B (194: 3.7e-3B), ε(960) = 6.4e-5B, and ε = O(k^{−3/2}).

## 2. Wall trace term (G1, G1′) — CLOSED
f ∈ H := {L², div = 0, f·n = 0} is the L²-closure of 𝒱 = C_c^∞-solenoidal fields on D. This is standard for Lipschitz domains,
multiply connected ones included (Temam I.1.4). Take f_n ∈ 𝒱 with f_n → f in L², and set u₁ⁿ = u − f_n/(iΩk) ∈ H¹₀. Then
(iΩk + A)u₁ⁿ + ∇p = (f − f_n) − Af_n/(iΩk). In Step 3:
- νΔf_n pairs as −ν⟨f_n, u₁ⁿ⟩, and the advection of f_n integrates by parts onto Ku₁ⁿ. Both need only ‖f_n‖_{L²}.
- The new term ⟨f − f_n, Ku₁ⁿ⟩ ≤ C_P‖f − f_n‖ε_n → 0.
Letting n → ∞ (u₁ⁿ → u₁ := u − f/(iΩk) in L², hence in ‖·‖₋₁) gives Step 3 with the constants of §1. No trace of f and no f ∈ H¹ are
needed, and the surviving boundary term ∫_{r=1} f_θ∂_r w_θ of the referee's Step-3 amend never appears. u₁ = u on S₁ still holds
because f = 0 there.
**Where the trace physically enters.** The Stokes-layer flux deficit. On S₁, ψ^{(0)}(r) = ∫₁^r u_θ^{(0)}, and u_θ ≈ f_θ/(iΩk) except in
the layer of width √(ν/Ωk) at r = 1, where u_θ = 0. The m = 0 flux on S₁ is therefore ≈ ∫_layer f_θ/(Ωk) ≤ (ν/Ωk)^{1/4}‖f‖_{L²(layer)}/Ωk
= O(k^{−5/4}). This is exactly the rate Lemma P delivers (§3), so for L² data the k^{−1/4} rate of ‖E‖ is intrinsic to the m = 0 wall
flux, not an artefact. Its size: the data wall-mass μ_f(δ) = ‖f‖_{L²(1<r<1+δ)} enters only through β·μ_f/Ωk. Rows W0 (μ_f ≤ B) and
W2 (data off the wall) of §4 differ by only 5–20 %. **The trace is not the bottleneck.**

## 3. Step 4 repair
**Why (b) is rejected.** Step 3 in the full H⁻¹ norm (test with K̃u₁, K̃ = the Dirichlet vector Laplacian inverse) has the pressure pairing
−⟨p₁, div K̃u₁⟩. The data part of p₁ is (I−P)νΔf/(iΩk), which is finite only for f ∈ H¹ (lost in §2), and closing it needs the Nečas
constant of D. Star-shaped-decomposition bounds for the Bogovskii/Nečas constant of the annulus [1, 100] are ≳ 10²–10⁵; no better
explicit value is available. The Nečas inequality also pins ψ only modulo constants, and the m = 0 constant is the dominant term
(below). Not pursued.

**Route (a): Lemma P (local pinning; velocity duality, no harmonic projection).** Let u₁ = ∇^⊥ψ ∈ L²(D), with ψ ∈ H¹ constant on each
wall, ψ(1) = 0 (the v30 normalisation; ψ_f ∈ H¹₀(1, ρ_b) gives ψ₁(1) = 0), ε = ‖u₁‖₋₁, and 𝒱 ∋ flux fields. For every δ ∈ (0, 36)
and every mode m:
  **‖ψ_m‖_{L²(S)} ≤ a_m(δ)ε_m + β_m(δ)‖u₁,m‖_{L²(layers)}**,  and so  ‖ψ‖_S ≤ A*(δ)ε + B*(δ)‖u₁‖_{L²(layers)}.
Here A* = sup_m a_m, B* = sup_m β_m (Minkowski; K is rotation-invariant, so ε² = Σε_m²).
*Proof.* For g ∈ L²(S), ⟨ψ, g⟩ = ⟨u₁, v_g⟩, where
- m = 0: v_g = G̃e_θ with G̃ = r⁻¹∫_r^R g s ds. The boundary terms vanish because ψ(1) = 0 and G̃ ≡ 0 for r > S_max, so **the outer
  wall never enters**.
- m ≥ 1: v_g = ∇^⊥z, where −Δz = g with Dirichlet data at both walls; ψ_m = 0 on the walls.

Split v_g = v_φ + (v_g − v_φ) with a smoothstep ramp φ of width δ at the walls: v_φ = φG̃e_θ (m = 0) or ∇^⊥(φz) ∈ H²₀ (m ≥ 1), so v_φ ∈ 𝒱.
Then ⟨u₁, v_φ⟩ ≤ ε‖∇v_φ‖ and ⟨u₁, v_g − v_φ⟩ ≤ ‖u₁‖_{layers}‖v_g − v_φ‖. Take the sup over ‖g‖ = 1: in the wall layer, z (or G̃) is a
homogeneous solution with coefficients linear in g, so a_m and β_m are the top eigenvalues of 2×2 Gram problems (m ≥ 1) or of a
discretised quadratic form (m = 0). ∎
Unlike the rejected c_eq, harmonic ψ never needs to be controlled: only the flux or trace through the wall layer is paid for.

Layer mass: ‖u₁‖_{layers} ≤ ℓ(δ)‖∇u‖ + μ_f(δ)/Ωk, where ℓ(δ) = (2δ/π)√(2(1+δ)) (u = 0 on the walls, 1-D Poincaré).

| constants (IND) | core S₁, R₂ = 100 | exterior S₂, R_e = 1000 (→∞ same for m ≥ 1) |
|---|---|---|
| m = 0: a₀√δ, β₀/√δ (δ ≤ 0.1) | 26.0, 14.4 | 10.0, 5.7 |
| m = 1 (δ = 0.1): a₁, β₁ | 9.67, 0.21 | 3.76, 0.079 |
| m = 2 / m = 10 / m = 60: a | 4.08 / 1.00 / 1.00 | 1.01 / 1.00 / 1.00 |
| C_χ = sup‖[Δ,χ]v‖_S/‖∇v‖ (v(1) = 0, v(R) free) | 0.956 (FD n = 800; used 1.0) | 3.50 |
| Λ_S = sup‖v‖_S/‖∇v‖ | 46 (used 46.5) | 16.0 (used 16.1) |
| sup_S|∇ω̄|, sup_S|∇Ū| (N192 mean) | 0.031, 0.042 (used 0.05) | 0.042, 0.058 (used 0.06) |
m = 0 dominates everywhere, and a₀β₀ ≈ 375 (core) is the constant that sets the bound.

## 4. Lemma 203 (high-k ring decay) and numbers
For k ≥ 64, per unit B:
  ‖E_c(k)‖ ≤ T1 + T2 + T3, where
  T1 = Ωk C_χ Ψ,  Ψ = min_δ [A*(δ)ε + B*(δ)(ℓ(δ)‖∇u‖ + μ_f(δ)/Ωk)];
  T2 = ν[(2|χ′| + √2C_χ)‖∇u‖ + (2|∇²χ| + |Δχ|)‖u‖ + |∇Δχ|Ψ];
  T3 = U∞(2|χ′|‖u‖ + |Δχ|Ψ) + ‖u‖(U∞|χ′| + (g_S|χ′| + U∞|∇²χ|)Λ_S) + Λ_S|χ′|G_ωΨ.
Here T1 is the iΩk[Δ,χ]ψ₁ commutator (repaired Step 4), T2 the viscous commutator (194 accepted; ‖∇²ψ‖ = ‖∇u‖), and T3 the advection
commutator in divergence form.
| k | 120 | 240 | 960 | 7680 | 1.2e5 | 1e6 | 1e7 |
|---|---|---|---|---|---|---|---|
| core ‖E_c‖ ≤ (W0) | 54.4 | 25.8 | 10.5 | 4.28 | 1.84 | 1.06 | 0.59 |
| core, data off wall (W2) | 51.6 | 23.6 | 8.98 | 3.48 | 1.46 | 0.83 | 0.47 |
| ext ‖E_{e→c}‖ ≤ (W2 inner wall) | 71.9 | 32.8 | 12.5 | 4.82 | 2.02 | 1.15 | 0.64 |
| T1 share (core) | 99 % | 99 % | 99.6 % | ~100 % | | | |
T1 dominates, with rate k^{−1/4} (×0.56 per decade), because Ψ = O(√(εb)·) = O(k^{−5/4}). The measured value at k = 120 is
‖E_c‖ ≈ 0.014 (N384 extrapolated, 193 §3), so the bound is **×3900** too large [ERRATUM v53: 0.014 = θ·y at θ=0.3, 0Z; the correct 0F comparison gives ≈ ×215 — see end of doc].

**Items 9/11.** ζ(k ≥ 120) ≤ ρ_R·x·y ≤ 0.5 with ρ_R = 0.2 (0.25) needs x·y ≤ 2.5 (2.0). The bound product x·y is 3900 at k = 120
and 4.7 at k = 1.2e5. **The threshold is k* ≈ 4·10⁵ (7·10⁵).** The lemma is uniform and monotone beyond k*, but the band 120 ≤ k < k*
is not covered. **Items 9/11 stay OPEN (REDUCED only for k ≥ k*).**
Where the ×3900 goes:
- the m = 0 flux constant a₀β₀ ≈ 375 (√·2 ≈ 39 in Ψ);
- global energy bounds with no locality (ψ on S₁ is bounded by flux through the r = 1 layer using global ε and ‖∇u‖, not by the local
  field);
- the Step-1 resonance (×3.6 on ‖u‖ at k = 120);
- C_χ being m = 0 Poincaré-dominated (Λ_S = 46).

## 5. Exterior and the Stokes paradox
- **Affected:** k = 0 only. At λ = iΩk = 0 the 2-D exterior Stokes problem has no solution decaying at ∞ for the |m| = 1 net-force
  modes. With the Oseen term (Ū → e₁) the k = 0 problem is solvable, but not by energy methods: Step 1 needs Ωk > 27.9.
- **k ≠ 0 is not affected.** Steps 1 and 3 use no Poincaré constant and give constants uniform in any truncation R_e. Truncation is
  what the pipeline uses at |k| ≥ 120: Dirichlet edge, 172 split. The resolvent (iΩk + A)⁻¹ on the exterior is bounded by the
  Step-1 root. The symbol iΩk + iξ₁ + ν|ξ|² ≠ 0 on ℝ², so vortical parts decay exponentially and potential parts like r⁻² (dipole).
- **Where the paradox would bite** is the rejected 194 route. On the unbounded exterior, the |m| = 1 function r⁻¹ is a non-L² almost
  harmonic kernel (log-divergent), so no c_eq exists even in principle. Lemma P avoids this:
  - m = 0 uses only the inner wall (G̃ = 0 beyond S₂);
  - m ≥ 1 uses the Dirichlet Green function, which exists on [1, ∞) (u_> = r^{−m} ∈ Ḣ¹), so a_m and β_m are R_e-independent.
    Checked for m = 1 at δ = 0.1: a₁ = 3.995 / 3.759 / 3.761 for R_e = 100 / 1000 / ∞ (monotone limit, no log growth).
- **Border/restriction:** the lemma is stated for |k| ≥ 64 (where Step 1 closes). k = 0 and the low bands keep the existing handling:
  DtN edge for |k| < K_E and the 171 γ = 1 result at |m| = 1, 2. Nothing in 203 touches them.

## 6. Open, and what would close 9/11
- **G3:** time-dependent coefficients (ū_j coupling k ± j). The Step 1/3 energy identities carry over with U∞, g taken as sup over
  (τ, x), but this is not written. Certified sup U∞ and g, and interval C_χ and Λ_S, are also still needed.
- **Closing the band 120 ≤ k < k*** needs a *local* estimate, which this energy route does not provide. Candidates:
  - (i) the m = 0 flux via the exact 1-D azimuthal momentum equation (no pressure at m = 0). A first try (global ‖N^{(0)}‖ ≤ U∞‖∇u‖ + g‖u‖)
    gives Ψ₀ ≈ 2.8 at k = 120, which is worse. It needs a localized bound on N^{(0)} over [1, 50].
  - (ii) certified resolvent evaluations on a k-grid up to k* with a Lipschitz-in-k interpolation (POD-scale: k* ~ 10⁵ is
    infeasible at N192).
  - (iii) a weighted (wake-streamline) energy estimate that moves the O(1/k) mass away from S₁.
  None is done here. **Items 9/11: OPEN.**

## Referee 203 — status
(pending)

## Referee 203
| item | verdict | notes |
|---|---|---|
| Step 1 correction | ACCEPTED | ⟨(Ū·∇)u,u⟩ is purely imaginary, bounded only by U∞‖∇u‖‖u‖; 194's g‖u‖² was wrong. f(t) convex (√(t+gt²) concave) ⇒ unique root, bisection correct. Threshold Ωk > 8 + 1.2355√(260) = 27.92 ⇒ k ≥ 63.96 → 64 ✓; ‖u‖/B = 0.0800 (120), 0.0221 (240), 3.45e-3 (960) reproduced. U∞ = sup|Ū| must be over all of D (and over time, G3): uncertified |
| Step 3 (density) | ACCEPTED_WITH_NOTES | consistent only if K = Stokes (solenoidal) inverse, so pressure drops and ⟨Δf_n,Ku⟩ = −⟨f_n,u⟩ (f_n solenoidal, compact support). Advection of f_n in divergence form div(Ū⊗f+f⊗Ū) gives exactly 2U∞‖f‖ε — matches P. State K explicitly |
| wall trace G1/G1′ | ACCEPTED | density of 𝒱 in H (Temam) is standard; argument needs only ‖f_n‖→‖f‖ |
| Lemma P | ACCEPTED_WITH_NOTES | duality identities checked (m=0: ψ(1)=0, G̃=0 beyond S; m≥1: ψ_m=0 on walls). v_φ ∈ 𝒱 (smoothstep φ=φ′=0 at wall) so ⟨u₁,v_φ⟩ ≤ ε‖∇v_φ‖ is legitimate for the solenoidal dual norm; ‖Δ(φz)‖² = ‖g‖²+‖layer‖² by disjoint supports ⇒ a_m = √(1+λ) correct. **It does avoid the harmonic-kernel objection**: harmonic ψ is not bounded by ε, it is paid for by layer mass (β term), which is finite. Notes: (i) the gauge ψ₁(1)=0 is load-bearing ([Δ,χ]c ≠ 0) — must match the pipeline's ψ on the ring; (ii) sup_m taken over m ≤ 12 in sweep203 (m ≤ 60 in pin203b); no proof a_m, β_m are monotone beyond; (iii) all constants float (IND); (iv) ℓ(δ) has a spare √2 (conservative) |
| C_χ usage | ACCEPTED | sup‖[Δ,χ]v‖_S/‖∇v‖ is the adjoint form of 194's H⁻¹ bound ‖[Δ,χ]ψ‖₋₁ ≤ C_χ‖ψ‖_S; dimensionally consistent. 0.956 vs 194's 0.3 (m=0, v(R) free) |
| route (b) rejection | ACCEPTED | |
| Stokes paradox k=0 only | ACCEPTED_WITH_NOTES | symbol iΩk+iξ₁+ν|ξ|² ≠ 0 for k ≠ 0 ✓; energy Steps 1/3 have no Poincaré ⇒ R_e-uniform ✓; m≥1 Green function R_e-independent checked only numerically at m=1, δ=0.1. "potential parts ~ r⁻²" is asserted, not needed |
| numbers / items 9/11 | ACCEPTED | honest: bound ×3900 over measured at k=120; k* ≈ 4–7·10⁵ |
**Final: Step-1 correction CLOSED (algebra; U∞,g IND). G1/G1′ CLOSED. Lemma P PROVED (analytic), constants IND. Decay lemma REDUCED (G3, certified U∞/g/C_χ/Λ_S, m-tail of a_m, β_m, gauge check). Items 9/11 OPEN.**

## Erratum (v53, per doc 217)
The "measured" E(120) ≈ 0.014 quoted here is loop2's pair-space value with weight θ = 0.3 (0.014 = θ·y), measured in the zero-flux (0Z) gauge. The unweighted coupling in the correct free-flux (0F) gauge is y ≈ 0.254 (frozen y_S = 0.2529, arb). Every "×3900 over measured" ratio therefore reads **≈ ×215** (0F; ×1130 in 0Z). The x·y bounds themselves are unaffected (θ cancels in x·y).
