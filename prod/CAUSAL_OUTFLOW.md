# Item 0 by mathematics: why the discrete Hopf point is hypersensitive, and the causal-outflow fix (for referee 36)

## 1. Measurement that motivates it (seconds; Re=44, 40x49, dealiased k=1 block; /tmp wm.py)
Radial profile of the max over angle, each normalised to its own max:
  r:            1     1.7    4.1    12     20     33     51     71     89     99
  |q_om|        1     4e-2   2e-2   4e-2   6e-2   7e-2   7e-2   8e-2   8e-2   8e-2    (direct mode: body + wake, fine)
  |p_om| (adj)  2e-3  1e-3   8e-3   0.10   0.15   0.26   0.44   0.57   0.50   0.21    (ADJOINT GROWS DOWNSTREAM)
  |p||q|        .25   3e-3   8e-3   7e-2   0.15   0.32   0.75   0.64   0.48   0.27    (wavemaker peaks at r ~ 50-70)
Physics (Giannetti & Luchini 2007, cylinder at Re ~ 47): the adjoint global mode lives near the body and upstream, and the
wavemaker (structural sensitivity) is confined to the recirculation bubble, r ≲ 3. Here the discrete wavemaker sits at
r ~ 50-70. The discrete eigenvalue is therefore controlled by the outer domain and its boundary, not by the physics.
This explains κ ≈ 600, the 8-unit pointwise/dealiased split, and why every ring treatment moves Re_c.

## 2. The mechanism: adjoint waves launched by the outflow boundary barely decay on their way upstream
Far wake, U ≈ 1, k=1, λ ≈ iΩ. Adjoint: −∂_x p − νΔp = λ̄ p (+ couplings that vanish off the near wake).
Modes e^{s x}: ν s² + s + λ̄ = 0 ⇒ s₋ ≈ −1/ν (decays upstream at once) and
    s₊ ≈ λ̄ + ν λ̄² ⇒ Re s₊ = ν Ω² ≈ 0.04·0.134 = 5.4e-3 (e-folding length ≈ 185 radii).
In the continuum on the infinite domain nothing downstream sources the s₊ branch, so the adjoint is body-localised.
On a truncated domain, any reflection coefficient ρ_ref of the outflow row for the DIRECT k=1 wake wave is, by duality,
a SOURCE for the adjoint s₊ branch at r = R. That wave reaches the wavemaker attenuated only by e^{−νΩ²R}:
  0.58 at R = 100, 0.90 at R = 20.
So  δλ ≈ ρ_ref · e^{−νΩ²R} · (overlap ≈ κ-scale)  — and it CANNOT be removed by enlarging R (length scale 185).
This is the same physics as the report-21/22 flux-decay scale 170/k² (C_k ∝ e^{−νk²Ω²x}), seen from the adjoint side.
The finite-difference pipeline (46.34, close to 46.7) is numerically dissipative at the far field: it damps exactly this
adjoint wave. That is why it "worked".

## 3. The fix: a CAUSAL (non-reflecting by construction) outflow in the wake sector
The far wake is parabolic: for x > R the direct solution is determined by the data at x = R (the up-to-down direction).
An exactly non-reflecting outflow for the direct problem is therefore a parabolic/advective condition, not an elliptic DtN.
In the RETARDED (phase-conjugated) frame this is especially simple: the conjugation removed e^{−ikΩx/U_c}, so the
advective outflow condition (ikΩ + U_c ∂_x)ω = 0 becomes, for the conjugated field,
    ∂_x ŵ_k = ik(Ω/U_c − Φ_x) ŵ_k  ≈ 0   in the wake sector (Φ_x = Ω0/U_c there),
i.e. a homogeneous Neumann condition up to the residual phase-speed defect (Ω−Ω0)/U_c, which is known and included exactly.
Off the wake sector the existing (resummed) DtN row is kept: there the solution is potential and decays in |y| on the
scale 1/(kΩ) = 2.6, so reflection there is harmless (no convective adjoint channel).
Blend: row = χ_w(θ)·[causal row] + (1 − χ_w)·[DtN row], with χ_w = 1 on the wake sector |y| ≤ y_w (y_w ≈ 3√(νR)).
Defect of the causal row: it drops ν∂_x² relative to the advection, relative size ν·kΩ/U_c ≈ 0.018 per wake-sector row.
By duality its eigenvalue effect is ≤ 0.018 · (adjoint amplitude at the ring). With the adjoint no longer boundary-sourced,
that amplitude is set by the physical (body-localised) adjoint, e^{−...} small at R. The effect is second order.

## 4. Consequences (why this makes Item 0 simple)
(a) The eigenvalue becomes controlled by the physical wavemaker (r ≲ 3-5), so it should be INSENSITIVE to R, to the
    ring treatment, and to the pointwise/dealiased choice. Predictions:
    - dealiased and pointwise Re_c agree within ~0.2 already at (40,49);
    - the discrete wavemaker |p||q| peaks at r ≲ 5;
    - Re_c(R=50) ≈ Re_c(R=100).
(b) Therefore Re_c can be computed on a SMALL domain (R ~ 30-50) where Np = 49 resolves the mode (spectrum at r=33
    decays to ~6e-3 at m=24): cheap, seconds per eigenvalue.
(c) The same causal row makes the ORBIT problem well-conditioned (no boundary-sourced adjoint), so the Newton/normal-form
    seed and the NK inverse bounds (b ~ ||L^{-1}||) inherit the physical conditioning instead of κ ~ 600.
(d) Certificate compatibility: for the rigorous exterior (group A) the interface at R0 is handled by the certified DtN
    (A1/A2); the causal row is a device for the NUMERICAL x̄ and eigen-computations. Its defect enters Y like any other
    residual, and Y is evaluated by C1a on the true equations.

## 5. Cheapest decisive test (one readout, seconds after the existing steady state)
At Re = 44, 46, 48 on (40,49) with the causal wake-sector row (dealiased and pointwise):
  PASS if (i) the two Re_c agree within 0.2, (ii) the wavemaker peaks at r ≲ 5, (iii) |p_om| decays downstream.

## Referee report 36 (adversarial, math only)

**§1 Measurement and the Giannetti-Luchini comparison: STANDS (strong evidence).** The discrete adjoint grows downstream (0.002 at r = 1 to 0.57 at r = 71), and the wavemaker peaks at r ~ 50-70. For the cylinder near onset the adjoint mode is body/upstream-localised, and the structural sensitivity sits in the recirculation bubble (r ≲ 2-3; G&L 2007). The discrete eigenvalue is therefore boundary-controlled. This explains κ ≈ 600 and the sensitivity to every ring treatment.
- Caveat: the diagnostic uses ω-components only. The proper wavemaker is ||u†|| ||u|| (velocity).

**§2 Adjoint dispersion and duality: STANDS in substance; PATCH in details.**
- Sign convention: with u_t = Lu, L = −∂x + νΔ, the L²-adjoint is L* = +∂x + νΔ, and L*p = λ̄p gives νs² + s − λ̄ = 0 (the file writes +λ̄).
  - The real part is unaffected: s₊ = λ̄ − νλ̄² ⇒ **Re s₊ = νΩ² = 0.04 × 0.366² = 5.4e-3** (e-folding 185) ✓. Only the phase sign differs.
  - Re s₊ > 0 means the branch grows with x, so it is excluded on the infinite domain and admissible (sourced) only by a truncation boundary. ✓
- Duality (the direct-wave reflection coefficient is the adjoint s₊ source): STANDS (the adjoint of a reflecting outflow row admits the incoming adjoint branch).
- **The reflection is intrinsic, not only numerical.** The current ω ring row is the UNIFORM-flow Oseen DtN. At R = 100 the wake deficit on the axis is ε = A/√R ≈ 0.21, so the row mismatches the true wake wave by O(ε): **ρ_ref ~ 0.1-0.2** (the same finding as report 33, A1 tail).
- "Cannot be cured by enlarging R": OVERSTATED. The attenuation e^{−νΩ²R} reaches 0.07 at R = 500 and 1e-3 at R ≈ 1300. It is impractical, not impossible.
- "FD worked because it is dissipative": PLAUSIBLE, and quantitatively strong. First-order-type numerical viscosity at the FD far field is ~Uh/2 with h ≈ 4.4 (Δξ = 0.073 at r ≈ 60, report 26), so ν_num ≈ 2 >> ν. That shortens the adjoint e-folding length from 185 to about 4.

**§3 The causal row.**
- **Sign: PATCH.** From (ikΩ + U_c∂x)ω = 0 with ω = e^{−ikΦ}ŵ: U_c(∂x − ikΦ_x)ŵ + ikΩŵ = 0, so **∂x ŵ = ik(Φ_x − Ω/U_c) ŵ** (the file has the opposite sign). It is harmless where Φ_x = Ω0/U_c, but it matters for the residual-defect term.
- **"Exactly non-reflecting by construction": FALSE.** The advective condition is a first-order absorbing condition. Its reflection coefficient is ≈ |κ_true − kΩ/U_c|/(2kΩ/U_c) plus the dropped diffusion.
  - The dropped ν∂x² term is relative ν kΩ/U_c² ≈ 0.021, ✓ as claimed.
  - But the wave's true phase speed at R is NOT known a priori: the deficit is still ≈ 0.2 on the axis at x = 100, and U_c = 0.85 is a fitted constant. A few-% phase-speed error gives ρ_ref ~ 2-5%.
- **"The effect is second order": FAILS.** The adjoint is sourced BY ρ_ref, so δλ ~ ρ_ref · e^{−νΩ²R} · (overlap), which is FIRST order in ρ_ref. The gain is the reduction of ρ_ref from ~0.2 to ~0.02-0.05, i.e. a factor of 5-10, not a second-order effect.
  - Improve it by setting U_c from the computed wave (fit the local phase gradient of the direct k=1 mode at the ring and iterate once), or by adding the second-order (ν∂x² and ν∂y²) terms: a higher-order absorbing condition.
- **k = 0: the row must NOT be applied at k = 0.** It reduces there to ∂x ω = 0, which is wrong for the steady wake (∂x ω_0 ~ −ω_0/x, an O(1/R) defect in the base flow and drag). Apply it for k ≠ 0 only; keep the k=0 DtN, or a parabolic k=0 row.
- **Well-posedness: STANDS.** Replacing the ω ring row by the first-order advective Robin row keeps one BC for ω, and the ψ row (Laplace Λ) is unchanged. The energy boundary term on the outflow with Neumann-type data has the dissipative sign (U·n > 0). A proof for the blended nonlocal row still needs writing.
- **Blend width: PATCH.** y_w = 3√(νR) = 6 cuts the vortical profile (σ ≈ √(2νR) = 2.83) at e^{−(6/2.83)²/2} ≈ 0.1, so 10% of the wave sees a mixed row.
  - Off the wake ω ≈ 0, so the ω row is trivially satisfied either way (the ψ row is unchanged). Widening the sector costs nothing: take **y_w ≈ σ√(2 ln(1/tol)) ≈ 15** (tol 1e-6).

**§4 Predictions and the §5 test.**
- (a)/§5: good falsifiers. But report 35 attributes the pointwise/dealiased split to φ-aliasing (the P2 test). The two hypotheses compete; **run both:** §5 (causal row at Np = 49) AND P2 (Np 97, old row). Only one of them should close the split.
- (b) A small domain (R ~ 30-50): DCHEB is defined for Rn = 100 only (asserted), so a refit is needed. It is fine for eigen-diagnostics.
- (c) Orbit conditioning: plausible.
- **(d) Certificate compatibility: FAILS as stated.** "The causal row's defect enters Y like any other residual" is true, but it is FATAL. An x̄ computed with the causal row violates the TRUE exterior coupling at the ring by about ρ_ref × |trace| ~ 1e-2 to 1e-3. Under the DtN architecture (reports 24, 33) that is a boundary residual of the true problem, orders above Y ≈ 1e-7.
  - Use the causal row only for diagnostics, eigen-computations, seeds and preconditioning. The FINAL x̄ must be solved with the certified D_true row (A1/A2).

**Cleaner exact options.**
- The exact transparent condition IS the true exterior DtN D_true (A1/A2). Using it for x̄ is non-reflecting by construction, up to its certified error.
- But A1/A2's exterior solves face the SAME slow adjoint decay at THEIR far boundary R_big: a far-closure error reaches R0 attenuated only by e^{−νΩ²(R_big − R0)}. For the pass rule r_m ≲ 1e-5 this needs **R_big − R0 ≳ 185 × ln(1e5) ≈ 2100 radii** with a reflecting closure. This is a serious cost warning for report 33.
- Fix: close the exterior solves with a CAUSAL PARABOLIC MARCH beyond some x_m (the group-A OU machinery). It is non-reflecting by construction for the parabolic part, and its dropped ellipticity O(ν/x) is small and certifiable via b0_A. Keep elliptic solves only on R0 < r < x_m.
- A PML (complex stretching in the wake sector) or a sponge: fine for NUMERICS. They cannot give a certified residual inside the layer, so they must lie OUTSIDE the certified region. They can serve as the far closure of the exterior solves only if their reflection is bounded; the parabolic march is cleaner.

| item | verdict |
|---|---|
| §1 measurement / G&L | STANDS |
| §2 dispersion | STANDS (sign convention: νs² + s − λ̄; Re s₊ = νΩ²) |
| §2 duality | STANDS; the reflection is intrinsic (uniform-Oseen DtN vs a deficit of 0.21) |
| "cannot cure by R" | overstated (impractical) |
| FD dissipative | plausible (ν_num ~ 2) |
| causal row sign | PATCH |
| "non-reflecting by construction" / "second order" | FAIL (first order in ρ_ref ≈ 0.02-0.05; a 5-10x gain) |
| k = 0 | PATCH: exclude k = 0 |
| well-posedness | STANDS (proof of the blend to write) |
| blend width | PATCH: y_w ≈ 15 |
| predictions / test | accept; run together with P2 |
| (d) certificate | FAILS as stated: diagnostics only; the final x̄ needs D_true |
| exact alternatives | D_true; its exterior solves need a causal parabolic far closure (else R_big − R0 ≳ 2000) |

## Round 2 (by hand): the cheapest closure of Item 0 — a sensitivity-weighted absorbing buffer with an a-posteriori estimator
### 2.1 The eigenvalue only needs resolution where the wavemaker lives
For a simple eigenvalue λ of A v = λ M v with right/left vectors q, p:
  δλ = <p, δA q>/<p, M q> + O(κ ||δA||²),
so any modification δA supported in a region Ω_b changes λ by at most (sup|δA| on Ω_b)·W(Ω_b)/|<p,Mq>|,
where W(Ω_b) = ∫_{Ω_b} |p||q| is the wavemaker mass there. The PHYSICAL wavemaker is at r ≲ 3–5 (Giannetti–Luchini), and the
physical adjoint decays downstream (it propagates upstream from zero data at infinity; the only downstream support is the
elliptic ψ-coupling, which decays like e^{−kΩ|y|} away from the wake and does not travel downstream).
=> Everything beyond a buffer radius R_b (grid resolution there, the ring row, the exterior physics) affects λ only through
   W(r > R_b) — PROVIDED the truncation does not SOURCE the adjoint there (report 36: the current ring row does, at 10–20%).
### 2.2 Absorbing buffer (sponge) kills the source instead of avoiding it
Add −σ(x,y)ω to the k ≥ 1 vorticity rows (never k=0), σ = σ0·S((x − R_b)/w)·χ(r > R_b), S a smooth 0→1 step.
 - Direct wave entering the buffer: damped by e^{−∫σ dx/U_c}.
 - Adjoint wave launched at the ring (s₊ branch, group speed ≈ U upstream): damped by the SAME factor on its way back to R_b.
   Round-trip reflection seen by the wavemaker: ρ_eff = ρ_ref·e^{−2∫σ/U}.
 - Choice: ρ_ref ≲ 0.2 (current ring row), target ρ_eff ≤ 1e-4 ⇒ ∫σ dx ≥ ½ ln(2e3)·U = 3.8.
   With R_b = 30, buffer length 70: σ0 ≈ 0.1 (after the ramp). Ramp width w ≳ 2 wavelengths (≈ 30) keeps the onset
   reflection ~ e^{−(kΩ/U_c)w} ≈ e^{−13}: negligible.
 - Cost of the sponge itself (it is a modelling change inside Ω_b): δλ_sponge = −<p, σ M q>/<p, M q>, bounded by
   σ0·W(r > R_b)/|<p,Mq>|. This is COMPUTABLE a posteriori from the same p, q (no extra solves).
### 2.3 The resulting cheap, self-checking procedure for Item 0
On the EXISTING grid (40,49), cached steady states, k=1 block with the sponge:
  (i) λ(Re) at 44/46/48, dealiased and pointwise;
  (ii) diagnostics from the same p, q:
      - wavemaker location (should move to r ≲ 5);
      - condition number κ (should drop from ~600 to O(10));
      - estimator E = σ0·W(r > R_b)/|<p,Mq>|;
      - resolution indicator: the angular spectrum of q, p restricted to r < R_b (needs to decay there only).
  (iii) consistency: λ at (R_b, σ0) = (30, 0.1) vs (40, 0.15). The difference must be ≲ E.
  PASS ⇔ pointwise and dealiased Re_c agree within 0.2, and E·(dRe/dσ)^{-1} < 0.1 in Re_c.
Cost: 3 Re × 2 discretisations × ~3 frequency iterations × a few seconds = about 1–2 minutes. No new steady solves, no
higher Np (grid-scale content beyond R_b is invisible to λ once W(r > R_b) is small).
### 2.4 Why the φ-aliasing split (report 35) should also disappear
Report 35's defect lives in the metric-carrying advective products, which are large only at the outer ring (Th^{-1} ≈ 16).
Its eigenvalue effect is again <p, ΔA q>: with the wavemaker pulled in to r ≲ 5 (Th^{-1} ≤ 4 there, ρ^24 ≈ 1e-8),
the aliasing contribution drops by W(outer)/W(total). So ONE fix addresses both competing explanations.
If the split survives the sponge, report 35's mechanism is real in the inner region, and Np must rise.
### 2.5 What remains for the orbit / certificate (unchanged by this)
- The sponge is a device for Re_c, the eigenvector, the normal-form seed and the preconditioner.
- The final x̄ is solved with the certified D_true (A1/A2), whose exterior solves are closed by the group-A causal march
  (report 36).

## Referee report 37 (adversarial, math only; Round 2 of CAUSAL_OUTFLOW)

**2.1 Wavemaker-weighted perturbation: STANDS to first order; the downstream-decay claim is a PATCH.**
- δλ = ⟨p, (δA − λδM) q⟩/⟨p, M q⟩ + O(κ||δA||²) ✓.
- "At most (sup|δA|) W(Ω_b)/|⟨p, Mq⟩|" is a FIRST-ORDER statement. It is only trustworthy once κ||δA|| << 1 (see 2.2).
- **The physical adjoint does not decay exponentially downstream.**
  - Its vortical part does (the s₋ ≈ −1/ν branch).
  - But the adjoint is coupled through the ELLIPTIC ψ† (Poisson), whose Green's function decays ALGEBRAICALLY (log r and 1/r), not like e^{−kΩ|y|}. That exponential applies only to x-oscillating sources such as the direct wave's vortex sheet.
  - The adjoint production terms (the adjoint of u·∇Ω_base, i.e. ψ† times the wake gradient ∇Ω_base, which decays only like x^{-1}-x^{-3/2}) re-source ω† all along the wake.
  - So the physical W(r > R_b) has an ALGEBRAIC tail. It is small, but it must be MEASURED, not assumed exponentially small. The consistency check (iii) is what does this.

**2.2 The sponge.**
- **ω rows only, k ≥ 1 only: STANDS.** A linear damping −σω in the vorticity equation is a legitimate modified MODEL: ψ follows from Poisson, so the flow stays divergence-free automatically.
  - No velocity-form or ψ treatment is needed. (The equivalent body force has curl F = −σω, which exists; it is not −σu, but it need not be.)
  - Excluding k = 0 keeps the base and the drag intact. ✓
- **Conjugated frame / Φ band: STANDS.** −σω = e^{−ikΦ}(−σŵ): the sponge is a multiplier, so it commutes with the phase. Where the region x > R_b overlaps the band, ω ≈ 0, so the ω rows are unaffected.
- **Round-trip arithmetic: STANDS.**
  - With the sponge, the adjoint relation is νs² + s − (λ̄ + σ) = 0, so Re s₊ ≈ σ + νΩ² and the upstream attenuation is e^{−∫σ dx/U}. The direct wave is damped by the same factor.
  - Target ρ_ref e^{−2I} <= 1e-4 with ρ_ref = 0.2 gives I >= ½ ln 2000 = 3.8 ✓. With σ0 = 0.1 over 70 (ramp 30), ∫σ ≈ 5.5 ✓.
  - Adjoint group speed ≈ U (upstream): consistent with s₊ ≈ λ̄ − νλ̄².
- **Ramp reflection e^{−13}: PATCH.**
  - That estimate is the ANALYTIC-profile result, ~ e^{−c κ w}.
  - The proposed S step is C^∞ but Gevrey (e^{−1/u}). For Gevrey ramps the reflection decays only like exp(−c√(κw)) ≈ e^{−c·3.7}, i.e. ~1e-2-1e-3.
  - Use an ANALYTIC ramp (e.g. σ0(1 + tanh((x − R_b − w/2)/(w/4)))/2). For a tanh profile the reflection is ~ e^{−πκw/4-ish}: negligible.
- **The a-posteriori estimator E = σ0 W(r > R_b)/|⟨p, Mq⟩|: PATCH (partly self-fulfilling).**
  - It is evaluated with the SPONGED p, q. Their mass in the buffer has been ABSORBED, so E is small by construction.
  - It bounds the first-order effect of the sponge's local damping on the sponged mode. It does NOT bound the difference from the untruncated continuum problem (the reflection the sponge suppresses, and the algebraic adjoint tail it truncates).
  - Before the fix (κ ≈ 600) the first-order formula is invalid (κσ0² ≈ 6). After the fix it is usable ONLY together with the parameter-sweep check (iii).
  - Make (iii) three-point, e.g. (R_b, σ0) ∈ {(30, 0.1), (40, 0.15), (50, 0.1)}, and require a monotone, converging λ.

**2.4 One fix for both explanations: STANDS as a hypothesis.** At r <= 5, δ ≈ 0.2, so Th^{-1} <= 5 and ρ ≈ 0.52, giving ρ^24 ≈ 1.6e-7 (≈ 1e-8 quoted; same conclusion). With the wavemaker pulled in, the metric-aliasing contribution drops by W(outer)/W(total). The fallback ("if the split survives, raise Np") is correct.

**2.3 PASS rule: NOT sufficient to close Item 0.** Pointwise/dealiased agreement is an ALIASING check, not a truncation-convergence check. A trustworthy discrete Re_c and mode also need:
- (1) **Convergence in the inner region:** repeat at (56,65) (or N+16, Np+16) with the same sponge. Re_c changes by < 0.1 and Om_c by < 1e-3.
- (2) **Physical window:** Re_c ∈ [45.5, 48.0] and Om_c ∈ [0.360, 0.393] (report 32).
- (3) **Diagnostics promoted to PASS criteria:** κ <= 50, and the wavemaker peak (velocity-based) at r <= 5.
- (4) **The (R_b, σ0) sweep:** three points, |ΔRe_c| < 0.1.
- (5) **Before x̄: model consistency with the final closure.**
  - The sponged model is a device. The x̄ solve uses the D_true closure (A1/A2), with no sponge.
  - Check that the D_true-closed k=1 eigenvalue (once D_true exists) matches the sponged Re_c within 0.1, or at least that the D_true reflection is below the sponge's residual reflection.
  - Also reconcile the interface radius: interior Rn = 100 (DCHEB fixed), the group-A R0 = 200, and the sponge region R_b = 30-100 all sit INSIDE the interior domain. They must be switched off (σ = 0) in the final x̄ solve, or the interior would solve a modified equation.

| item | verdict |
|---|---|
| 2.1 first-order weighting | STANDS (first order only) |
| 2.1 downstream decay | PATCH: algebraic tail via ψ† and the wake production; measure it |
| estimator with κ ≈ 600 | invalid before the fix; after, only with the sweep (iii) |
| sponge × conjugation / Φ band | STANDS |
| σ on ω rows only | STANDS (a consistent model; no ψ treatment needed) |
| round-trip arithmetic / group speed | STANDS (I >= 3.8; ∫σ ≈ 5.5) |
| ramp reflection e^{−13} | PATCH: Gevrey S gives ~1e-2-1e-3; use a tanh ramp |
| one fix for both | STANDS as a hypothesis (the fallback is correct) |
| PASS rule | INSUFFICIENT: add inner-region convergence, the physical window, κ/wavemaker criteria, a 3-point sweep, and model consistency with the D_true closure (sponge OFF in the final x̄) |

## Sponge readout (Sept 26, 40x49, cached steady states; spec_pc sponge=(Rb,s0,w=10), tanh ramp; /tmp sp.py)
 (Rb,s0)     disc     Re_c    Om_c    growth 44/46/48              kappa        wavemaker(vel) peak r
 (30,0.10)   dealias  50.28   .3639   -1.38e-2 -9.22e-3 -4.80e-3   799 698 631  1.0 (body)
 (30,0.10)   pointw   none    -       -1.92e-2 -1.64e-2 -1.39e-2   865 774 717  1.0
 (40,0.15)   dealias  49.25   .3593   -1.10e-2 -6.69e-3 -2.52e-3   754 679 627  1.0
 (40,0.15)   pointw   none    -       -2.27e-2 -2.23e-2 -2.23e-2   653 686 712  1.0
 (25,0.08)   dealias  50.70   .3623   -1.49e-2 -1.01e-2 -5.57e-3   911 739 642  1.0
 (25,0.08)   pointw   53.47   .3638   -2.48e-2 -2.29e-2 -1.93e-2   1854 2169 1162 1.0
Criteria: aliasing FAIL (the split persists and reverses); conditioning FAIL (kappa 600-2000; the wavemaker DID move to the body);
sponge independence FAIL (dealiased 49.2-50.7, spread 1.5); physical window FAIL (all > 48). Inner refinement: not run.
Reading: the outflow mechanism was real (the wavemaker moved from r~50-70 to the body) but it is NOT the whole story. kappa stays
~600+ with the wavemaker at the body, so the non-normality is intrinsic (convective non-normality of the wake global mode).
The kappa ≤ 50 rule is likely physically unattainable and should be revised. The persisting pointwise/dealiased split with a
body-localised wavemaker points to report 35's phi-aliasing in the INNER region => P2 (higher Np) is now the discriminating step.
