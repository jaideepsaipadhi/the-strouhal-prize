# 195 — Decay citation (literature verdict + replacement lemma), the R₀-trace Ladyzhenskaya constant, group-A consolidated statement

## 1. The decay citation — no citable 2-D large-data theorem; replaced by an integrability lemma
**Literature (checked Sept 2026):**
- Eiter, *Existence and Spatial Decay of Periodic Navier–Stokes Flows in Exterior Domains* (Logos, 2020): the purely periodic part v⊥ decays
  homogeneously and faster than the steady part — **exterior-domain pointwise decay proved for n = 3**, whole space for n ≥ 2, and in the
  existence framework with **small data**.
- *Time-periodic solutions to the Navier–Stokes equations on the whole space including the two-dimensional case* (arXiv 2312.10878):
  existence for n ≥ 3 with small forcing; **for n = 2 a non-existence result** (the critical bilinear estimate fails) — 2-D is genuinely harder.
- Galdi (arXiv 1506.02945, 2-D bifurcation past a cylinder): existence near the critical Reynolds number (small amplitude), no large-data decay.
Verdict: **no theorem covers 2-D, exterior, time-periodic, Re = 65 (large data).** As guessed, the citation route is closed; the property must
come from our own norms.

**Replacement (what H9/H4 actually use).** The pointwise hypotheses G = o(r^{-1}), ∇G = o(r^{-2}) were only needed to kill the two boundary
terms at infinity in the double integration by parts (190/191): ∮_{|x|=ρ} G·n ∂h ds (∂h = O(1)) and ∮_{|x|=ρ} (∇·G) h ds (h = O(ρ)).
**Lemma 195-I.** If r^{1/2}G ∈ L² and r∇G ∈ L² on {r > 1}, both boundary terms vanish along a sequence ρ_n → ∞.
*Proof.* With f(ρ) := ρ²∫_{|x|=ρ}(|G|² + |∇G|²)ds·ρ^{-1}·… — precisely: ∫₁^∞ [ρ∫_{|x|=ρ}|G|²ds + ρ²∫_{|x|=ρ}|∇G|²ds] dρ
= ‖r^{1/2}G‖² + ‖r∇G‖² < ∞, so liminf_{ρ→∞} ρ·[ρ∫|G|²ds + ρ²∫|∇G|²ds] = 0 (else the integrand ≥ c/ρ). Along that sequence:
|∮G·n∂h ds| ≤ C(2πρ)^{1/2}(∫|G|²ds)^{1/2} = C√(2π)(ρ∫|G|²ds)^{1/2} → 0 and |∮(∇·G)h ds| ≤ Cρ(2πρ)^{1/2}(∫|∇G|²ds)^{1/2} =
C√(2π)(ρ³∫|∇G|²ds)^{1/2} → 0. ∎
So the decay hypothesis becomes an **integrability** condition, which holds for every G = v⊗w with v, w in the k ≠ 0 X-norm once that norm
carries the mild weight of H4′: ‖r^{1/2}v⊗w‖ ≤ ‖r^{1/4}v‖_{L⁴}‖r^{1/4}w‖_{L⁴}, ‖r∇(v⊗w)‖ ≤ ‖r^{1/2}∇v‖‖r^{1/2}w‖_{L^∞}+… (the second needs a
weighted sup or L⁴–L⁴ split: part of H4′). For the Oseenlet cross terms (192/193) the weights are explicit. **Decay item: CLOSED as a
citation question (negative); REPLACED by Lemma 195-I + H4′.**

## 2. H4′/H5/H8 trace/extension part: Ladyzhenskaya on [1, R₀] with a live trace at R₀
Ladyzhenskaya on R² (proved in the corpus, 133 §2.2): ‖f‖⁴_{L⁴} ≤ ½‖f‖²‖∇f‖² (vector fields via |∇|u|| ≤ |∇u|).
Extension E for g on D = {1 < r < R₀}, g = 0 on r = 1: by 0 inside the disk; across r = R₀ by radial reflection r′ = 2R₀ − r on
[R₀, 3R₀/2], times a cutoff χ (smoothstep, χ = 1 at R₀, 0 at 3R₀/2, |χ′| ≤ 3/R₀).
- area Jacobian r/r′ ≤ 3 on the collar ⇒ ‖g̃‖²_{collar} ≤ 3‖g‖²_{[R₀/2,R₀]}; ∂_r flips sign, (1/r)∂_θ shrinks (r > r′) ⇒ ‖∇g̃‖² ≤ 3‖∇g‖²;
- ‖Eg‖² ≤ 4‖g‖², ‖∇Eg‖ ≤ (1 + √3)‖∇g‖ + (3√3/R₀)‖g‖.
**⇒ ‖g‖²_{L⁴(D)} ≤ √2·‖g‖·[(1 + √3)‖∇g‖ + (3√3/R₀)‖g‖] = 3.864‖g‖‖∇g‖ + (7.348/R₀)‖g‖²**  (0.0367‖g‖² at R₀ = 200).
Compared with the whole-plane constant (‖g‖²_{L⁴} ≤ 0.707‖g‖‖∇g‖) the live trace costs ×5.5 on the product term — R₀-independent. The
R₀-growth of the H4′/H5/H8 losses therefore comes only from the inner inverse (to be measured on the R = 200 orbit). **CLOSED (explicit).**

## 3. Group A (k = 0 far wake, r ≥ R₀) — consolidated statement (from the A-rounds 1–16, re65 recert, 195 rerun)
**Theorem A (as proved, with the open items marked).** Linearised k = 0 far-wake problem in similarity variables τ = ln x, η = y/√(νx): an
OU/Hermite marching problem; zero mode = momentum flux (A1 scalar border); deficit amplitude A = D/√(4πν).
Proved constants (arb, Re = 65, D = C_d = 1.3635, R₀ = 200, final 3-zone weight λ₀ = 0.98, γ = 6.92; scripts re65/agrp_*):
| quantity | value | status |
|---|---|---|
| gap (odd class, ⊥ flux) | g ≥ 0.9307 | PROVED (C1, arb) |
| ‖T̃‖, ‖Z‖, leak | 1.6754, 1.0003, 1.0001 | PROVED |
| C_L̃, C_T̃ (weight-transferred) | 1.4202, 2.6629 | PROVED |
| Γ, Γ_g | 1.7019, 4.0086 | PROVED (formula chain) |
| Γ₁ | 2.4103 | **DISPUTED** (referee 12: localised 2nd-level estimate needs recompute, ≈33 in round 12; round 15–16 tail lemma restored 2.356 conditional on the write-up) |
| b0_A, Z2_00 | 18.37, 2.447 | PROVED as formula evaluations; b0_A inherits Γ₁'s dispute |
| C_M·R₀^{-1/2} | 0.1332 | PROVED |
Further proved/closed pieces: f0/f1 split and oscillator conjugation (c₁ = 1.375), ‖T0‖ form-norm, C_L via the exact identity (arb 1.535 in the
H-weight), f0 time-regularity (parabolic dilation D_p), f_c potential/vortical split, Biot–Savart linear loop ≤ 0.80 (conditional on the tail
lemma write-up), drift gap 0.9029, E0 negligible, Poisson log, Dv entrainment.
**Open items of group A (unchanged by this round):** (A-i) the localised second-level estimate for Γ₁ in the final weight (dispute);
(A-ii) f₂ component constant Z2_par ~ 3e3 (radii-polynomial margin — needs the residual ~5e-7 in group A's own norm); (A-iii) interface
outputs at x = R₀ (traces |y| ≤ 22.6, Q(R₀) + σ, E_int back-reaction — this is H3); (A-iv) the near-source ε_ell defect as an H bound;
(A-v) exact-Oseen far constants (intermediate range) for the free part; (A-vi) Φ_nl and s need x̄ (now: the R = 200 orbit).
So group A is **proved in structure with explicit constants, conditional on (A-i)–(A-vi)**; (A-iii) and (A-vi) are exactly H1/H3's data.

## Referee 195 (amendments applied; supersede the text above where they conflict)
- §1: literature verdict stands (negative). 2312.10878's 2-D result is quoted as: Thm 1.5 — for 1 ≤ p ≤ 2 there are small periodic forces
  with NO T-periodic solution in the critical Besov class (ill-posedness in that class), not a blanket 2-D non-existence. Eiter's exterior
  pointwise decay: n = 3 (not re-checked by the referee). Lemma 195-I ACCEPT — clean statement: F(ρ) := ρ∮|G|²ds + ρ²∮|∇G|²ds,
  ∫₁^∞F dρ = ‖r^{1/2}G‖² + ‖r∇G‖² < ∞ ⇒ liminf ρF(ρ) = 0; both boundary terms are ≤ C(ρF)^{1/2} (|∇·G| ≤ √2|∇G|), so they vanish
  along the SAME sequence. Status: **decay citation → REPLACED by Lemma 195-I; the ‖r∇(v⊗w)‖ bound is part of H4′ (not yet written) —
  "reduced to H4′", not closed.**
- §2 ACCEPT (numbers correct); direction wording fixed: on the collar r′ > r (Jacobian r′/r ≤ 3, tangential derivative shrinks); needs
  R₀/2 > 1. **Tightened (disjoint supports add in squares):** ‖∇Eg‖ ≤ 2‖∇g‖ + (3√3/R₀)‖g‖ ⇒
  **‖g‖²_{L⁴(D)} ≤ 2.828‖g‖‖∇g‖ + (7.348/R₀)‖g‖²** (×4.0 vs whole plane). Ladyzhenskaya ½-form is valid (not sharp; safe).
- §3 AMEND: retitled **"Theorem A (conditional on A-i…A-vi)"**; the Biot–Savart loop ≤ 0.80 moves to the conditional list (depends on the
  tail-lemma write-up); Γ₁ = 2.4103 (this rerun) / 2.356 (round 15–16) are CONDITIONAL, and b0_A, Z2_00 as quoted use the rerun's Γ₁
  (2.4103) — they inherit the dispute. Γ, Γ_g are first-level quantities (no Γ₁ input in agrp_r8c's C3 formulas) — to be confirmed line by
  line in the write-up.
