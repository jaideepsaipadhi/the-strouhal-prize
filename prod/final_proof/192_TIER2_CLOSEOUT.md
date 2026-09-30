# 192 — Tier-2 close-out: 116-1 at m = 7, Ω-column sign, k = 0 σ in the budget, Π_S/119-U, Stein–Weiss cross terms

## 1. Thm 116-1 at order m = 7
116-1 is already stated and proved for every m ≥ 1 (A_m = A·S_m, S_m = Σ_{j<m}(−E)^j; DF(x̄)A_m = I − (−E)^m by telescoping;
condition (1 − ζ_m)² > 2L‖A‖²σ_m²Y₀). Nothing in the proof uses m = 3. What 184 needs is a single global m; **take m = 7 for every
harmonic**: for k ≥ 2, ‖E^7‖ ≤ ‖E^3‖‖E‖^4 ≪ ‖E^3‖ ≤ 5e-3 and σ₇ = σ₃ + O(‖E‖³) (‖E²‖ ≤ 0.18), so nothing is lost there; k = 0, 1 get
ζ₇ ≈ 0.02 / 2–4e-3 (184). A k-dependent m would NOT be covered: S_{m_k} per harmonic does not telescope unless E commutes with the
harmonic projectors, and E couples harmonics through x̄'s time dependence.
**Caveat (unchanged):** 184's ζ, σ are per-harmonic, mean-flow linearisation values (IND); the cross-harmonic part of E (time-dependent
coefficients ū_j, j ≠ 0) is not in them. **CLOSED (theorem); numbers IND.**

## 2. Ω-column sign/normalisation (loop2 ZETA vs 105 §4)
Full linearisation: DF·(u, δΩ) = L u + c δΩ, c = ∂F/∂Ω. 105: L u₁ = Π₁y − δΩ c (+ R_G), A y ∋ −δΩ 𝒞_{χ₂}ζ, ζ = X((1−χ₁)c). Residual:
L(χ₁u₁) − δΩ L(χ₂ζ) + δΩ c − Π₁y = [L,χ₁]u₁ + χ₁(Π₁y − δΩc) − δΩ((1−χ₁)c + [L,χ₂]ζ) + δΩ c − Π₁y = **[L,χ₁]u₁ − δΩ[L,χ₂]ζ**.
Code: bordered core S u + b t = f (b = c/‖c‖, t = ‖c‖δΩ); Mc ψ − χ₁f = [L,χ₁]ψ − χ₁ b t, then + χ₁·BM·t cancels it, − t·Ez with
Ez = Mc_e ζ̃ − χ₂(1−χ₁)BM = [L,χ₂]ζ̃ (ζ̃ = ζ/‖c‖). Hence code E_c = [L,χ₁]u₁ − δΩ[L,χ₂]ζ exactly. Sign of c: lr_near.Jac(k) = Jac(0) + ikΩ·Mass
(measured shift 0.873i = 2iΩ at k = 2), so ∂/∂Ω at k = 1 is +i·Mass·ω₁ = +i e^{2X}om1 = the code's b. **CLOSED.**

## 3. k = 0 σ in the budget (bud_budget.py, 161's other constants; provisional)
| σ_core | C_core 470 | 3000 | 1.72e4 |
|---|---|---|---|
| 24 (unweighted k = 0, 184) | 7.1e-9 (M 245, K 18) | 1.8e-10 (268, 20) | 5.3e-12 (289, 21) |
| 80 (weighted α = ½, 188) | 6.4e-10 (260, 19) | 1.6e-11 (282, 21) | 4.8e-13 (302, 22) |
(packed-|R| allowances; 186: these are test-space-seminorm budgets and must be re-posed on ‖PF‖ — the relative factor (80/24)² ≈ 11 stands.)
**DONE (provisional)**; the route choice for I2 decides the row.

## 4. Π_S at |m| = 1, 2 and the 119-U recheck at k = 120–200
- Π_S at |m| = 1, 2: already **DECIDED** in 172 (edge split: Dirichlet at R₂ for |k| ≥ k_D ≤ 120, so every Π_S use is Dirichlet-edged with
  finite c_A = 5.693; the DtN-edge Π_S of 138 is withdrawn). Nothing left beyond 172's IND numbers.
- 119-U at k = 120–200: its role was the proxy y = sup a_k (9.7–48.9) → σ₃, R3 loss. **Superseded by direct measurement** (loop2, stream
  partition, Dirichlet edge at R_D = 100 = the 172 split, N192):
  | k | ‖E‖ (θ = 0.3) | ζ₃ | σ₃ |
  |---|---|---|---|
  | 120 | 0.0127 | 1.8e-14 | 1.006 |
  | 160 | 0.0112 | 9.9e-15 | 1.006 |
  | 200 | 0.0100 | 6.0e-15 | 1.005 |
  (θ = 1: ‖E‖ 0.034–0.042, σ₃ 1.017–1.021.) The 119-U proxy overestimated by ×10³. **CLOSED (IND).**

## 5. Stein–Weiss cross terms (k = 0 quadratic profiles; I7 residue)
The cross term was: Oseenlet E (drag/lift profiles) × perturbation v in the k = 0 data, f = ∇·(E⊗v + v⊗E), previously needing L¹ /
Stein–Weiss bounds because E⊗E ∉ L¹. In the weighted k = 0 class (α = ½) this is a direct consequence of 188-H4:
  ‖f‖_{Y^{(0)}_{1/2}} ≤ 1.6963·‖|x|^{1/2}(E⊗v + v⊗E)‖_{L²} ≤ 2·1.6963·sup_{r≥1}(r^{1/2}|E|)·‖v‖_{L²}.
sup r^{1/2}|E|: off the wake |E| ~ r^{-1} (→ 0); in the wake the deficit ≈ (D/√(4πνx))e^{-y²/(4νx)}, so r^{1/2}|E| → D/√(4πν) = A.
At Re = 65 (ν = 2/65, D ≈ 1.55): A ≈ 2.49 (group A uses the same A). **Cross-term constant ≈ 2·1.6963·2.49 ≈ 8.4 (IND: sup of the full
Oseenlet incl. near-field r ≥ 1 not yet evaluated; D from the orbit's C_d).** No L¹/Stein–Weiss fractional-integral bound is needed:
the weighted Riesz constant (exact Mellin, 188) is the Stein–Weiss input. **REDUCED to one sup (Oseenlet, explicit Bessel formula).**
Beyond R₀ = 200 the term is group A's (its linear Oseenlet-advection terms, subcritical in the anisotropic norms, rounds A2).

## Status
| item | status |
|---|---|
| 116-1 at m = 7 | CLOSED (uniform m = 7; theorem already general; k-dependent m not allowed) |
| Ω-column sign | CLOSED |
| k = 0 σ in budget | DONE (provisional, both routes tabulated) |
| Π_S \|m\| = 1, 2 | already DECIDED (172) |
| 119-U k = 120–200 | CLOSED (IND) by direct ζ₃/σ₃ |
| Stein–Weiss cross terms | REDUCED: constant 2·1.6963·sup r^{1/2}|E| ≈ 8.4; sup of the exact Oseenlet OPEN (1-D) |

## Referee 192 (supersedes the text above where they conflict)
- §1 AMEND: correct inequalities are ‖E⁷‖ ≤ ‖E³‖²‖E‖ (≈4e-5 at k = 2, where ‖E‖ = 1.71) and σ₇ ≤ σ₃ + ‖E³‖σ₄ (S₇ = S₃ + (−E)³S₄,
  σ₄ ≤ σ₃ + ‖E³‖). The "k-dependent m fails" argument was circular: if E is block-diagonal in k (184's model) ⊕S_{m_k} telescopes blockwise;
  if E couples harmonics, 184's per-harmonic numbers do not bound ‖E⁷‖ at all. **Uniform m = 7 is a choice for simplicity**; the coupling
  point belongs to the IND caveat. 116's S7 note (border rows commute with S_m) remains UNVERIFIED — listed.
- §2 ACCEPT with AMEND: the algebra uses χ₂ ≡ 1 on supp(1−χ₁) and the v30 partition identity Π₁y + Π₂y = Py (the χ₁Π₁y − Π₁y term cancels
  against the Π₂ block); commutators are [L,𝒞_χ] (code's [L,χ]^ψ is right, notation in §2 loose). The sign of b is right because
  ∂_Ω(Ω∂_τω̄) = ∂_τω̄ has k = 1 coefficient +i e^{2X}ω̄₁ **provided OM1 is the e^{+iτ} coefficient in Jac's convention** (the Jac shift itself
  is the linearised ∂_t, not ∂_Ω — justification corrected).
- §3 ACCEPT (provisional).
- §4 AMEND, not CLOSED: 172's Π_S model (R_D = 40, Ω 0.44144) ≠ loop2's (R_D = 100, Ω 0.4365); y = sup a_k (one cross block) vs the pair norm
  ‖E‖ is not apples-to-apples; Prop 119-F gives a_k ≥ c e^{-g₁}/ℓ > 0 uniformly in k **for the field partition** — the stream partition (v30)
  removes exactly that Leray-tail term (182: plateau 1.42 → 0.047). Grid refinement at k = 120 (θ = 0.3): ‖E‖ = 0.0079 / 0.0127 / 0.0141
  (N96 / N192 / N384), geometric → ≈0.015; ζ₃ ≤ 1e-13, σ₃ ≈ 1.007. But the Stokes layer √(ν/kΩ) ≈ 0.024 is below the grid spacing at r ≳ 2
  even at N384 — **the value is converging but not resolved; status IND, not closed.** "×10³" withdrawn.
- §5 REJECTED as written: at k = 0, v is not in L² (Oseen wake: ∫|v|² diverges logarithmically), so the v-factor needs a weight/anisotropic
  norm (H4′-type row). A = D/√(4πν) ≈ 2.49 is right with D ≡ C_d for radius 1 (ρ = U = 1, diameter 2); the near-field sup (D/2π·log) must
  be evaluated. Stein–Weiss cross terms → REDUCED to (i) a wake-admissible norm on v, (ii) sup r^{1/2}|E| incl. near field.
