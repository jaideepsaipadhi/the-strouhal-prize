# 117 — k = 0 core norm and the ring loop: the loop cancels exactly under transparency

2026-09-28, round v22/v23. Inputs: ROUND_V22_CONTEXT; 112 (ring couplings, §6 REQUIREMENT K0), 105 (parametrix), 110 (k = 0 anisotropic wake norm), 12 (W-weights), 108 (Thm 1 on D₂, BC at R₂), 56/74/90 (certinv2).
New scripts: `scripts/k0n_loop.py` (weighted-sup majorant loop) → `k0n_loop_quick_20_1e3.{log,json}`, `k0n_loop_quick_20_1e4.log` (100–160 s each); `scripts/k0n_cancel.py` (spectral identity check) → `k0n_cancel_N512.log`, `k0n_cancel_N1024.log` (< 1 min each).
**No other file edited; 02 not edited.** Labels: PROVED / IND (float, indicative) / OPEN / REQUIREMENT.

## 0. Verdict

1. **The task as posed (find a weight in which the majorant loop is < 1) FAILS, and it fails for a structural reason [IND].** I ran the 112 pointwise route in weighted-sup core norms: ω = W²(1+r)^β((1+r)/(1+s))^γ, where β = γ = 0 is exactly 12's FORCE-column weight, which matches the exterior's k = 0 data weight on the overlap. Nine weights were scanned. The majorant Π_c is **7.5e2–1e9** at (20, 10⁴) and **4.4e3–1.8e8** at (20, 10³). The best case is γ = ½, β = 0: 749 at (20, 10⁴). No weight comes near 1.
2. **Why: the true loop is ZERO, and majorants cannot see it [PROVED].** Lemma 117-T: suppose the core solver C is *transparent* for the exterior reference L_w. That means u₁ = Cy continues past the D₂ edge as an L_w-solution in the class where X̂ = L_w⁻¹ is injective, and C inverts L = L_w on r ≥ ρ_b. Then
   - **XY ≡ 0 exactly**, at every k and in every norm;
   - E³ = 0, so **A₃ = A(I − E + E²) is an exact right inverse of DF(x̄) up to Z₁**.
   - Consequence: 112's k = 0 Π_c ≈ 6e3–2e4 was computed in the whole-plane proxy (C = X = Oseen⁻¹). That proxy is transparent, so the true Π_c there is 0. The same holds for 112's k ≥ 1 values 0.08–0.15 and for its "R₂ ≥ 10⁴" requirement. **All of them are majorant artefacts.**
3. **Numerical confirmation [IND, spectral].** `k0n_cancel.py` computes E_{e→c}E_{c→e}y for C = X on a periodic box, with 112's cuts and gauges.
   - ‖XYy‖/‖y‖ = 1.9e-6 → **7.1e-9** (N = 512 → 1024) at k = 0 (λ = 1e-2), 6e-8 at λ = 1e-3, and 1.1e-9 at k = 1. This is spectral convergence to 0.
   - Meanwhile ‖Yy‖/‖y‖ = O(1–10).
   - With a mismatch δ (C inverts L + δ), XY = O(δ × amplification). At k = 0 the amplification is large: δ = 1e-3 gives a ratio of 0.17 (λ = 1e-2) and 4.3 (λ = 1e-3).
4. **What replaces REQUIREMENT K0 [PROVED form].** For a non-transparent C (Dirichlet or truncated DtN at the D₂ edge R_e), Lemma 117-R gives XY = E_{e→c}X̂·E_{c→e}^{(d)}. Here d = u₁ − u₁^T is the **boundary reflection**: a homogeneous solution in D₂ driven only by the edge mismatch. So Π_c ≤ ‖E_{e→c}X̂[L,χ₁]^ψ‖·‖y ↦ d|_{S₁}‖.
   - For the potential part, the second factor is ~ (ρ_c/R_e)² per multipole order m = 1 (§3).
   - The downstream-wake part is ~ e^{−(R_e−ρ_c)/(2ν)}-small (Oseen outflow layer).
   - Neither is certified: **OPEN, minimal input (R)**.
5. **(a) Certinv2 in the weighted k = 0 norm [PROVED as a statement about certinv2; no new certificate run].**
   - The core k = 0 inverse can be certified in the matching weighted sup norm with certinv2 **unchanged**: use `--wlist` with W_in = ω⁻¹ at the nodes (T ≥ |L*⁻¹|ω⁻¹), and take bound = max_i T_i·ω_out,i.
   - What changes: (i) the unknowns must be nodal values, or a proved coefficient→sup Lebesgue constant Λ must be included; (ii) the output weight is W (velocity) and the input weight is ω; (iii) the transparent edge (Lemma 117-T) makes the edge rows a dense interface block, which is certinv2's m = 1 case or the border path.
   - Because Π_c does not constrain the norm any more (item 2), **the k = 0 core norm can simply be 12's weights**, chosen for Z₁/Z₂ and for exterior matching, not for the loop.

## 1. Lemma 117-T (exact loop cancellation) [PROVED]

**Setting.**
- Cuts, gauges and blocks are as in 112 §1–§4: χ₁ is the core cut (1 on r ≤ ρ_c′, 0 on r ≥ ρ_c), χ₂ is the exterior cut (0 on r ≤ ρ₀, 1 on r ≥ ρ₀′), and χ_w = 1 on r ≥ ρ_b.
- Ring gauges are c₁ = mean_{S₁}ψ₁ and c₂ = mean_{S₂}ψ₂. Pressures are taken as p − mean_S p (112-P).
- Data: y is core data, supported in r ≤ ρ_b.

**Hypotheses.**
- **(T1)** The core operator equals L_w on r ≥ ρ_b. This is automatic: L_w = L_ext + χ_wB_w = L where χ_w = 1.
- **(T2)** u₁ = Cy, p₁ extend to r ≥ R_e (the D₂ edge) so that L_wu₁ + ∇p₁ = 0 there and div u₁ = 0.
- **(T3)** The continuation lies in the uniqueness class of X̂: L_w v + ∇q = 0 with v in that class forces v = 0. For k = 0 this is the decaying Oseen class; for k ≠ 0 it is L² plus decay.

**Claim.** E_{e→c}E_{c→e}y = 0.

*Proof.*
1. **Define the complement cut.** Put 𝒟u₁ := u₁ − 𝒞_{χ₁}u₁ = ∇^⊥((1−χ₁)(ψ₁ − c₁)) and 𝒫 := (1−χ₁)(p₁ − c_p).
   - Both are supported in r ≥ ρ_c′ and are smooth.
   - By (T2) they are defined for all r ≥ ρ_c′.
2. **Express Yy through the complement.** Since χ₁χ̃₁ = χ̃₁ and Lu₁ + ∇p₁ = χ̃₁y:

   E_{c→e}y = L𝒞_{χ₁}u₁ + ∇(χ₁(p₁ − c_p)) − χ̃₁y = −(L𝒟u₁ + ∇𝒫).

   On supp 𝒟u₁ ⊂ {r ≥ ρ_c′} we have L = L_w (T1). Hence Yy = −(L_w𝒟u₁ + ∇𝒫), and it is supported on S₁ because L_wu₁ + ∇p₁ = 0 on r > ρ_b.
3. **Apply X̂.** By (T3), X̂(Yy) = −𝒟u₁ with pressure −𝒫. Both vanish on r < ρ_c′, and in particular on S₂ ∪ [ρ₀, ρ_b].
4. **Evaluate E_{e→c} on this field.** Write u₂ = −𝒟u₁. On r < ρ_c′ its stream function is the constant −(ψ₁ − c₁)·0 + const. After the S₂ gauge, ψ₂ − c₂ ≡ 0 on S₂, and p₂ − c ≡ 0 there as well.
   - The commutator [L,χ₂]^ψu₂ is local on S₂ and depends only on (u₂, ∇u₂, ψ₂ − c₂) there, so it vanishes.
   - p₂∇χ₂ vanishes.
   - The remnant χ₂(1−χ_w)B_wu₂ is supported in r < ρ_b, where u₂ = 0, so it vanishes. ∎

**Corollary 117-T′.** Under (T1)–(T3):
- E² = diag(0, YX) and E³ = 0.
- Hence (I + E)(I − E + E²) = I, and DF·A₃ = I + (Z₁-terms).
- The E-part of the NK bound needs **no smallness at all**. It needs only ‖A₃‖ ≤ ‖A‖(1 + ‖E‖ + ‖YX‖) in the Z₂ budget.

**Remarks.**
- The gauge choice does not matter. Any ring-local linear gauge works, because the field on S₂ is a constant stream function.
- The cut profile does not matter either.
- For the whole-plane proxy of 112, (T2) and (T3) hold trivially (C = X = the same Oseen⁻¹). **So 112 §5–§6 bounded an operator that is identically zero.** The numbers measure the loss of absolute-value kernel majorants: the ψ-term, the pressure and the wake remnant have no sign and cannot cancel.

## 2. Numerical confirmation (`k0n_cancel.py`) [IND]

**Method.**
- Periodic box [−40, 40]². Constant-coefficient L = λ − νΔ + ∂₁ with the Leray pressure, inverted exactly by FFT (C = X).
- 112 radii scaled down: R₁ = 2, R₂ = 24, equal layout.
- C^∞ log-cuts. The cuts are written as ∇^⊥ of compact functions (periodic-safe), with ring-mean gauges.
- Data y: a Gaussian bump with net force ≠ 0, in r < ρ_b.

| run | N = 512: ‖XYy‖/‖y‖ | N = 1024 | ‖Yy‖/‖y‖ |
|---|---|---|---|
| k = 0, λ = 1e-2 | 1.9e-6 | **7.1e-9** | 1.5 |
| k = 0, λ = 1e-3 | 1.6e-5 | **6.2e-8** | 11 |
| k = 1 | 2.9e-7 | **1.1e-9** | 0.24 |
| k = 4 | 3.9e-8 | **1.2e-10** | 0.07 |

- The value converges to 0 at spectral rate. With 112's C¹ smoothstep it stalls at 1e-3–1e-5 (Gibbs), which is a discretisation effect, not the identity.
- **Mismatch (C inverts L + δ):** XY/‖y‖ is 0.17 / 0.94 (λ = 1e-2, δ = 1e-3 / 1e-2), 4.3 / 9.6 (λ = 1e-3), 0.025 / 0.21 (k = 1) and 1.5e-5 / 1.1e-4 (k = 4).
- **Warning:** at k = 0 the loop amplifies any C/X mismatch on the overlap by roughly the wake length (~1/λ here; ~ the D₂ size at λ = 0). So transparency must be near-exact at k = 0, while it is forgiving at k ≥ 4.

## 3. Lemma 117-R (non-transparent core: the reflection form) [PROVED form; bound OPEN]

**Setting.** Let C be the actual core solver (Dirichlet, or a truncated DtN, at r = R_e > ρ_c) and let C^T be a transparent one. Put d := Cy − C^Ty.

**Claim.** d solves the homogeneous core problem L d + ∇π = 0 in D₂, with the wall BC, and with edge data equal to minus the trace of the transparent solution (Dirichlet case: d = −u₁^T at R_e). By linearity of E_{c→e} in (u₁, p₁) and Lemma 117-T,

  **XYy = E_{e→c}X̂([L,χ₁]^ψd + π∇χ₁)**, hence Π_c ≤ b_{S₁}·ρ_R, with ρ_R := ‖y ↦ (d, ∇d, ψ_d, π)|_{S₁}‖.

Here b_{S₁} is 112's S₁ → S₂ transmission, in whatever norm is used.

**Heuristic sizes (IND, not certified).**
- **Potential modes.** For a harmonic m-mode outside, c_m r^{−m}, the Dirichlet reflection inside is c_m R_e^{−2m}r^m. Relative to the outgoing field at ρ_c this is (ρ_c/R_e)^{2m}, so m = 1 dominates.
- **Oseen wake.** Boundary data on the downstream edge reaches the interior only through the outflow layer, ~e^{−(R_e−ρ_c)/(2ν)}. The upstream edge carries only the potential part.
- **Rough estimate.** With 112's L² majorant b_{S₁} ≈ 1.5e3 (k = 0), Π_c ≲ 1.5e3·(ρ_c/R_e)², so R_e ≳ 40ρ_c. This is **not** proved: b_{S₁} is itself a lossy majorant, and ρ_R at k = 0 must include the outgoing-wake amplitude at R_e.
- **Better route (REQUIREMENT R).** Certify the reflection directly as a small certinv2 solve: the homogeneous core problem with the edge trace of the explicit Oseen field as right-hand side (certinv2 `--rhs` gives an enclosure). Alternatively, make C transparent with a boundary-integral (Oseen single/double layer, kernels as in `k0n_loop.kmaj`) edge condition, so ρ_R = 0 up to quadrature radius.

**The far wake (110) is unaffected and still OPEN.**
- Transparency for L_w with χ_w ≡ 1 out to ∞ means C's edge condition must be the exact L_w DtN. That operator has non-constant coefficients.
- If instead χ_w is switched off beyond R_T ≥ R_e (so the edge DtN is the explicit Oseen-e₁ one), the exterior diagonal acquires (1−χ_w)B_wX̂ on r > R_T. That is 110's K, with a majorant ρ ≈ 1.6 at 10⁴.
- Either way, the k = 0 closure now reduces to 110's far-wake item, **not** to the ring loop.

## 4. The weighted-sup loop computation (`k0n_loop.py`) [IND]

**Route.** Data y on 1 ≤ r ≤ ρ_b with |y| ≤ 1/ω. The steps are:
1. |E|, |∇E|, |∇Φ| direct sums (exact k = 0 kernel of 110 §1) give u₁, ∇u₁, p₁ on S₁.
2. ψ₁ comes from a path majorant (arc at r_in, then radial; this is a linear gauge ψ(x*)).
3. Lemma 112-C/P coefficients give f₁.
4. The same steps take f₁ to u₂ on [ρ₀, ρ_b], then to the S₂ commutator plus the wake remnant (|∇Ū||u| + |Ū−e₁||∇u|).
5. Π_c ≤ sup ω·m₂.

Wake plug-ins are 112's (C_D 1.36, lift 0.2).

| weight (β, γ) | (20, 10³) Π_c | (20, 10⁴) Π_c | dominant piece |
|---|---|---|---|
| (0, 0) = 12 FORCE, matches exterior | 1.7e4 | 4.1e3 | remnant, ψ |
| (0, ½) | 4.4e3 | **7.5e2** | remnant |
| (−½, 0) | 2.4e4 | 2.7e3 | ψ, remnant |
| (½..3, 0), (1..2, ½) | 3.7e4 – 1.8e8 | 1.0e4 – 1.1e9 | remnant (grows with β) |

**Mechanism.**
- (i) The W² data norm admits a net force ∫ω⁻¹ ≈ 9√ρ_b per unit norm.
- (ii) The ring-global ψ and pressure terms of the S₁ commutator amplify its L¹ size about 25× (f₁ L¹ ≈ 3.7e3 against a force ≈ 130).
- (iii) The returned field near the core is almost uniform, and it is charged at the S₂ upstream weight ω ~ 2r².
- (iv) Sup-over-θ Ū plug-ins inflate the remnant.

None of this is present in the true operator (Lemma 117-T). Raising β trades (i) against (iii) and loses.

## 5. Status table

| item | status | evidence |
|---|---|---|
| Weighted k = 0 core norm with majorant loop < 1 (task (b) as posed) | **FAILS (IND)**: best 749 over 9 weights incl. 12's FORCE weight | §4, k0n_loop_*.log |
| Exact cancellation XY ≡ 0 under transparency (T1–T3), all k; E³ = 0; A₃ exact modulo Z₁ | **CLOSED (PROVED)** | Lemma 117-T, Cor. 117-T′ |
| Spectral check of 117-T (k = 0, 1, 4) | **CONFIRMED (IND)**: 1e-8–1e-10 at N = 1024, spectral convergence | §2, k0n_cancel_N*.log |
| 112 §5–§6 Π_c values (k = 0: 1e4; k ≥ 1: 0.08–0.15; "R₂ ≥ 10⁴") | **RETRACTED as artefacts**: they bound an identically-zero operator (proxy is transparent) | §1 remark |
| 112 REQUIREMENT K0 (weighted core norm for the loop) | **SUPERSEDED** by REQUIREMENT R | §3 |
| Non-transparent C: reflection form of XY | **CLOSED (form PROVED)**; ρ_R bound **OPEN** (heuristic (ρ_c/R_e)², outflow e^{−Δ/2ν}) | Lemma 117-R |
| (a) certinv2 in the weighted k = 0 norm | **CLOSED (statement)**: `--wlist` with ω⁻¹, bound max T·ω_out. Needs nodal dofs or a Lebesgue constant; transparent edge = dense interface. No run made | §0.5 |
| k = 0 closure overall | **REDUCED** to (R) + 110 far wake (unchanged, OPEN) | §3 |

## 6. Self-referee

- **S1 (is 117-T too good?).** It is the standard fact that an overlapping multiplicative Schwarz step with exact subdomain solvers is exact when the outer solve reproduces the inner field. The only inputs are linear algebra, supports and uniqueness (T3).
  - The one subtle point is ψ single-valuedness. It needs zero flux of u₁ across circles, which holds: div u₁ = 0 with no-slip or no-flux at the wall. For k ≠ 0 the wall no-slip gives the same.
  - Pressure constants are removed by the ring-mean gauge.
  - I checked the identity numerically, but only in a constant-coefficient periodic setting.
- **S2 ((T3) at k = 0).** The Oseen whole-plane class needs decay of 𝒟u₁. A transparent extension has Oseen decay (wake ~ x^{−1/2}, potential ~ r^{−1}). Uniqueness for decaying Oseen solutions is classical (Finn/Smith, Galdi), but it is NOT re-proved here for L_w (variable-coefficient wake). A zero-mode obstruction at k = 0 (constant fields) is excluded by decay.
- **S3 (Z₁ and the E ≠ exact issue).** 117-T is about the continuum C and X̂. Discretisation defects of C and X̂ sit in Z₁ as before, and the mismatch warning of §2 applies to them: a Z₁ defect on the overlap re-enters through the loop with the k = 0 amplification. It must be booked as a Z₁ × ‖YX‖-type term, not assumed small.
- **S4 (the majorant scan).** It uses quick grids: 30×300 data nodes, 6×400 S₁ nodes, and 16×240 targets. The wake is resolved only marginally at R₂ = 10⁴, and the path-gauge for ψ loses up to a factor π against the best constant. None of this can close a gap of ×10³.
- **S5 (not done).** No certinv2 run in the weighted norm, and no reflection certificate. The heuristic (ρ_c/R_e)² is a one-mode argument.
- **S6 (consequence for 112's other items).** Lemma 112-W/C/Ψ/P are unaffected. The plain Perron ‖X‖‖Y‖ is also irrelevant now, since E³ = 0.
- **S7 (reproduce).**
  - `python3 k0n_cancel.py 1024` (≈ 1 min under load) and `512`.
  - `python3 k0n_loop.py --quick 20,1000` and `20,10000`. Each takes 100–160 s, and the json is overwritten per run (the 10³ one was renamed).
