# 37 — Spatial tail lemma (Lemma ST): a localised frozen-drift parametrix on the complement of the computed basis

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 (42)). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. **f_S: cite f_S ≤ 1.517** (42, C-R; float 1.5152). The printed '1.52' in §2 is a rounded float, NOT ≤ 1.5166 as a bound.
> 2. The energy route (§6) needs a div-free (Leray) tail space, a mixed L²/sup gluing with the W ≤ 142 factor in κ, and a norm change — all OPEN. Local sups are ASSUMED.
> 3. Rigorous constants (42): the like-for-like osc threshold moves 117 → ~152; the binding target q ≲ 0.05–0.08 needs Λ ~ 10³ near body (INDICATIVE).

2026-09-27. This file answers 33 §2 S4, where the "new file 34" is renamed 37. It is x̄-free. No other proof file was edited.

**New scripts** (float; each run takes ≤ 60 s):
- `scripts/spatial_tail_kern.py`: 2-D scaled kernel constants f₀, f₁, f₂, f_S (§2). About 20 s per mode.
- `scripts/spatial_tail_band.py`: mode counts that resolve the low-pass band (§3). About 10 s.
- `scripts/spatial_tail_req.py`: the required local Λ and the implied mode counts, for both routes (§4, §6). Under 1 s.
- `scripts/spatial_tail_1d.py`: a 1-D periodic test of the core + tail gluing (§5). About 57 s.

**Parameters:** ν = 2/65 and Ω = 0.437. The labels are PROVED, COMPUTED-RIGOROUS, INDICATIVE and OPEN, as in 15 and 19.

## 0. Verdict

| item | result | label |
|---|---|---|
| Lemma ST (sup-W row): a frozen-drift high-pass parametrix T_Λ with the exact identity **I = S_Λ + T_Λ L − R**, and ‖R‖ ≤ q(k, Λ) explicit (§1) | This is GP moved to spatial frequency. It holds for every k, including k = 0 and k = 1: ν\|ξ\|² ≥ νΛ² on supp φ replaces the damping iΩk. At Λ = 0 it reduces to GP | identity and bound PROVED (sup-W row); kernel constants INDICATIVE |
| Gluing to the certified core: A = C + T_Λ(I − LC) gives **I − AL = (S_Λ − R)(I − CL)** (§5) | Z₀ ≤ ε_band + κ_S + q·(‖I − Π₂‖ + κ). Here ε_band is super-exponentially small once the basis resolves 2.2–2.4 Λ (§3). κ_S and κ are finite computable quantities. No existence argument is needed, because A is explicit | PROVED (algebra); ε_band PROVED as a method, with its growth constant INDICATIVE; κ, κ_S OPEN (they need x̄). In the 1-D model κ_S < 5e-4 and κ ≈ 0.15–0.28 (INDICATIVE) |
| Threshold (sup route) | **q = G·f₂(p)/(νΛ²) + C_osc·f₁/(νΛ)**, with f₁ ≤ 2.25 for all Péclet numbers p and damping ratios s, and f₂ ≈ 5.1 + 0.95p | formula PROVED; constants INDICATIVE |
| **Consequence for 33 (b′)** | 33's threshold Ξ² ≳ \|∇Ū\|/(νq) **omits the oscillating-harmonic term**. In a sup / ℓ¹_ρ-Wiener X that term dominates: **Λ ≳ 2.25·C_osc(x)/(ν q_o) ≈ 290·C_osc(x)**, i.e. Λ ≈ 30–120 in the wake at the assumed local sups. That implies about 10–25× more modes **per direction** than 33's 130–240 radial and 150–400 angular (§4) | INDICATIVE (the local sups are assumed) |
| Energy route (space–time L², velocity form) | Transport is skew in space–time L², so **only ∇U enters: Λ_P² ≥ G_tot/(νq)**. Λ_P is the L²-Poincaré (Jackson) constant of the tail space. This gives N ≈ 6–32 per element and M ≈ 40–280 (one-sided), which is **consistent with 33's resolution** (§6) | coercivity PROVED (standard, model setting); localisation and the bridge to 15's norms OPEN |
| **Bottom line** | With 15's sup+Hölder X, the spatial tail closes only at about 10²–10³× 33's unknown count. At 33's resolution the tail needs a Hilbert (energy) tail component in X, which is a norm change | — |

---

## 1. Lemma ST (localised spatial GP) [PROVED for the sup-W row]

**Setting.** This is 19 §3 with ω ∈ X on ℝ² (or on B_{R₁+δ}, with the collar of 19 §2), per harmonic k. The operator is

  (Lω)_k = iΩkω_k − νΔω_k + ∇·(Ūω_k) + Σ_{j≠0}∇·(U_jω_{k−j})   (div U = 0).

The wall and collar commutators are as in 19 §3.3: they go to Z₀ via G3 and c_Γ, and are not repeated here.

**Low-pass and high-pass.** ψ(η) = exp(−|η|⁴) is entire and radial, with ψ(0) = 1. Put φ := 1 − ψ = O(|η|⁴) at 0. Define S_Λ := ψ(D/Λ) and H_Λ := φ(D/Λ) = I − S_Λ.

**Frozen parametrix.** Freeze at the output point x, with V = Ū(x) and σ = Ωk:

  (T_Λg)(x) := ∫ K_x(x−y) g(y) dy,  K̂_x(ξ) = φ(ξ/Λ) / (ν|ξ|² + iσ + iŪ(x)·ξ).

The symbol is smooth on ℝ². Its denominator has real part ν|ξ|² > 0 for ξ ≠ 0, and the numerator is φ = O(|ξ|⁴/Λ⁴). So K_x ∈ L¹ with all moments, **for every k ≥ 0, and for σ = 0 as well**.

**Identity.** At fixed x, K_x * (iσ − νΔ + V·∇)ω = H_Λω, because it is a constant-coefficient multiplier. Write L = L_x + ∇·((Ū − Ū(x))·) + Σ_j∇·(U_j·). Integrating by parts once gives

  **(T_ΛLω)(x) = (H_Λω)(x) + (Rω)(x)**,
  (Rω)_k(x) = −∫∇K_x(x−y)·[(Ū(y)−Ū(x))ω_k(y) + Σ_{j≠0}U_j(y)ω_{k−j}(y)] dy.

Equivalently, **I = S_Λ + T_ΛL − R**.

**Bound in the d½-type sup-W slot.** Use W(x) ≤ W(x−y)W(y) (19 §1) and w(z) = 1 + 1.5|z|. Set G := sup|∇Ū| and C_osc := Σ_{j≠0}ρ^{|j|}sup|U_j|, both local sups (see the remark below). Then

  **q(k, Λ) = G·F₂^w/(νΛ²) + C_osc·F₁^w/(νΛ)**,

with F₁^w = f₁ + 1.5f₂/Λ and F₂^w = f₂ + 1.5f₃/Λ. The f_i are the scaled moments ∫|∇K̃|·|z|^{i−1} of K̃ = F⁻¹[φ(η)/(|η|² + is + ipη₁)], evaluated at p = |Ū(x)|/(νΛ) and s = Ωk/(νΛ²).

In the harmonic Wiener sum, the weight factor ρ^{|k|} ≤ ρ^{|j|}ρ^{|k−j|} handles the cross-harmonic term exactly as in 19 §3 Step 2. So ‖Rω‖ ≤ sup_{x,k} q · ‖ω‖ in the per-harmonic sup-W norm. The weights |k|^{1/2} of d½ are handled as in 19, via the (1 + √(|j|/K)) factor inside C_osc.

**Data bounds (T_Λ : Y → X, sup-W slot).**

| data slot | bound |
|---|---|
| pointwise f | f₀/(νΛ²) |
| flux G | f₁/(νΛ) |
| Ω-class ik·curl m | f₁/(νΛ)·(\|k\| sup W\|m\|) |

This matches the |k| weight of Y1.

**Localisation.** Freezing is pointwise, so G, C_osc and |Ū| may be taken over B(x, ρ_loc), and the part |z| > ρ_loc is charged with 2C₀ + 2C_osc (19 §6(c)). Because the kernel is Schwartz, a variable Λ(x) is legitimate: the lemma only needs, at each x, the symbol frozen at x. **The threshold is therefore in local physical wavenumber**, which is the point of 33 (b′).

**Reduction to GP.** As Λ → 0 at fixed k ≥ 1, φ → 1 and the lemma is 19's GP. In between, the damping is effectively ν|ξ|² + iΩk. Heuristically (INDICATIVE, from the s-dependence of f₁), Λ_k² ≈ (Λ₀² − Ωk/ν)₊, with Ω/ν = 14.2.

**Scope: what is NOT proved here.** Only the per-harmonic sup-W row (d½- and e₀-type sup) is covered. The following are **OPEN**, and have the same structure with one more moment:
- the b row (sup W²|∇ω|);
- the e row (C^α_W of u, via ψ, which gains 1/Λ);
- all Hölder parts.

∇_x T_Λ also produces the term ∇Ū(x)·∂_V K_x.

## 2. Kernel constants [INDICATIVE, `spatial_tail_kern.py table 1.0 2`]
The grid is 2048² with box 64 + 4p. Box and resolution changes move f₂ by up to 6%; f₀, f₁ and f_S move by under 1%.

| p \ s | f₀ (s=0) | f₁ (s=0) | f₂ (s=0) | f₁ (s=4) | f₂ (s=4) |
|---|---|---|---|---|---|
| 0 | 1.27 | 2.16 | 4.47 | 1.39 | 2.47 |
| 2 | 1.30 | 2.03 | 5.97 | 1.56 | 3.45 |
| 4 | 1.24 | 1.89 | 7.84 | 1.86 | 6.83 |
| 8 | 1.18 | 1.76 | 11.7 | 1.82 | 12.5 |
| 16 | 1.12 | 1.71 | 19.3 | 1.74 | 19.9 |

The constant for S is ‖F⁻¹ψ‖₁ = 1.52. **[RC-28: cite f_S ≤ 1.517 (42, C-R)]**

What the table shows:
- **f₁ ≤ 2.25 uniformly** in the drift. Freezing makes the drift harmless for the flux moment.
- f₂ grows like 0.95p, because the kernel elongates along Ū over the length |Ū|/(νΛ²).

**Choice of ψ.** A family scan gives B·f₁ ≈ 10.9, 5.3 and 4.7 for exp(−(|η|²/c)ⁿ) with n = 1, 2, 3, and the product does not depend on c; here B is the resolved band. n = 2 is adopted. C^∞ bumps with compact support were rejected: their kernels have stretched-exponential tails, and f₂ did not converge in the box.

## 3. The projector and band resolution [method PROVED; growth constant INDICATIVE]

**Analytic continuation.**
- Put g = S_Λω. Its Fourier side is ψ(ξ/Λ)ω̂.
- Along any complex line, |g(x+iy)| ≤ ‖ω‖_∞·G_ψ(Λ|y|), with log G_ψ(t) ≈ 0.47t^{4/3}. This is the 1-D restriction argument.
- **Radial, per element of half-length a:** on the Bernstein ellipse, |c_n| ≤ 2G_ψ(Λa(ρ−ρ⁻¹)/2)ρ^{−n}.
- **Angular, at radius r:** complex θ gives |Im x| = r sinh β, so |ĝ_m| ≤ G_ψ(Λr sinh β)e^{−mβ}. This is the Kapteyn exponent.
- Both bounds are coefficient-tail bounds. They involve no Lebesgue constant.
- The loose part: the L¹ majorant G_ψ uses c_Sob = 1.

**Modes needed** (`spatial_tail_band.py`) at tol = 1e-12 (1e-8):

| X = Λa or Λr | 10 | 20 | 50 | 100 | 300 |
|---|---|---|---|---|---|
| N/X or M/X | 3.70 (3.10) | 3.05 (2.55) | 2.58 (2.28) | 2.44 (2.20) | 2.38 (2.18) |

Two rules of thumb follow:
- **radial: about 1.2Λ modes per unit length**;
- **angular (uniform θ): about 2.4Λr modes on each side**.

**Two projectors, used in different terms.** The identity (I − CL) = (I − CL)(I − P) holds for **any** P whose range lies in the core span J, because CLJ = J when C = J(QLJ)⁻¹Q is the exact Galerkin inverse. P need not be a projection.
- **Π₁**, the L²(r dr dθ)-orthogonal projection onto the tensor space, is self-adjoint. So S_Λ(I−Π₁)ω(x) = ⟨ω, (I−Π₁)s_x⟩, with s = F⁻¹ψ real and even. This gives |·| ≤ ‖ω‖_∞|D|^{1/2}·(the coefficient-tail bound above). **ε_band ≤ 1e-10** at the counts in the table, with |D|^{1/2} ≈ 177 included.
- **Π₂** is used in the q-term, where only ‖I − Π₂‖_∞ matters. Options:
  - element-wise Chebyshev truncation ⊗ angular Fourier truncation: ‖I − Π₂‖ ≤ 1 + L_N·L_M, with L_n ≈ (4/π²)ln n + 1. That gives about 1 + 2.9·3.4 ≈ 11 at N = 150, M = 351;
  - de la Vallée-Poussin ⊗ de la Vallée-Poussin: ≤ 1 + 9 = 10.

  **Either way, q must be ≲ 0.05–0.08.** This is a real cost of the sup norm.
- OPEN (technical): with broken element unknowns plus interface rows (33 S1), Π₂'s output must lie in J, and L must act on broken functions consistently with QLJ.

## 4. Required Λ and implied modes, sup route [INDICATIVE; local sups ASSUMED, not x̄]
`spatial_tail_req.py` uses q_mean = 0.15 and q_osc = 0.25 at k = 0. That budget is optimistic given the factor of about 11 from §3.

| region | G | \|Ū\| | C_osc | Λ (osc, mean) | radial modes over the range | angular modes |
|---|---|---|---|---|---|---|
| wall layer, r 1–1.5 | 5 | 0.5 | 0.10 | 76 (29, 76) | 45 | 555 (uniform θ) |
| near body/wake, 1.5–4 | 1 | 1.4 | 0.40 | 117 (117, 37) | 351 | 2284 |
| street sector, 4–30 | 0.2 | 1 | 0.30 | 88 (88, 17) | 2738 | 613 (sector only) |
| far-wake sector, 30–100 | 0.02 | 1 | 0.10 | 29 (29, 6.5) | 2457 | 454 (sector) |
| outside wake, 4–100 | 0.005 | 1 | 0.02 | 5.8 | 674 | 2855 (uniform θ at r = 100) |

**Compared with 33:**
- Radial: about 6000 modes along a wake ray, against N_tot ≈ 250.
- Angular: 2000–3000, against 351.
- That is 10–25× per direction, even with a perfect wake-clustering map.
- Even the region **outside** the wake needs M ≈ 2.4·Λ·r, i.e. about 1400 per side at r = 100 with Λ = 5.8. The minimum of 5.8 comes from C_osc = 0.02.

**Time harmonics** (heuristic): Λ_k = 0 for k ≥ Λ₀²ν/Ω, which is 177 at Λ₀ = 50. So the heavy spatial resolution is needed for essentially **all** harmonics below K_GP. This matches 19 (K_GP ∝ C_osc²/(νΩ)): it is the same Péclet, read in ξ instead of in k.

**The mechanism.** The oscillating velocity U_j couples harmonics, so it cannot be frozen into the symbol. Freezing it exactly in time is the Bessel-spreading problem of 19 §6(b), which is worse by about 10². In any ℓ¹_ρ-harmonic sup framework, its only control is ν|ξ|² + iΩk. **33's estimate "Ξ ≈ 13, m ≲ 150" is therefore wrong for this X.** It counted only |∇Ū|.

## 5. Gluing to the certified core [algebra PROVED; κ OPEN; 1-D INDICATIVE]
Take A := C + T_Λ(I − LC), which is block Gauss–Seidel (coarse, then tail). Then

  I − AL = (I − T_ΛL)(I − CL) = (S_Λ − R)(I − CL),

  **Z₀ ≤ ‖S(I−Π₁)‖ + ‖S C L(I−Π₁)‖ + q(‖I−Π₂‖ + ‖CL(I−Π₂)‖) =: ε_band + κ_S + q(1 + L_Π + κ).**

- **ε_band:** §3, super-exponentially small.
- **κ = ‖C Q L(I−P)‖** is the core's response to tail content.
  - It is finite-rank, since Q has a finite range. Its entries are ⟨ω, (I−P)L*t_i⟩, so κ ≤ sup_x Σ_i |(C)_{x,i}|·‖(I−P)L*t_i‖_{L¹}.
  - That is a finite computation once x̄ is known. It is COMPUTABLE but was not computed.
  - It must be O(1). A heuristic, valid only when the response stays at the top modes, is κ ~ G a²/(νN) per element.
- **κ_S = ‖SCL(I−Π₁)‖** must be ≪ 1. It is small when the core's response to top-mode data stays above band 2.4Λ, which requires resolution ≥ (1+δ)·2.4Λ.
- **1-D test** (`spatial_tail_1d.py`: circle of length 2πR, U = 1 + ΔU cos(x/R), sup-norm Z₀, Λ = M/(2.95R)):

  | R | ΔU | σ | M/R | Z₀ naive (33 b) | Z₀ frozen, no high-pass | **Z₀ ST** | κ | κ_S |
  |---|---|---|---|---|---|---|---|---|
  | 5 | 0.3 | 0.437 | 8–32 | 0.95–0.71 | 0.26–0.16 | **0.049–0.043** | 0.23–0.15 | < 5e-4 |
  | 5 | 0.3 | 0.044 | 8–32 | 0.94–0.71 | 0.25–0.16 | **0.049–0.043** | 0.23–0.15 | < 5e-4 |
  | 1 | 0.3 | 0.437 | 16–64 | 0.67–0.35 | 0.21–0.09 | **0.049–0.010** | 0.22–0.09 | < 5e-4 |
  | 20 | 1.0 | 0.044 | 2–6 | 8.8–4.9 | 11–3.8 | 2.4–0.82 | 6.6–2.4 | ≤ 1.0 |
  | 100 | 1.0 | 0.437 | 1.75–3.5 | 14–6.4 | 12–7.2 | 5.6–4.0 | 13–4.6 | ≤ 0.13 |

  The gluing works, and beats both alternatives, when the frozen q is small. With O(1) coefficient variation and Λ below the §1 threshold it fails, as the formula predicts: at R = 100, the §1 requirement is Λ ≥ 2.7, against 1.19 used. The model has no C_osc term and uses 1-D kernels, so it tests **the architecture, not the 2-D constants**.

## 6. Energy route (why 33's counts are reachable only in a Hilbert tail norm)

**Coercivity** [PROVED, standard; model setting]. Use the velocity form with div u = 0, u = 0 on the wall (or periodic), and real u(x,t). Then ∫∫(U·∇u)·u = 0. Π is L²-orthogonal and commutes with conjugation, so for u_t = (I−Π)u:

  Re Σ_k⟨(I−Π)(Lu_t)_k, u_{t,k}⟩ = ν‖∇u_t‖² + ⟨(u_t·∇)U, u_t⟩ ≥ (νΛ_P² − G_tot)‖u_t‖²,

where:
- G_tot = sup_{x,t}|sym∇U(x,t)| (≤ Σ_j sup|∇U_j|);
- Λ_P is the tail Poincaré constant. It is min(√(N(N+1))/a, (M+1)/r_max) per block, with the r-weight ratio √(r_b/r_a) on each element (sharp Legendre Jackson). Radial and angular tails are orthogonal, so ‖∇u_t‖² ≥ min(Λ_r², Λ_θ²)‖u_t‖².

**Both iΩk and all of U·∇ drop out.** So ‖L_tt⁻¹‖_{L²} ≤ 1/(νΛ_P²(1−q)) with **q = G_tot/(νΛ_P²)**. The projection has norm 1, so there is no L_Π loss.

**Required resolution** [INDICATIVE, q = 0.3, G_tot ASSUMED; `spatial_tail_req.py`]:

| region | G_tot | Λ_P | N per element | M at r_max (one side) |
|---|---|---|---|---|
| wall layer | 5.5 | 24 | 6 (a = 0.25) | 37 |
| near body | 2.5 | 17 | 12 (a = 0.75) | 66 |
| street | 0.6 | 8.1 | 32 (a = 4) | 242 |
| far wake | 0.07 | 2.8 | 11 | 275 |
| outside | 0.01 | 1.0 | 4 | 104 |

This is 33's resolution: Np ≈ 550 total against 351, and p_e ≈ 17–32. **But only if Λ_P is local.** A global energy estimate is set by the wall value, 24, which needs M ≈ 2400 at r = 100. Localising with χ² weights costs |U||∇χ|/χ ≤ qνΛ², i.e. a cut-off scale ≥ |U|/(qνΛ²). That is about 50 at Λ = 1.5 and about 3 at Λ = 6, which is acceptable. The near-orthogonality [Π, χ] is OPEN.

**OPEN (the price of this route):**
1. X gains a tail component in ℓ²_k H² (space–time Hilbert). It needs H² ⊂ C^α bridging constants and the weights W: on D, W ≤ κ_R = 142, and that factor enters only the cross terms κ.
2. Lip(DF) must be redone for that component; H² is an algebra in 2-D.
3. The ψ–ω formulation has no wall BC for ω. So the tail must be posed in velocity (or stream-function H² with ψ = ∂_nψ = 0), which is compatible with 15's affine ψ-row.
4. The exterior/Oseen part (07/12) stays sup-type. The tail is needed only on D.

## 7. Self-referee (adversarial)
- **R1. Does the identity really hold with σ = 0?** Yes. φ = O(|ξ|⁴) cancels the |ξ|⁻² singularity, and the symbol has no other zeros because Re = ν|ξ|². ✓ For k = 0 on ℝ² the low part S_Λω is **not** small by itself. It is killed only by the core (ε_band), which is the design. ✓
- **R2. The 1-D Z₀ looks too good (0.05).** Only the architecture transfers: the 1-D kernels are milder and there is no C_osc. The 2-D sup-route numbers in §4 remain large. The favourable 1-D numbers are not used as evidence for 2-D.
- **R3. Is f₁ ≤ 2.25 a proof?** No. It is a float grid with 1% box sensitivity and p ≤ 16. For p → ∞ it looks bounded (1.71 at p = 16) but that is unproved. An arb enclosure as in 19 §4.4 is needed, over the (p, s) box.
- **R4. f₂ grows with p.** It is kept via the fit 5.1 + 0.95p, which is valid for p ≤ 16. Beyond that it is unverified. The p-part only matters in the mean term, where it is not binding.
- **R5. Are the local sups (G, C_osc) invented?** Yes, they are ASSUMED round values. §4 and §6 are **conditional** on them, and the verdict is robust only to about a factor of 2. Even C_osc = 0.02 outside the wake gives Λ = 5.8 and needs about 1400 modes per side at r = 100. So the sup-route verdict holds unless C_osc < about 0.005 across the outer region **and** the wake C_osc < about 0.03. That is not plausible at Re = 65, where the street persists. Needs x̄ fields (List II #8 as fields).
- **R6. Is the Π₂ factor about 11 double-counted?** No. It multiplies q in the (I−CL) factor. It could be avoided only if R were measured in a norm where Π is contractive, which is the L² route.
- **R7. The GP "C_osc" is weighted (C_osc^W); here C_osc is local and unweighted.** The two are consistent: on B(x, ρ_loc) the weight enters only through w(z).
- **R8. Not covered:** the b, e and Hölder rows (§1, OPEN); the wall and collar (19, G3); the broken-element consistency (§3); and κ, κ_S, which need x̄.

## 8. Ledger lines proposed (for 02; not edited here)
| leaf | status |
|---|---|
| SPATIAL TAIL (33 S4, "file 34") | Lemma ST PROVED (sup-W row): I = S + TL − R, q = G f₂/(νΛ²) + C_osc f₁/(νΛ). Gluing A = C + T(I−LC) PROVED, with Z₀ ≤ ε_band + κ_S + q(1 + L_Π + κ). ε_band method PROVED. b, e and Hölder rows OPEN. κ, κ_S computable, OPEN |
| R0 resolution | **Sup-route verdict: 33's counts are insufficient by 10–25× per direction** (C_osc-Péclet, INDICATIVE). 33 (b′)'s threshold is corrected |
| NEW DECISION | The energy/Hilbert tail (§6) is the only route found to 33's resolution. It changes X (ℓ²_k H² tail component) and needs Lip, the bridge and localisation (OPEN). Decide before S1 |
| POD | arb enclosure of f₀, f₁, f₂ on the (p, s) box, as in `tail_gp2_arb.py`. Needs x̄ local-sup fields for §4 and §6 |
