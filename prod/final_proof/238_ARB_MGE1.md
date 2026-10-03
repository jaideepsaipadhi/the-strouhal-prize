# 238 — arb certification of N₀, N_g, N₁, N_U for azimuthal modes m ≥ 1 (frozen Stokes ring)

> **2026-10-01 — v67: production BC is DTN (309); 0F statements superseded.**

Inputs: 216 (Lemma M, frozen216), 225 (Lemma 225 a = ½ pairing, Lemma M tail, midk225 sweep, Referee 225), 226 (Lemma 226, arb226, Referee 226),
233 (model D, bound233). ν = 2/65, Ω_lo = 0.4355, x = ln r, core (1, 100) with S = [37, 50], ext walled (1, 1000) with S = [20, 24],
cut χ = 1 − s(τ), τ = (x − σ₀)/L, L = ln(r₂/r₁), with s = smoothstep (CUT = 3; this is the pipeline cut) or smootherstep (CUT = 5).
Weights: **D** = gs_D.json (233, 8 zones) + us_3zone.json, r > 100: g 0.089, U 1.43 (stand-in). **pol** = gs_sup_pol_k16.json + usup209_pol_k16_1_100.json, r > 100: FARG 8.2634, FARU 1.3895 (stand-ins as 211/226).
U(r) ≤ min(U_cell, ∫₁^r g) as in 211/226. m ≥ 1 has no flux direction, so the gauge (0F/0Z) does not matter.

New scripts:
- `scripts/arb238.py`: rigorous per-m bounds for m = 1..MMAX plus a monotone tail for m > MMAX, at given k.
- `scripts/bound238.py`: bound233 with `CERT=1`, which replaces the m ≥ 1 part with the arb238 values.
- `scripts/pod238.sh`: the 838-point grid.

Data: scratchpad/d238/{core,ext}_{D,pol}.txt (17 k each), *_120.txt (per-m), *_cut5.txt, core_hik.txt, chkbes.py (independent check).

Runtime:
- `LAY=core|ext WS=D|pol python3 arb238.py k…`: main parts 55–66 s once, then 4–10 s per k.
- Bessel precision is escalated automatically (512 bits at k = 200, 300, 480, 960).

## 0. Verdict
| item | status |
|---|---|
| Lemma 238: exact split of the m ≥ 1 adjoint into a k-free inviscid part, a wall-slip part and a viscous remainder (§1) | **PROVED** (analytic) |
| Bounds for each part: Riccati certificates, closed-form harmonic tails, exact Bessel wall solutions, energy lifting, monotone m-tail (§2) | **PROVED**, evaluated in arb. The wall part was checked against independent quadrature (scipy ive/kve): 7 digits agree |
| sup_{m≥1} of N₀, N_g, N₁, N_U, for core/ext and weights D/pol, at 17 grid k (120–160 step 5, 200, 240, 300, 480, 960, 1920, 3840, 7680). Spot checks at 30720 and 4.97·10⁵ (core D) | **CLOSED (rigorous) at those k** for the **regular part** of the output; see item 1 of the findings below. All m ≥ 1 are covered, with no FD input. The argmax is m = 1 everywhere |
| m ≥ 1 below m = 0 at K = 120 (§3) | Yes, in all four layout/weight cases. Margins for N_U: core ×1.58 (D) / ×1.69 (pol); **ext ×1.05 (D) / ×1.02 (pol) against FD m = 0**; against arb m = 0 (226, pol): ×2.08. Margins for N_g: ×1.7–6.2 |
| x·y table (bound238, §4) | **Unchanged at K = 120**: 2.366 (D, FD), 3.116 (D, arb-scaled), 1.018 (B), 1.439 (B, arb). **Slightly lower for K ≥ 155**, because the Lemma M tail values are no longer needed. The thresholds are unchanged: D reaches 2.0 at K ≥ 125 (FD) and K ≥ 134 (arb-scaled) |
| k-continuum between grid points; sup over k > 7680 | **IND / POD** (pod238.sh). The main and viscous parts are k-monotone (proved). Only the wall part is sampled |

**Findings (new, affect earlier docs):**
1. **The C¹ smoothstep cut makes every frozen-ring remainder constant +∞ in the continuum, for every m, including m = 0.**
   - Δχ jumps at r₁ and r₂ (by −6/(L²r₁²) and its counterpart), so q = −2∇χ·∇ψ − Δχψ jumps by 6ψ(r_i)/(L²r_i²).
   - Then −νΔq contains ν[q]δ′_{r_i}, which is not in H⁻¹: pairing it with v gives v′(r_i), and that is unbounded on H¹₀.
   - The coefficient is tiny (≈ 1.5·10⁻³ ψ(r₁) for core). FD at hx ≥ 5·10⁻⁴ cannot see it; the discrete version grows like h^{−1/2}.
   - 216/226 bound (Δχ)′ only on the open interval, and 238 does the same. So all "rigorous" N/y_S values bound the **regular part**.
   - Fix: a C² cut (CUT = 5), after which the 238 machinery is exact. 238 at CUT = 5, k = 120: core N_U ≤ 3.01, N_g ≤ 7.14; ext N_U ≤ 6.89, N_g ≤ 8.57. These are larger because the cut is steeper (P∞ ×1.31), and the Riccati Q certificate failed there, so the analytic Q is used. m = 0 (216/226) would have to be redone with the C² cut.
   - **OPEN, needs a decision.**
2. **The core outer wall (r = 100) carries an m ≥ 1 boundary layer that FD does not resolve.**
   - At r = 100, r·hx = 0.05–0.1 while δ = 0.024.
   - The wall-slip term gives core N_U(m = 1) ≥ 1.03 at k = 120, growing like k^{1/4}: 2.32 at 3840, 7.7 at 4.97·10⁵.
   - So the FD m ≥ 1 sweeps (225/233) are **not** upper bounds, and they are low by about ×3 for core N_U(m = 1).
   - The unweighted block sup (211/226 pairing) of N_U and N₁ over k is **infinite** for core m ≥ 1. Only the Lemma 225 / 216 weighted pairing survives, because √(K/k)·k^{1/4} decreases.
   - bound225/233/238 use Lemma 225, so they are unaffected. bound226 (unweighted, m = 0 only) is not a complete block bound.

## 1. Lemma 238 (m ≥ 1, exact)
Mode m, stream ψ clamped at r = 1 and r = R. L = (λ − νΔ)(−Δ), λ = iΩk, F = curl f, ω = −Δψ, output s = [L, χ]ψ ∈ H⁻¹, test v ∈ H¹₀ with E(v) = ‖∇v‖² = ∫(v_x² + m²v²)dx.
(i) **Identity.** Let G_D be the Dirichlet inverse of −Δ and H[ω] the harmonic interpolant of the wall values ω(1), ω(R). Then
  **λψ = Φ − νω + νH[ω], with Φ := G_D F.**
  Substituting into s = (λ − νΔ)q[ψ] − ν(2∇χ·∇ω + Δχω), with q[g] := −2∇χ·∇g − Δχg, the ν∇ω terms cancel **exactly** (q[ω] = −2∇χ·∇ω − Δχω), and
  **s = q[Φ] + ν q[H ω] − νΔ q[ψ].**
(ii) **Adjoint form.** Put ζ := G_D q*v, i.e. −ζ_xx + m²ζ = Qv := 2p v_x + p_x v on (0, X) with Dirichlet ends, where p := χ_x (supported on S).
  - ⟨q[Φ], v⟩ = ⟨f, ∇^⊥ζ⟩. This is k-free: it is the inviscid adjoint.
  - ⟨νq[Hω], v⟩ = ν(ω(1)ζ_x(0) − ω(R)ζ_x(X)). The Green identity for the clamped problem gives νω(1) = −⟨f, ∇^⊥D₁⟩ and νω(R)R = ⟨f, ∇^⊥D_R⟩, where D₁ and D_R are the homogeneous adjoint Stokes solutions ((λ̄ − νΔ)ΔD = 0) with D = 0 at both walls, unit x-slip at r = 1 (resp. r = R), and zero slip at the other wall.
  - Hence the adjoint stream function is **ψ* = ζ − ζ_x(0)D₁ − ζ_x(X)D_R + d_V**, and ‖T_V‖ ≤ ν sup‖∇q[ψ]‖_S (energy estimates).
(iii) Consequently, for each constant • ∈ {0, g, 1, U} (data L², gL², ∇*Ξ, ∇*(UΞ)):
  **N_•(m, k) ≤ M_•(m) + W_•(m, k) + V_•(m, k).**
  - M is k-free.
  - W = |ζ_x(0)|‖w∇D₁‖ + |ζ_x(X)|‖w∇D_R‖, with ∇² in place of ∇ for N₁ and N_U.
  - V ≤ ν[2a‖∇u‖ + (2H + L + D r₂/m)‖u‖] (216 Lemma M form, without its λ-term).

  The λ-term of Lemma M (∝ √k/m) is replaced **exactly** by M + W. This is why the bound is uniform in k (up to W) and needs no m₀. ∎

Check: M₀(m) computed sharply (S-local FE, float) equals FD N₀(m) to 4 digits (core 1.2246, ext 1.7767 at m = 1). The W and V parts of N₀ are ≤ 3 %.

## 2. The bounds (arb238.py)
**2.1 Main part.** Write e_m := sup_v E(ζ)^{1/2} = ‖B‖, where B(Φ, v) = ∫_S p(Φv_x − Φ_x v) is antisymmetric.
- **e_m ≤ P∞/m** (Cauchy–Schwarz with ‖Φ‖ ≤ E^{1/2}/m). P∞ = 1.5/L: 5.0315 core, 8.3096 ext.
- e_m ≤ inf_t sup_w ∫|p|(t|w|² + |w_x|²/t)/E(w). This is a Sturm–Liouville ratio, certified by §2.2 for m ≤ 12 (t ∈ {0.7, 1, 1.4}·(3 + m)).
- ‖g∇ζ‖ ≤ G_eff e_m, where G_eff² = max(g_S², Γ_in/d_in, Γ_out/d_out). ζ is harmonic outside S, and Γ/d is the exact cosh(2mx)-weighted average of g² (closed form per cell).
- Hessian bound, from the exact identity ∫₀^X(|ζ_xx|² + 2m²|ζ_x|² + m⁴|ζ|²) = ‖Qv‖²:
  **‖U∇²ζ‖² ≤ [(U_S/r₁)(Q_m + √2 e_m)]² + G(σ₀,σ₀)e_m²Γ^U_in + G(σ₂,σ₂)e_m²Γ^U_out.**
  Here Q_m := sup‖Qv‖_{L²(S)}/E^{1/2}, and the Γ^U are exact exponential integrals of the harmonic Hessians (U-weighted per zone, with U ≤ min(U_c, ∫g)). N₁ uses U ≡ 1.
- Q_m² = sup ∫_S(4p²|v_x|² + V|v|²)/E, with V = −(p_x² + 2pp_xx). This form follows from integration by parts, using p = 0 at the ends of S.
  - Analytic bound: Q_m² ≤ min(max(4P∞², V₊max/m²), 4P∞² + G_s∫V₊). It equals 2P∞ exactly for m ≥ 7 (core) and m ≥ 11 (ext).
  - Riccati certificate for smaller m.
**2.2 Riccati certificate.** For a form μE − ∫_S(P_c|v_x|² + V_c|v|²):
- It is ≥ 0 if a continuous piecewise-linear y satisfies (μm² − V_c − y_x)(μ − P_c) − y² ≥ 0 on each cell, with y(σ₀) ≤ μd_in and y(σ₂) ≥ −μd_out, where d = m coth(m·dist).
- The inequality is checked in arb on 4000 or 20000 cell balls. y comes from an RK4 shot at μ = μ*(1 + 2·10⁻³) with slack η.
- Accuracy: core m = 1 gives Q ≤ 13.98 (sharp 13.846); ext gives 32.57 (sharp 31.78).
**2.3 Wall part, exact (m ≤ MB = 12).**
- D = A r^m + B r^{−m} + C I_m(κr)/I_m(κR) + E K_m(κr)/K_m(κ). This is a 4×4 acb solve, with κ taken as an exact point (arb Bessel on balls is loose; the effective Ωk differs by 2^{−256} relative).
- Piece integrals come from endpoint values:
  - ∫|∇D|² r dr = Re[rφ̄φ′ + 2rφ̄′Z + rZ̄Z′];
  - ∫|∇²D|² r dr = |κ|⁴(ν/Ωk)[r Im(Z̄Z′)] + [F], with F = −|D′|² + 2m²Re(D̄D′)/r − m²|D|²/r².
- About 120 points: fine in both wall layers, geometric in between; piece weights are sups.
- Independent check (float quadrature, m = 1, k = 120): ‖∇D₁‖ 0.1309920, ‖∇²D₁‖ 5.535298, ‖∇D_R‖ 0.01309873, ‖∇²D_R‖ 0.5398747. These are identical to arb238.
**2.4 Wall part, crude (m > MB).**
- D = e + d̃, with e a cubic lifting of width ℓ = c·δ and d̃ ∈ H²₀.
- Energy estimate: ‖∇d̃‖ ≤ √2Ê/√(Ωk) and ‖Δd̃‖ = ‖∇²d̃‖ ≤ √2Ê/√ν, where Ê² = Ωk‖∇e‖² + ν‖Δe‖².
- The slips satisfy |ζ(σ)| ≤ min(√G(σ,σ) e_m, (‖pG_σ‖² + ‖p∂G_σ‖²/m²)^{1/2}) and decay like e^{−m·dist}, so W < 10⁻⁵ for m > 12.
**2.5 Tail m > MMAX (220 core / 440 ext).** All factors have nonincreasing majorants in m:
- e ≤ P∞/m;
- Q ≤ max(2P∞, √V₊max/m);
- G_eff with monotone envelopes of g;
- the harmonic Hessian terms are ≤ P∞²/r₁²·(1 − e^{−2mσ₀})^{−2} + …;
- V is ∝ const + c/m;
- W: slip × (α + βm²) decreases for m > 2/dist.

This **replaces the Lemma M tail** (225), whose value (3.2–3.5) exceeded m = 0 at K ≥ 155.
**2.6 Constants (arb, ball-sampled).** χ in r on S:
| layout | a | H | L | D |
|---|---|---|---|---|
| core | 0.1173 | 0.0483 | 0.0483 | 0.0113 |
| ext | 0.3788 | 0.4512 | 0.4512 | 0.2926 |

V₊max and ∫V₊: 4401 and 627 (core), 32743 and 2825 (ext).

## 3. Results
**Per m, k = 120, weights D** (certified bound; FD = midk225 at hx 1e-3 from 233, which is not an upper bound, see finding 2):
| core m | 1 | 2 | 3 | 5 | 10 | 20 | 100 | 200 | tail ≥ 221 |
|---|---|---|---|---|---|---|---|---|---|
| N₀ ≤ / FD | 1.658 / 1.225 | 1.183 / 0.919 | 0.953 | 0.707 | 0.440 / 0.342 | 0.256 | 0.054 | 0.029 | 0.027 |
| N_g ≤ / FD | **4.304** / 3.125 | 3.045 / 2.345 | 2.455 | 1.828 | 1.146 / 0.874 | 0.677 | 0.164 | 0.100 | 0.093 |
| N₁ ≤ / FD | 1.687 / 0.466 | 0.900 / 0.288 | 0.693 | 0.590 | 0.561 / 0.231 | 0.565 | 0.559 | 0.558 | 0.558 |
| N_U ≤ / FD | **2.022** / 0.646 | 1.276 / 0.412 | 0.991 | 0.844 | 0.802 / 0.330 | 0.809 | 0.799 | 0.798 | 0.798 |

| ext m | 1 | 2 | 3 | 5 | 10 | 20 | 100 | 400 | tail ≥ 441 |
|---|---|---|---|---|---|---|---|---|---|
| N₀ ≤ / FD | 2.157 / 1.777 | 1.700 / 1.234 | 1.338 | 1.016 | 0.657 / 0.482 | 0.430 | 0.097 / 0.076 | 0.035 / 0.024 | 0.033 |
| N_g ≤ / FD | **5.746** / 4.535 | 4.437 / 3.149 | 3.505 | 2.679 | 1.762 / 1.231 | 1.180 | 0.331 / 0.195 | 0.172 / 0.062 | 0.167 |
| N₁ ≤ / FD | 3.533 / 1.465 | 2.180 / 1.093 | 1.920 | 1.772 | 1.781 / 1.093 | 1.802 | 1.778 / 1.088 | 1.774 / 1.019 | 1.774 |
| N_U ≤ / FD | **4.045** / 2.078 | 3.064 / 1.563 | 2.744 | 2.534 | 2.547 / 1.563 | 2.577 | 2.543 / 1.555 | 2.537 / 1.457 | 2.537 |

Split at m = 1 (M + W + V):

| layout | N_U | N_g |
|---|---|---|
| core | 0.637 + **1.032** (outer wall) + 0.353 | 4.162 + 0.10 + 0.04 |
| ext | 2.554 + 0.201 + **1.289** | 5.432 + 0.16 + 0.15 |

The ratio to FD is ×1.2–1.4 for N₀ and N_g, and ×1.6–3 for N_U; W (core) and V (ext) are the loose parts.

**sup over m ≥ 1 (argmax m = 1 in every case)**, N₀ / N_g / N₁ / N_U:
| k | core D | ext D | core pol | ext pol |
|---|---|---|---|---|
| 120 | 1.658 / 4.304 / 1.687 / 2.022 | 2.157 / 5.746 / 3.533 / 4.045 | 1.658 / 0.985 / 1.687 / 1.709 | 2.157 / 4.573 / 3.533 / 3.769 |
| 140 | 1.656 / 4.297 / 1.724 / 2.056 | 2.155 / 5.727 / 3.554 / 4.024 | 1.656 / 0.980 / 1.724 / 1.736 | 2.155 / 4.555 / 3.554 / 3.749 |
| 160 | 1.655 / 4.291 / 1.758 / 2.087 | 2.153 / 5.711 / 3.573 / 4.007 | 1.655 / 0.976 / 1.758 / 1.760 | 2.153 / 4.540 / 3.573 / 3.734 |
| 200 | 1.654 / 4.283 / 1.817 / 2.142 | 2.150 / 5.686 / 3.610 / 3.981 | 1.654 / 0.969 / 1.817 / 1.803 | 2.150 / 4.517 / 3.610 / 3.709 |
| 960 | 1.645 / 4.237 / 2.347 / 2.639 | 2.136 / 5.575 / 3.992 / 3.852 | 1.645 / 0.937 / 2.347 / 2.196 | 2.136 / 4.411 / 3.992 / 3.590 |
| 7680 | 1.638 / 4.204 / 3.471 / 3.720 | 2.128 / 5.506 / 4.897 / 3.780 | 1.638 / 0.914 / 3.471 / 3.053 | 2.128 / 4.344 / 4.897 / 3.522 |
Also:
- core D, k = 30720: N₁ 4.62, N_U 4.84. At k = 4.97·10⁵: N₁ 8.58, N_U 8.70. The growth is k^{1/4} from the outer-wall W; √(K/k)·N decreases.
- m = 0 comparators at k = 120:
  - D (FD): N_U 3.193 / 4.253, N_g(∞) 10.949 / 13.063.
  - pol: N_U 2.885 / 3.844 FD and 3.479 / 7.829 arb; N_g 6.10 / 7.92 FD and 6.13 / 8.06 arb.
- ext N_U (m ≥ 1) exceeds FD m = 0 for k ≳ 200 (pol) and k ≳ 960 (D). bound238 then takes the m ≥ 1 value.

## 4. Band table (bound238 CERT = 1; y_S and T/K as in 225/233; m = 0 as in 233)
| K | 120 | 125 | 130 | 134 | 140 | 145 | 150 | 155 | 160 | 200 | 300 | 960 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D (i) FD m = 0 | **2.366** | **1.995** | 1.704 | 1.514 | 1.278 | 1.124 | 0.996 | 0.889 | 0.795 | 0.395 | 0.133 | 0.0127 |
| (233) | 2.366 | 1.995 | 1.704 | 1.514 | 1.278 | 1.124 | 0.996 | 0.890 | 0.801 | 0.409 | 0.146 | 0.0162 |
| D (ii) arb-scaled | **3.116** | 2.627 | 2.243 | **1.992** | 1.682 | 1.479 | 1.310 | 1.169 | 1.046 | 0.518 | 0.174 | 0.0164 |
| B (i) pol_k16 | 1.018 | 0.869 | 0.751 | 0.673 | 0.574 | 0.509 | 0.455 | 0.410 | 0.369 | 0.193 | 0.070 | 0.0078 |
| (233 B) | 1.018 | 0.870 | 0.754 | 0.679 | 0.586 | 0.523 | 0.470 | 0.425 | 0.387 | 0.209 | 0.082 | 0.0107 |
| B (ii) arb | 1.439 | 1.228 | 1.060 | 0.949 | 0.810 | 0.718 | 0.642 | 0.577 | 0.520 | 0.270 | 0.098 | 0.0106 |
- At K = 120, m ≥ 1 is not binding in any of the four cases, so x·y is identical to 233.
- The reductions at K ≥ 155 come from dropping the Lemma M tail: the new uniform m-tail is ≤ 0.80 core / 2.54 ext for N_U.
- The status of the band bottom is unchanged: **OPEN** for K ∈ [120, 124] (D, FD) and K ∈ [120, 133] (D, arb-scaled) at target 2.0. The m ≥ 1 input to that table is now rigorous at grid k (regular part).

## 5. What remains (honest)
1. **Cut regularity (finding 1).** With the C¹ smoothstep, the H⁻¹ output is infinite. Either switch the proof to a C² cut and redo m = 0 (216 y_S, 226), or show that the pipeline measures the δ′ term elsewhere. 238 supports CUT = 5, but its Riccati Q certificate failed there (analytic fallback, loose). **OPEN.**
2. **Core outer wall (finding 2).** The 211/226 unweighted pairing is invalid for m ≥ 1 core; only Lemma 225's √(K/k) weights survive. The term is an artefact of the walled r = 100 core, but it is in the defined problem. The ext wall (R = 1000) is harmless.
3. **k-continuum.** M and V are proved monotone. W is computed at grid k only, so between grid points it is IND. POD: pod238.sh (838 points).
4. **Tightness.** The ext N_U margin vs FD m = 0 is only ×1.02–1.05. Two losses are known: the viscous V_U (1.29 at m = 1, from ‖∇u‖ ≤ U_f/ν globally) and the triangle split M + W + V. Neither is needed for 2.0 at the current m = 0 values.
5. **Stand-ins:**
   - weights for r > 100 (ext pol G_eff = 2.02 comes from FARG 8.26);
   - D zones and us_3zone as in 233;
   - json cell sups taken as given (as 226);
   - Ω_lo = 0.4355;
   - s2_k16 weights (POD).
6. m ≥ 1 y_S is not redone here. 216 FD gives ≤ 5·10⁻³; the same Lemma 238 split applies with L² data restricted to r < ρ_b.

## 6. POD
```
cd /root/cyl/prod/final_proof/scripts && P=120 bash pod238.sh
# 838 k x {core,ext} x {D,pol}, chunks of 12 k: 280 jobs of ~2-3 min; wall < 10 min at P=120, single-threaded, < 0.5 GB/job
cp pod238_out/{core,ext}_{D,pol}.txt <scratchpad>/d238/ && CERT=1 [ARB=1] python3 bound238.py D|B 120 125 ... 
```
Pass criteria:
- no FAILED/Traceback;
- sup_{m≥1} N_g, N_U ≤ the m = 0 hats at each K (otherwise bound238 uses the m ≥ 1 value automatically);
- k^{−1/2}N_U nonincreasing on the grid (the Lemma 225 hat).

For s2_k16, add its gs_sup/usup209 files as a third WS in arb238.py (two lines) and rerun.

## Referee 238/239/240/241
Reruns (this container, OMP 1): `c1_240_arb.py 30` → ‖Π₁‖₀ = [1.34235915305 ± 2.4e-12], m=1 ≤ 1.046365533, tail m≥31 ≤ 1.0454542 ✓. `leak241_arb.py 20 600` → m=0 1.3423592, ‖Π₂‖ 1.4961484, loc 0.185148, tail m=21 ε 1.696e-2, Π₂ ≤ 2.475e-2 ✓. `sweep241.py 0.4355` → 2.126e6/3.113e6 (2.5), 3.051e6/4.491e6 (2.0), c₁-only 7.165e5/1.120e6 ✓. arb238/k239 not rerun (≥ 100 s each; numbers taken as printed).

**238.** Lemma 238 identity: the ν∇ω cancellation and λψ = Φ − νω + νH[ω] check line by line; the replacement of Lemma M's λ-term by M + W is exact. Accepted (PROVED), arb values accepted at grid k.
- *Finding 1 (C¹ cut) — CONFIRMED in the chain's norm, but it is a norm-level issue, not a 105 defect.* frozen216/midk225 take data ψ_f ∈ H¹₀ (velocity L²) and measure the **vorticity row** s = curl r in H⁻¹ with scalar H¹₀ test, i.e. the velocity residual at **L²(Leray) level** (the level of 209's G3 tail, ‖u‖ ≤ T/K). With χ = 1 − (3τ²−2τ³), [Δχ] ≠ 0 ⇒ r ∋ νψ[Δχ]δ_{r_i}e_θ-type surface measure: not L², so sup = +∞ exactly as 238 says (m = 0 included, since the level is the same). In **Y_c = velocity H⁻¹** (105/154) the same term pairs to ν[Δχ]∫ψ w on a circle — bounded by the H¹ trace — so the 105 E-terms E_ec/E_ce (and 240/241's ring constants) are finite with a C¹ cut. Cut actually used: 105 does not fix a profile for χ₁, χ₂; frozen216.py and arb238 CUT=3 use smoothstep; 240/241 use χ̃₂ = 3t²−2t³ for the data partition (fine: Π_i needs only χ̃ ∈ W^{2,∞}). **Verdict:** every frozen-ring number of 216/225/226/233/238/239 (N₀, N_g, N₁, N_U, y_S) is a bound on the regular part only; the mid-k chain is **OPEN** until either (a) the solution cuts χ₁, χ₂ are fixed as C² (smootherstep; a free design choice — recommended) and m = 0 (216 y_S, 226, 239) is redone with CUT = 5, or (b) the δ-layer is shown to be absorbed at H⁻¹ level in 211's E(K) pairing (would need 211's Lemma restated in Y_c). CUT=5 costs are real (core N_U 3.01, ext 6.89 at k=120 for m≥1; Riccati Q failed).
- *Finding 2* (core r=100 boundary layer, W ∝ k^{1/4}) accepted: the FD m≥1 sweeps of 225/233 are not upper bounds; bound226's unweighted block sup is incomplete for m≥1. It is caused by the Dirichlet outer wall of the walled core — note it is in the defined problem.
- k-continuum: W sampled only (IND/POD) — agreed.

**239.** DLMF 10.40.10 with ℓ=1: 2|a₁(ν)|/|z|·exp(|ν²−¼|/|z|) gives r₀ = e^{1/4ρ}/4ρ, r₁ = 3e^{3/4ρ}/4ρ ✓; χ(1)=π/2 for π/2≤|ph z|≤π ✓; ph κ = π/4 ✓. Monotonicity-in-x argument is sound (all constants decrease). Lemmas 239.1–239.3, Thm 239.A (3.8758/4.5261, 6.1330/8.0580), 239.B (3.6698/7.9859) accepted as **CLOSED given the arb226 k=∞ values (H3), pol_k16, and the regular-part caveat of 238 finding 1** (arb226's c(∞) values are CUT=3 numbers). (H-mono) must be rechecked for s2_k16/R200.

**240.** Convention: agrees with 241 (BASIS_SPEC R-100: ψ₀ flux free, ψ₀′=ψ₀″=0 ⇒ V(R₂)=0, flux free = 0F; m≠0 clamped). Consistent. Caveat stays: gal_bc departs from spec at m=0 (241) — the certified C must be the spec'd one or c₁ becomes the free-edge 1.40899 (+5%). c₁ = 1.34236 CLOSED. 240's m≥1 (exact ⟨b,b⟩, 1.0464) is sharper than 241's (β→G, 1.2071); both valid, sup at m=0 either way.
- **105 edits: algebra correct but INCOMPLETE/over-stated.** The amendment says "on the tail E_ce = ring part only, E_ee = 0", and makes c₁ the whole tail E_{e→c} factor. 241 §2.1 shows the gluing at K leaves z_K = χ₂(1−Q)[(Ũ·∇)u₂ + (u₂·∇)Ũ] in E_ce (support [ρ₀,ρ_b]) and in E_ee (r ≥ ρ_a). 105 only says "cost moved to the K-split Q-leakage (209 Ê)". **Required fix to 105 (not done by referee):** state z_K explicitly as a term of E_ce and E_ee on the tail, with Λ₀/Λ₀′ coefficients and the L²→Y_c split factor 249.5; "E_ee = 0 on the tail" must read "E_ee = z_K-part".
- **K*: 240's 1.12e6 (W0) is superseded** — it omits z_K. The applicable threshold is **241's 3.11e6 (W0) / 2.13e6 (W2)** (REDUCED), 1.40e6 only if the split factor is brought to the no-split level.

**241.** Lemma 241-T: outer β = s^{2m−2}/4π and energy (m−1)s^{2m−2}/π check; ε_m decreasing ✓ (rerun). Λ(1,ρ_b)² = [r²(2ln r−1)/4]₁^{34.7} = 1834.5, Λ = 42.83 ✓; ×c_χ 5.8239 = 249.5 ✓. The correction that c_χ is L²→L² (230 §5 misuse) is right. z_K e-row flux/Ω slots and E_ee Y_e norm: not evaluated — REDUCED as stated.

**Status:** 238 PROVED lemma / values regular-part only; 239 CLOSED modulo H3 + cut caveat; 240 c₁ CLOSED, 105 edit needs z_K; 241 REDUCED, K* = 3.11e6 (W0) governs. Mid-k chain: OPEN on cut regularity (decision: C² cuts).
