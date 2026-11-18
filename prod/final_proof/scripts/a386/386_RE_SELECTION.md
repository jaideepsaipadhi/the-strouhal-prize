# 386 — Choosing Re by the compute levers of 382–385: Re = 50 wins on every axis measured

Status: 2026-11-18. Self-refereed (§4). All amplitude scalings are Landau/IND; the inputs are ledger and memory numbers, cited.

## 0. Correction to 385 §4
385 claimed that the amplitude-mode penalty at Re = 50 is "≈ ×5" (‖A‖ ∝ 1/(Re − Re_c)). This is **wrong**, because the measured Re = 65
amplitude mode does not follow linear Landau:
- Re = 65, measured on the production-class orbit: λ₂ ≈ −0.013 (ledger v27, l.815; 1/|λ₂| ≈ 65–140).
- Re = 50, Landau, which is accurate this close to onset: λ₂ = −2σ_r = −2 · 1.953e-3 · (50 − Re_c). With Re_c = 46.34 (Λ-fixed, Nt48)
  this gives −0.0143; with the literature value Re_c ≈ 47 it gives −0.0117. The Re = 50 FD bordered estimate ‖A⁻¹‖ ≈ 70 (B round 2) agrees.
- Linear Landau would predict −0.073 at Re = 65; the measured value is 5.6× smaller. Saturation flattens the amplitude
  restoring rate well above onset.

**So the amplitude-mode conditioning is the same within ≈ 10–20 % at Re 50 and 65 (1/|λ₂| ≈ 70–85 against 65–140).** At Re = 50 there is
no ×5 penalty.

## 1. The levers, Re = 65 against Re = 50
Amplitude scaling: ε ∝ √(Re − Re_c), so ε₅₀/ε₆₅ ≈ √(3.66/18.66) = 0.44 (Re_c 46.34) or √(3/18) = 0.41 (Re_c 47). Measured harmonic ratios
are ≈ 0.43 (Re 65, k ≥ 4, v99) and ≈ 0.12 (Re 50, old FD orbit, Λ-bug era, IND). Couplings that are linear in the street amplitude Λ
scale by ≈ 0.42.

| lever (doc) | Re = 65 | Re = 50 | rule |
|---|---|---|---|
| orbit degree K_s (383, Prop A) | ≈ 20–22 | **≈ 8–10** | K ∝ 1/ln(1/ratio): 20·ln 0.43/ln 0.12 = 8.4 |
| coupled/mid-k end k_c (street × g₁ ≈ Λ/(νkΩ)) | ≈ 120 (105 chain) | **≈ 47–53** | k_c ∝ Λ/(νΩ); νΩ = 0.0135 → 0.0153; ×0.42 × 0.88 |
| Lemma T threshold k₀ (384) | ≈ 71 | ≈ 66 | 384 §3 |
| certified band end max(k_c, k₀) | **≈ 120** | **≈ 66** (wall-bound) | |
| exterior truncation (385): street margin at ρ = 100, k = 71 | Λ 0.174 > 0.15: FAIL | Λ ≈ 0.07 < 0.15 (and g₁ smaller): **PASS**, reopens ρ < 100 for k ≳ 45 | 385 Lemma |
| amplitude mode 1/|λ₂| | 65–140 | 70–85 | §0 |
| Ω | 0.44 | 0.38 | (period 10 % longer, neutral) |

Cost model (certinv ≈ n²·b per harmonic; ledger): certified harmonics fall 120 → 66 (×0.55). The coupled bandwidth b falls with K_s (b ~ 2K_s
couplings: ×≈0.4). The tail of the band [45, 66] can use r ≤ ρ_k < 100 (385). **Net certification cost ≈ ×0.2–0.3 of Re = 65 (IND).**
The orbit stage falls more (K_s 20 → 9: memory ≈ 52 GB → ≈ 20 GB on the v99 model).

## 2. What Re = 50 costs
- **Re = 50 is the boundary of the prize range [50, 1000].** Any Re in it is allowed (Professor Scott). The proof must be at
  Re = 50 exactly or slightly above (e.g. 50.0 or 51). No continuation is needed.
- The Re = 65 group-A constants (far wake, R₀ = 300) must be redone at ν = 0.04. The script set re65/ reads PPL_NU/PPL_D (defaults reproduce
  Re = 50), so this is mostly reruns. At Re = 50 the old group-A chain passed with D ≈ 1.52 and R₀ = 200 (Γ 1.68, b0_A 17.7 against 29.2 at Re 65).
- The near-onset Floquet structure: the phase border (trivial) plus the amplitude mode (§0) is the same 2-D border as at Re 65.
- Everything orbit-dependent (sups, residuals, certificates) has to be recomputed. That would happen anyway, because no production x̄ exists at either Re.

## 3. Recommendation
Switch the target back to **Re = 50** (or 51 for a safety margin from onset if Re_c turns out ≈ 47.5). The levers this unlocks, in order:
(i) K_s ≈ 9; (ii) certified band ending at the wall floor k₀ ≈ 66, which makes 384's wall question binding again and gives the anisotropic
weighted energy a payoff; (iii) per-k exterior truncation for k ≳ 45 (385). The Oct 7 Re = 50 docs (lost, /root/cyl) were heading
the same way; this gives the quantitative reason.

## 4. Self-referee
- §0 is the key correction, and it is solid in direction. One caveat: λ₂ ≈ −0.013 at Re 65 is from v27 (a production-class R=100 orbit), and the
  Re 50 value is Landau plus an FD estimate. Both are IND. If Re_c is nearer 47.5, |λ₂(50)| ≈ 0.0098 (1/|λ₂| ≈ 100): still comparable to Re 65.
  Re = 51 gives 0.018.
- §1: k_c ∝ Λ assumes the mid-k obstruction is the street coupling (supported by 385 and 105's y-plateau). The 0.12 ratio at Re 50 comes
  from an orbit computed with the Λ bug (pre-Sept 25 fix). The 0.42 from Landau is the safer number, and it gives K_s ≈ 20·ln0.43/ln(0.43·0.42) ≈ 10.
- The cost factor 0.2–0.3 is an order-of-magnitude estimate.
- Verdict: **ACCEPT (decision support, IND).** The recommendation is robust to the uncertainties above: every lever moves the same way.
