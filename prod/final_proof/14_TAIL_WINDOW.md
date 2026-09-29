# 14 — TAIL WINDOW: pointwise-frozen Galilean parametrix (Lemma GP)

2026-09-27. x̄-free: every x̄ quantity below is a symbol for an orbit sup. No other file was edited.
Inputs: 02 (REMAINING v3, List I #1), 04 (Lemma T), 09 §1.4 (Lemma CT), 12 (exterior norms), 13 (§2 kernels, §5 Lemma L, §6 window gap, §7 wall), REFEREE_LOG 2026-09-27b.

New scripts (float quadrature; the numbers they produce are NUM = INDICATIVE-numeric, not interval):
- `scripts/tail_window_kernels.py`: frozen-drift kernel moments M₀, M₁, M₂(γ). Runs in 0.7 s. Self-check: M₀(0) = 1.7386 and M₁(0) = 2.3901 reproduce 13's N₀ and N₁.
- `scripts/tail_window_threshold.py [m]`: q(k) tables. Runs in about 1 s.
- `scripts/tail_window_KGP.py`: threshold table. Runs in about 40 s; if that is too long here, run it on the pod with `cd final_proof/scripts && python3 tail_window_KGP.py`.

## 0. Verdict

| item | status |
|---|---|
| Lemma GP: an exact pointwise-frozen representation. The Galilean (mean-drift) part is inverted exactly; the remainder is controlled by Lip(Ū) and the oscillating harmonics only | PROVED (whole plane, vorticity d½-row) |
| Explicit contraction number q(k) as a function of the orbit sups (G₀, C₀, C_osc) and three kernel functions M₀, M₁, M₂(γ) | PROVED formula; M_i are NUM (float) |
| q(k) decreasing in k | CONDITIONAL on M_i being increasing in γ. This is NUM-observed, not proved |
| Threshold K_GP (q ≤ ½) ≈ **1.2e2–3e2** when C_osc ≤ 0.25, and ≈ **4.6e2–6.2e2** when C_osc ≈ 0.5. Compare 13's K* ≈ 1.4e3–3.7e3 | INDICATIVE (float M_i, guessed sups) |
| Closing at k₀ ≈ 26 by this route | **FAILS** (q ≈ 13–15 at k = 26). The core cannot be shrunk to k₀ this way |
| Interior near-wall part (G3) inside the window | OPEN. Unchanged from 13 §7; wall drift perturbative, ≈ 0.19 at k₀ |
| Interior e-row (\|k\|·u) | OPEN at the same level as 13 §2 (needs C_R,α). GP delivers d½ and the data for the identity |
| Exterior window (TAIL-EXT) | REDUCED, constants OPEN. Same identity in velocity form. The vector (Leray) kernel moments are not computed, and the naive W-weighted moment diverges logarithmically (§5) |
| Existence / a-priori finiteness (Neumann → solution) | SKETCHED (§3.4), not fully written |

**Bottom line.**
- Route (a) lowers the proved-structure threshold by roughly a factor of 6–30. It does not reach 100 unless the orbit's oscillating drift is small (C_osc ≲ 0.1).
- The obstruction moves from C_U-Péclet to **C_osc-Péclet**. The part of the drift that remains non-perturbative is the time-oscillating part U_j (j ≠ 0), whose Péclet number C_osc/√(νkΩ) decays only like k^{−1/2}. Galilean freezing cannot remove it in the ρ-Wiener norm (§4, R6).
- Route (c) result: the certified core must reach |k| < K_GP(ν, Ω, C₀, G₀, C_osc^w), given explicitly by (GP-q) below. At INDICATIVE sups this is about 150–300 harmonics, not about 2000.

---

## 1. Setting (same as 13 §1)
- Harmonic-k vorticity row on R², for |k| ≥ K and range Q_K:

  ikΩω_k − νΔω_k + Σ_j ∇·(U_j ω_{k−j}) = f_k + ∇·G_k.

- U = Σ U_j e^{ijs} is the zero extension of x̄'s velocity. It is divergence-free on R² (13 §1, 09 §1.4).
- Split U = Ū + U′, where Ū = U₀ is the time mean and U′ = Σ_{j≠0}.
- The stretching term u·∇Ω_U (G4) is kept in the data, as in 13; its size is in §3.3.
- Weight w with (SM): w(x) ≤ c_w w(x−y)w(y). The row is d½ = Σ_{|k|≥K} ρ^{|k|}|k|^{1/2} sup w|ω_k|.

**Orbit symbols (x̄ inputs):**
- C₀ := sup|Ū|.
- G₀ := sup|∇Ū|_op on 𝒟 (the Lipschitz constant of the zero extension, §6 R2).
- C_osc^w := Σ_{j≠0} ρ^{|j|}(1 + √(|j|/K)) sup|U_j|.

## 2. Kernels
- Freeze a constant drift V. The kernel of ikΩ + V·∇ − νΔ is

  K_V(x) = (2πν)⁻¹ e^{V·x/2ν} K₀(|x|√(ikΩ/ν + |V|²/4ν²)).

- In units ℓ_k = √(ν/|k|Ω), with γ := |V|²/(ν|k|Ω), c = √γ/2 and κ = √(i + γ/4), this is (2πν)⁻¹F_γ(ζ) with F_γ = e^{cζ₁}K₀(κ|ζ|).
- Re κ > c for every γ, so the kernel decays exponentially in every direction.
- Define M₀ = (2π)⁻¹∫|F|, M₁ = (2π)⁻¹∫|∇F| and M₂ = (2π)⁻¹∫|∇F||ζ|. Then

  ‖K_V‖₁ = M₀(γ)/(|k|Ω),  ‖∇K_V‖₁ = M₁(γ)/√(ν|k|Ω),  ∫|∇K_V(z)||z|dz = M₂(γ)/(|k|Ω).

  These are exact scalings. Weighted versions M_i^w insert w(ℓ_kζ).

**NUM values** (`tail_window_kernels.py`; the M₀ column agrees with 13 §6):

| γ | 0 | 0.5 | 1 | 2 | 2.78 | 4 | 6.25 | 10 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| M₀ | 1.739 | 2.011 | 2.317 | 3.015 | 3.624 | 4.656 | 6.704 | 10.29 | 20.15 |
| M₁ | 2.390 | 2.551 | 2.717 | 3.056 | 3.317 | 3.710 | 4.371 | 5.316 | 7.276 |
| M₂ | 4.444 | 5.733 | 7.375 | 11.91 | 16.78 | 26.97 | 54.52 | 126.5 | 480.1 |

Observed growth: M₀ ~ γ, M₁ ~ 1.6√γ, M₂ ~ 1.2γ². All three are monotone increasing on the grid (NUM, not proved).

## 3. Lemma GP [PROVED, given the kernel facts of §2]

### 3.1 The identity
Fix x₀ and put V := Ū(x₀). A bounded solution satisfies the frozen equation

  (ikΩ + V·∇ − νΔ)ω_k = f_k + ∇·G_k − ∇·((Ū − V)ω_k) − Σ_{j≠0}∇·(U_jω_{k−j}).

This uses div Ū = 0 on R², so Ū·∇ω = ∇·(Ūω).

The symbol ikΩ + iV·ξ + ν|ξ|² never vanishes for k ≠ 0. So bounded solutions of the frozen equation are unique, and ω_k equals K_V applied to the right-hand side. Integrate by parts (K_V decays exponentially) and evaluate at x = x₀:

  ω_k(x₀) = K_V*f_k + ∇K_V*G_k − ∫∇K_V(x₀−y)·(Ū(y) − Ū(x₀))ω_k(y)dy − Σ_{j≠0}∫∇K_V(x₀−y)·U_j(y)ω_{k−j}(y)dy.

This holds exactly, for every x₀, with a kernel that depends on x₀.

The **key point** is that the mean drift at x₀ is inverted exactly (Galilean/Doppler). Only its variation remains, and |Ū(y) − Ū(x₀)| ≤ G₀|x₀ − y|. No derivative of the kernel with respect to its frozen parameter ever appears, because each x₀ uses its own exact identity. That is what makes this simpler than a Levi parametrix.

### 3.2 The bound
Multiply by w(x₀) and use (SM). Take the sup over x₀, which puts γ ≤ γ_k := C₀²/(ν|k|Ω). Assume M_i is increasing in γ; otherwise replace M_i(γ_k) by sup_{γ≤γ_k} M_i. Multiply by |k|^{1/2}ρ^{|k|}. For the U′ term use |k|^{1/2} ≤ |k−j|^{1/2}(1 + √(|j|/K)) (13 §5) and Wiener. This gives

  d½(ω) ≤ sup_{|k|≥K}[ c_w M₀^w(γ_k)/(Ω|k|^{1/2}) ]‖f‖_pt + sup_k[ c_w M₁^w(γ_k)/√(νΩ) ]‖G‖_fl + q(K)·d½(ω),

  **(GP-q)**  q(K) := sup_{|k|≥K} c_w [ G₀·M₂^w(γ_k)/(|k|Ω) + C_osc^w·M₁^w(γ_k)/√(ν|k|Ω) ].

If q(K) < 1 and d½(ω) < ∞, absorbing gives the inverse bound with factor (1−q)⁻¹. The data constants are k-uniform on |k| ≥ K, because γ_k ≤ γ_K.

Two remarks:
- As K → ∞, q → c_w C_osc^w N₁/√(νKΩ) + O(1/K). This is 13's Lemma L with C_U replaced by C_osc, which is the whole gain.
- The mean term decays like k⁻³ for large γ and like k⁻¹ for small γ. It is not the bottleneck beyond k ≈ 80.

### 3.3 G4 (stretching) inside the same system
The term −u·∇Ω_U in the data contributes

  c_w M₀^w/(Ω|k|^{1/2}) · Σ_j sup|∇ω̄_j|·sup w|u_{k−j}| ≤ [c_w M₀^w(γ_K) Σ_jρ^{|j|}sup|∇ω̄_j| / (Ω K^{3/2})] · e(u)

using the e-row, which carries |k|·sup|u_k|. This is a small off-diagonal coupling (∝ K^{−3/2}), but it needs the e-row, and closing that row needs C_R,α (13 §2). That part stays OPEN, as in 13.

### 3.4 From a-priori bound to solution (SKETCH; not fully written)
T-surj (09 §2) provides the L² solution. It is locally bounded by interior regularity, and its growth is at most polynomial.
- Replace w by w_ε = w·e^{−ε⟨x⟩}. It still satisfies (SM) with the same c_w, and it makes each sup finite.
- The kernel moments with the extra factor e^{ε|z|} are finite for ε < Re κ − c, and they converge to the ε = 0 values.
- Truncate the harmonic sum at |k| ≤ K_max with ρ-weights. The far block |k| ≥ K* is Lemma L.
- Absorb, then let ε → 0 and K_max → ∞.

This is standard but unwritten, so it is labelled SKETCH.

## 4. Numbers: the threshold K_GP [INDICATIVE]

Assumed sups:
- G₀ = 2.5, which is a pessimistic value of G, the Lipschitz constant of the full U.
- C₀ ∈ {1.0, 1.5}.
- C_osc^w ∈ {0.1, 0.25, 0.5}. The orbit's harmonic amplitudes have not been measured; a Re = 65 near wake plausibly has sup|U₁| of about 0.3–0.4.
- Ω ∈ {0.45, 0.52}.
- w = 1 (m = 0) or (1+|z|)³ (m = 3), both with c_w = 1.

Source: `tail_window_KGP.py`.

| Ω | C₀ | C_osc | K_GP(q≤½), m=0 | K_GP(q≤½), m=3 | K_GP(q≤1), m=0 | 13's K* |
|---|---|---|---|---|---|---|
| 0.45 | 1.0 | 0.10 | 115 | 146 | 63 | 1650 |
| 0.45 | 1.0 | 0.25 | 214 | 256 | 91 | 1650 |
| 0.45 | 1.0 | 0.50 | 528 | 595 | 171 | 1650 |
| 0.45 | 1.5 | 0.10 | 144 | 180 | 86 | 3713 |
| 0.45 | 1.5 | 0.25 | 242 | 289 | 115 | 3713 |
| 0.45 | 1.5 | 0.50 | 554 | 624 | 196 | 3713 |
| 0.52 | 1.0 | 0.25 | 185 | 222 | 78 | 1428 |
| 0.52 | 1.5 | 0.25 | 209 | 250 | 100 | 3213 |
| 0.52 | 1.5 | 0.50 | 480 | 540 | 169 | 3213 |

Breakdown of q(k) at Ω = 0.45, C₀ = 1.5, C_osc = 0.25, m = 0 (`tail_window_threshold.py`):

| k | q_mean | q_osc |
|---|---|---|
| 26 | 11.6 | 1.8 |
| 60 | 1.51 | 0.90 |
| 100 | 0.56 | 0.62 |
| 150 | 0.29 | 0.48 |
| 300 | 0.11 | 0.32 |

**Reading.**
- Below k ≈ 60–80 the mean-drift variation (G₀·range²) dominates. This is 13's non-locality, now quantified exactly: M₂ ~ γ².
- Above k ≈ 80 the oscillating Péclet number dominates.
- The target "~100–150" is reached only if C_osc^w ≲ 0.1–0.15.

## 5. Exterior (TAIL-EXT) [REDUCED; constants OPEN]
The same identity holds in momentum form. Freeze V = e₁ + v̄₀(x₀).
- Transport remainder: (v̄₀ − v̄₀(x₀))·∇v = ∇·((v̄₀ − v̄₀(x₀))⊗v), since div v̄ = 0.
- Stretching v·∇v̄: this is zeroth order, with coefficient sup|∇v̄| · ‖E_V‖₁ ∝ 1/(kΩ).
- Oscillating v̄_j: this is used unweighted, as sup_{r>R₁−2}|v̄_j| ≤ N(v̄_j)/√99. **This is the gain over 12's route.** That route charged 2N(v̄)·C_flux through the W² → W flux constant, which is k-uniform and loose; 12 §8 flagged it as closing only at k ≳ 1.5e3.

OPEN points:
- (i) E_V is the Oseen **tensor** at λ = ikΩ. Its Leray part decays only algebraically: E ~ (1/λ)∇∇log r, so ∇E ~ r⁻³/(kΩ). Against the upstream weight W(z) ~ |z|, the naive moment ∫W|∇E||z|·min(G_ext|z|, 2 sup|v̄|) diverges logarithmically. It has to be split: near part plus 12's Lemma C far part with the decay of v̄. Not done.
- (ii) EXT-BDRY-k overlap constants (02 List I #5).
- (iii) The vector moments need a script: an analogue of `norma1_kernels.py maj` with frozen V and e^{−λt} kept. It is heavy (2-D grid × time quadrature); run it on the pod.

**Scalar proxy (INDICATIVE only).** Use |V| ≈ 1.1, G_ext ≤ 0.05 and sup|v̄_j| ≤ 0.05 at r > 98 (guesses). With the scalar M_i, q(26) ≈ 0.09 + 0.29 ≈ 0.4. **If** the Leray tail is tamed, the exterior window may close at k₀ itself. This is not a claim.

## 6. Self-referee (adversarial)
- **R1. Is the identity circular?** Frozen uniqueness needs ω_k bounded (tempered); the symbol has no real zeros for k ≠ 0. The right-hand side contains ω_k itself, but that is fine: it is an identity satisfied by the solution, not a definition. ✓ SURVIVES.
- **R2. Lipschitz across the disc.** Ū is zero-extended, and the segment from x to y may cross the disc. On the disc Ū ≡ 0 and Ū is continuous at r = 1 (no-slip). Split the segment at its entry and exit points p₁ and p₂: |Ū(y) − Ū(x)| ≤ G₀(|y−p₁| + |p₂−x|) ≤ G₀|x−y|, with G₀ the sup over 𝒟. In general, the segment splits into sub-segments lying in 𝒟 and sub-segments lying in the disc. The mean-value bound applies along each straight sub-segment in 𝒟, the increments in the disc are zero, and the pieces add up. ✓ SURVIVES. Only Lipschitz is used: no Hölder regularity of U and no ∇U_j for j ≠ 0.
- **R3. The whole-plane equation does not hold for the real ω (no-slip wall).** The zero extension of ω does not satisfy the R² equation. GP applies to χω with χ = 0 for r ≤ 2 and χ = 1 for r ≥ 3. The commutator data are 2ν∇χ·∇ω + (νΔχ − U·∇χ)ω, supported in 2 < r < 3, which is the near-wall regularity of G3. **NOT CLOSED HERE.** The window theorem is therefore "GP + G3 at |k| ≥ K_GP". G3's own perturbation parameter, G/(kΩ) ≤ 0.19, is smaller than q, so G3 is not the binding constraint, but it is unwritten. Weakness stands.
- **R4. Monotonicity of M_i in γ.** It is used to replace a sup over x₀ by γ_k. This is NUM-observed only. Cheap fix for certification: take the interval sup over γ ∈ [0, γ_K] in arb. The monotonicity of q in k then follows, because M_i(γ_k) and the prefactors both decrease. Weakness stands: the result is INDICATIVE until then.
- **R5. Float quadrature.** The panel Gauss–Legendre in r and trapezoid in θ reproduce N₀ and N₁ to 5 digits. The truncation R = 45/(Re κ − c) is safe (e^{−45}). The M_i are still float. A rigorous version needs arb with explicit majorants, as in 12 §5.1: script-sized.
- **R6. Could the oscillating part also be frozen?** Galilean freezing of V(t) = U(x₀, t) is exact in (x, t). But in harmonic space it acts as a multiplier e^{iξ·(p(t) − p(τ))}, with |p| ~ C_osc/Ω ~ 1 at spatial frequency |ξ| ~ ℓ_k⁻¹ ~ 20–50. This spreads mass over about |ξ||p| ≈ 20–50 harmonics (Bessel J_n profile), and the ρ^{|n|} Wiener weight then blows up. So in the chosen X norm, **the C_osc-Péclet obstruction is intrinsic to perturbative treatment.** This is INDICATIVE, a heuristic, not a lower bound. A Lagrangian norm (13 W3) would change X itself.
- **R7. Is C_osc^w legitimately an orbit sup?** Yes: it is Σ_{j≠0}ρ^{|j|}(1 + √(|j|/K))·sup|U_j|, i.e. the same ρ-weighted sum as 13's C_U^W minus j = 0. It is supplied by x̄ in List II #8. ✓
- **R8. Core/tail interface.** Harmonics k − j with K₀ ≤ |k−j| < K_GP (the core) coupling into the tail are not in the Neumann sum. They sit in the off-diagonal A/Z₀ blocks of the NK split (N5.1), exactly as for any core cutoff. There is no hidden term. ✓ The QLQ projection only deletes terms. ✓
- **R9. Weight.** The interior d½ weight is not yet fixed (02 List I #3). Both m = 0 and m = 3 are tabulated. A heavier weight (Ŵ³V with c_w = (1+h)^{3/2}) multiplies q by c_w and raises K_GP roughly like c_w². Weakness: K_GP must be recomputed once the unified norm is fixed.
- **R10. Overclaim check against the task goal.** The target "~100–150 or below" is **not achieved unconditionally.** It holds only for C_osc^w ≲ 0.1–0.15. At plausible C_osc ≈ 0.25–0.5 the result is about 200–600. Stated as such in §0.
- **R11. The q = ½ choice.** q ≤ 1 suffices for invertibility, at thresholds of about 60–240. q = ½ keeps the inverse constant at 2× the data constant, which is sensible for NK. The table gives both.

**What survived:** the identity and bound (R1, R2), the K⁻¹ᐟ² asymptotics equal to Lemma L with C_osc (§3.2), and the failure at k₀.
**Standing weaknesses:** R3 (wall coupling), R4/R5 (float, monotonicity), §3.4 (existence sketch), R9 (weight), §5 (exterior Leray tail), and the e-row/C_R,α (§3.3).

## 7. Ledger lines proposed (for 02; not edited here)
| leaf | status |
|---|---|
| TAIL WINDOW (interior, away from wall) | REDUCED to \|k\| < K_GP by Lemma GP (14 §3), PROVED formula (GP-q). K_GP ≈ 1.2e2–3e2 at C_osc ≤ 0.25 and ≈ 5–6e2 at C_osc ≈ 0.5 (INDICATIVE) |
| TAIL WINDOW certification | arb version of M₀, M₁, M₂ with sup over γ ∈ [0, γ_K] (script-sized) |
| TAIL-EXT | REDUCED (14 §5). Vector Oseen-λ moments with the Leray tail split are OPEN (pod script) |
| List II #4 (certified core) | core size = K_GP(C₀, G₀, C_osc^w, Ω) from (GP-q); plan for ~250–600 harmonics unless C_osc^w ≲ 0.15 |
| List II #8 (B4 orbit sups) | adds C₀ = sup\|Ū\|, G₀ = Lip(Ū), and C_osc^w = Σ_{j≠0}ρ^{\|j\|}(1+√(\|j\|/K_GP))sup\|U_j\| |
