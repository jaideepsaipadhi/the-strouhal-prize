# 111 — k ≠ 0 exterior wake: reference operator with streamwise-varying transport ū₁∂₁

2026-09-28, round v22. Responds to REFEREE 105/106 ("k ≠ 0 wake term genuine: deficit shifts phase ~14.8/k at R₁ = 100; no reweighting removes it"). Owned files: this doc, `scripts/wkn_*.py`, `scripts/wkn_*.log/json`. 02_LEAF_LEDGER.md untouched. Everything numeric is **float, IND**. Base flow: drag-1.36 Oseen far wake (ASSUMED, as in 106): deficit d = A x^{-1/2}e^{-η²}, η² = y²/(4νx), A = F/√(4πν) = 2.187; potential source F x/(2πr²); ū₂ = −(y/2x)d + F y/(2πr²) (from continuity). ν = 2/65, Ω̄ = 0.436271.

## 0. Verdict

1. **Mechanism confirmed and removed.** Put ū₁ (not 1) into the transport of the exterior reference, L_ref,k = ikΩ̄ + ū₁∂₁ − νΔ. In a one-way (parabolic/WKB) model of the wake region, the Neumann operator K = B·L_ref⁻¹ with the *remaining* perturbation B = ū₂∂₂ + (·)·∇ū has spectral radius **0.001–0.025 for every k tested (0…16), R₁ = 30, 100**; with the old Oseen-about-e₁ reference the same model gives **3.6 / 3.1 / 2.3 / 1.37 / 0.74 at k = 1/2/4/8/16** (R₁ = 100), reproducing the referee's obstruction (106's 1-D proxy 1.2/1.6 is the same order).
2. **Reference inverse is k-uniform (Lemma 111-P, proved for the parabolic model).** The phase ikΩ̄ is skew; with ū₁ in the transport it never meets the deficit. Energy + Gronwall give sup_x‖u‖_{L²_y} ≤ C_ref∫‖f‖_{L²_y}dx with C_ref = e^{G}/ū_min, G = A/(2ū_min√R₁): **C_ref = 1.47 (R₁ = 100), 2.32 (R₁ = 30)**, independent of k.
3. **The WKB conjugation** (u = e^{−ikΩ̄φ}w, ∂₁φ = 1/ū₁ − 1) is what the marcher implements (exact local root θ of λ + iū₁θ + νθ² = 0, so ν∂₁² at k ≠ 0 is kept, not dropped). The remainder terms the task asked about are **not perturbations to be bounded**: νk²Ω̄²|∇φ|² is *real positive* (enhanced dissipation from phase shear, |∂₂φ| ≈ 6·ln(x/R₁)), and 2iνkΩ̄∇φ·∇w + iνkΩ̄Δφ w are its skew/lower companions; in the energy identity they recombine into ν‖∇u‖² ≥ 0. So they help; nothing of size ν k²|∇φ|² must be < 1.
4. **What remains perturbative, and its size:** ū₂∂₂u: ≤ ‖ū₂‖_{L²_xL^∞_y}·(C_ref/ν)^{1/2} = **0.075** (R₁ = 100), 0.17 (R₁ = 30). u₁∂₁ū₁, u·∇ū₂: O(A x^{-3/2}), integrable, ≤ G-sized. **u₂∂₂ū₁ is NOT small**: ∂₂ū₁ ≤ 5.35/x, so its L¹_x cost is 5.35 ln(X/R₁) (log-divergent in the isotropic parabolic norm). It is *nilpotent* (u₂ → u₁ only; the return path u₁ → u₂ is O(x^{-2})), which is why ρ(K) ≈ 0.01 while the one-step gain is 0.17–0.48. Neumann closes in ρ; **in norm it needs the anisotropic weight** (u₂ carried with θ₂ ≫ 1 or with a decay weight x^{1/2}) — the same fix the referee identified at k = 0.
5. **Does it close?** Model says yes for every tested k (table §4). Not CLOSED: the model has no pressure/Leray projection, is one-way (no upstream/elliptic ν∂₁² feedback beyond the local root), truncated at X = 2000–6000, and uses the Oseen wake, not x̄. **Minimal missing input:** the 12/83-norm version of Lemma 111-P for the full elliptic Oseen-type operator with variable ū₁ (including pressure), in an anisotropic norm that weights u₂ — i.e. the referee's W1 with the transport now in hand.

## 1. Reference operator and the WKB conjugation

L_k u = ikΩ̄u + (Ū·∇)u + (u·∇)Ū − νΔu + ∇p. Split Ū = (ū₁, ū₂) (k = 0 part; oscillating Ū_j are separate, not treated here):

  L_k = L_ref,k + B,  L_ref,k := ikΩ̄ + ū₁∂₁ − νΔ,  B u := ū₂∂₂u + (u·∇)ū.

The old splitting used L_ext = ikΩ̄ + ∂₁ − νΔ and B_old = B + (ū₁−1)∂₁. On the k-wave, ∂₁ ≈ −ikΩ̄, so (ū₁−1)∂₁ ≈ ikΩ̄·d: a *zeroth-order* term of size kΩ̄·d against an inverse whose only damping is νk²Ω̄² — ratio d/(νkΩ̄) ≈ 16/k at R₁ = 100, the referee's phase proxy. This is not a small perturbation at any k ≲ 50 and no weight fixes it (it is multiplicative, local, and phase-shifting).

**Conjugation.** Let φ(x,y) := ∫_{R₁}^x (1/ū₁ − 1)dx′, u = e^{−ikΩ̄(x+φ)}w. Then ū₁∂₁u = e(ū₁∂₁w − ikΩ̄w) and the ikΩ̄ cancels exactly; the Laplacian gives

  −νΔu = e·[−νΔw + 2ikΩ̄ν∇Φ·∇w + ikΩ̄νΔΦ w + νk²Ω̄²|∇Φ|²w],  Φ = x + φ.

Since |e^{−ikΩ̄Φ}| = 1, Re⟨−νΔu, u⟩ = ν‖∇u‖² exactly; the bracket is the conjugate of a nonnegative form. The ∂₁Φ ≈ 1/ū₁ part is the Oseen damping νk²Ω̄²/ū₁²; the ∂₂Φ = ∂₂φ part is phase-shear dissipation. Numbers: ∂₂φ = ∫∂₂(1/ū₁) ≈ (A e^{-1/2}/√(2ν))·ln(x/R₁)/ū₁² ≲ 6–9·ln(x/R₁); so at k = 1 the extra damping νΩ̄²|∂₂φ|² ≈ 0.2–0.5·ln² already exceeds the Oseen one. These terms are not error terms.

When νkΩ̄ is not small (k ≳ 1/(νΩ̄) ≈ 74) the plain eikonal ∂₁Φ = 1/ū₁ is wrong; the implementation uses the exact local downstream root θ = i(c − ū₁)/(2ν), c = √(ū₁² + 4νikΩ̄), of λ + iū₁θ + νθ² = 0 (so Im θ ≥ 0, θ → −kΩ̄/ū₁ as ν → 0), and transport speed c.

## 2. Lemma 111-P (parabolic reference inverse, k-uniform) [PROVED for the model]

Model: ū₁∂₁u + ikΩ̄u − ν∂₂²u = f on x > R₁, y ∈ ℝ, u(R₁,·) = 0, with ū₁ ≥ ū_min > 0 and ∂₁ū₁ ≤ a(x). Multiply by ū̄, integrate in y, take real parts (ikΩ̄|u|² is imaginary):
  ½ d/dx ∫ū₁|u|² − ½∫∂₁ū₁|u|² + ν‖∂₂u‖² = Re⟨f, u⟩.
With E = ∫ū₁|u|²: (√E)′ ≤ (a/2ū_min)√E + ‖f‖/√ū_min. Gronwall:

  sup_x ‖u(x)‖_{L²_y} ≤ C_ref ∫_{R₁}^∞ ‖f(x)‖_{L²_y}dx,  C_ref = e^{G}/ū_min,  G = ∫a/(2ū_min) ≤ A/(2ū_min√R₁),

using ∂₁ū₁ = (d/2x)(1 − 2η²) ≤ A/(2x^{3/2}) (wake part). And ν∫‖∂₂u‖² ≤ C_ref(∫‖f‖)². **No k anywhere.** (`wkn_bounds.log`)

| R₁ | ū_min | G | C_ref |
|---|---|---|---|
| 30 | 0.601 | 0.332 | 2.32 |
| 100 | 0.781 | 0.140 | 1.47 |
| 300 | 0.874 | 0.072 | 1.23 |
| 1000 | 0.931 | 0.037 | 1.12 |

For the full operator, −ν∂₁² adds ν‖∂₁u‖² ≥ 0 plus a boundary term at x = R₁ (needs the core/overlap to supply it) — not done.

## 3. The remaining perturbation B

| term | bound (L¹_xL²_y → itself through L_ref⁻¹) | R₁ = 100 | comment |
|---|---|---|---|
| ū₂∂₂u | ‖ū₂‖_{L²_xL^∞_y}(C_ref/ν)^{1/2} | 0.075 | uses ν∂₂² gain; potential part dominates |
| u₁∂₁ū₁, u₂∂₂ū₂ | C_ref·∫sup|∂₁ū₁| ≤ C_ref·A/√R₁ | ≤ 0.32 (crude) | integrable, x^{-3/2} |
| u₁∂₁ū₂ (u₁ → u₂) | O(A√ν x^{-2}) | ≲ 0.01 | return path tiny |
| **u₂∂₂ū₁ (u₂ → u₁)** | C_ref·5.35·ln(X/R₁) | **log-divergent** | nilpotent: ρ unaffected, norm needs anisotropic weight θ₂ on u₂ |

With component weights (1, θ₂): the u₂→u₁ entry becomes 5.35·C_ref·ln/θ₂, the u₁→u₂ entry θ₂·0.01. θ₂ ≈ 30 gives both ≲ 0.3·ln-factor/… — balancing is possible only with an additional decay weight in x (u₂ ~ x^{-1/2}·u₁ in the wake), which removes the log. Not written out; this is the anisotropic-norm item.

## 4. Numbers: spectral radius of the Neumann operator, per k (`scripts/wkn_ref.py`)

Model: one-way marcher in x (exact local root θ, exponential Euler, implicit transverse diffusion ν/c ∂₂²), |y| ≤ 6√(4νX), two components, no pressure; power iteration on K = B L⁻¹ in L¹_xL²_y; "gain" = max one-step ratio over the iterations.

| k | ρ_A (Oseen ref, R₁=100) | ρ_B (ū₁ ref, R₁=100) | gain A / B | ρ_A / ρ_B (R₁=30) | Neumann (B) |
|---|---|---|---|---|---|
| 0 | 0.011 | 0.013 | 0.45 / 0.48 | 0.021 / 0.021 | closes |
| 1 | **3.55** | 0.011 | 5.67 / 0.17 | 3.81 / 0.025 | closes (A fails) |
| 2 | **3.11** | 0.008 | 3.87 / 0.09 | — | closes (A fails) |
| 4 | **2.31** | 0.004 | 2.43 / 0.035 | 2.96 / 0.012 | closes (A fails) |
| 8 | **1.37** | 0.002 | — | — | closes (A fails) |
| 16 | 0.74 | 0.001 | 0.74 / 0.004 | — | closes (A marginal) |
| 32, 64, 100 | runs in progress (`wkn_ref_100_2000_241_{16_32,64,100}.log`, cost ∝ k) | | | | trend: ρ_B ↓ monotonically |

Sensitivity: ny = 481 (h halved): k = 1: 3.544 / 0.011, k = 4: 2.320 / 0.006. X = 6000: k = 1: 3.68 / 0.012, k = 4: 2.30 / 0.004. Stable in resolution and truncation.

k = 0: both references agree (no phase), ρ ≈ 0.01 — consistent with the referee's reading that k = 0 failure in 106 was the isotropic-W artefact (∂₂-flux part); here the parabolic norm is already anisotropic in effect.

**Where it fails.** Nowhere in k in this model. The failure of the old reference ends at k ≈ 12 (ρ_A = 1) at R₁ = 100, consistent with 106's "K_w ≈ 50" order (106's majorant is a norm bound, ours a spectral radius).

## 5. Status

| item | status | evidence |
|---|---|---|
| Mechanism: (ū₁−1)∂₁ is an O(d/(νkΩ̄)) zeroth-order phase term, non-perturbative for k ≲ 12 (ρ) / 50 (norm) | CONFIRMED (IND) | §1, ρ_A column |
| Lemma 111-P: k-uniform inverse of ikΩ̄ + ū₁∂₁ − ν∂₂², C_ref = 1.47 (R₁=100) | PROVED (parabolic model) | §2, wkn_bounds.log |
| Conjugation remainders ν k²|∇φ|², νkΔφ, cross term | RESOLVED: nonnegative/skew, not perturbations | §1 |
| Remaining B: ū₂∂₂ (0.075), ∂ū self terms (small) | REDUCED (IND bounds) | §3 |
| u₂∂₂ū₁ coupling | REDUCED: nilpotent, ρ-harmless; norm needs anisotropic u₂ weight + x-decay | §3, §4 gain column |
| Neumann ρ < 1 per k, k = 0…16 | YES (IND, model) ρ_B ≤ 0.025 | wkn_ref_*.log |
| k = 32…100 | OPEN (runs in progress; trend favourable) | logs |
| Full elliptic + pressure version in 12/83 (anisotropic) norm; x̄ in place of Oseen wake; oscillating Ū_j | **OPEN — minimal missing input** | — |

## 6. Self-referee

1. **Spectral radius ≠ norm.** NK needs ‖Z‖ < 1 in a fixed norm. ρ_B ≈ 0.01 but one-step gain up to 0.48 (k = 0) and 0.27 (k = 1, X = 6000, growing like ln X): this is the u₂→u₁ nilpotent term. A norm closure needs the anisotropic weight; ρ only shows such a norm exists.
2. **No pressure.** Leray projection couples u₁, u₂ and adds the potential far field (u₂ ~ 1/r) the referee flagged (W√(x/ν)|u₂| ~ 5.7). This can reintroduce u₁ → u₂ return paths. Unmodelled.
3. **One-way model.** Upstream influence of ν∂₁² is only kept through the local root; at k ≳ 74 (νkΩ̄ ~ 1) and near R₁ this is not an approximation with controlled error. The inflow u(R₁) = 0 replaces the overlap coupling to the core (E_ce/E_ec of 105).
4. **Localized seed.** Power iteration starts from data on [R₁, R₁+20]; 14 iterations; ρ is the geometric mean of the last 4. For A at k = 1 the ratios oscillate (complex spectrum) — value ±10%.
5. **Base flow ASSUMED** (Oseen wake, F = 1.36); ρ_B scales ~ linearly in F for the B terms; margin ×40.
6. **Implicit diffusion over-damps** unresolved transverse phase-shear oscillations (|∂₂φ|kΩ̄ ≫ 1/h at large k). Favourable bias for ρ_B at large k; irrelevant at k ≤ 4 (h-halving unchanged).
7. The claim "the conjugation remainders help" is exact only for the scalar skew/positive structure; with pressure the cross term 2iνkΩ̄∇Φ·∇ does not commute with Leray — flag.
