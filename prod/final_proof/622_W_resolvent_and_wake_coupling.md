# 622 — In the framework's own anisotropic norm (|ω|_W, W = √(1+r)√(1+r−x₁)) the harmonic Oseen resolvents are bounded: C_k^W ≈ 208, 49, 23, 12 for k = 1–4. The far-wake production coupling is NOT a small Neumann perturbation until R₀ ≈ 2000 at k = 1. That is the real remaining analytic core.

## C_k^W = sup_x W(x)∫|E_k(x−y)|/W(y) dy (oseenW.py; rigorous majorant, quadrature, all exterior sources)
| k | 1/ε_k | C_k^W (max over 10 targets: wake, off-wake, upstream, lateral) |
|---|---|---|
| 1 | 170 | **208** (wake target x = 500) |
| 2 | 43 | 49 |
| 3 | 19 | 23 |
| 4 | 11 | 12.4 |

The W norm behaves like the isotropic decay norms (621): about 1.1–1.2/ε_k. E_k lives in the same parabola W measures.

## Wake production against the k=1 resolvent
In the wake, the linearization about the mean wake adds (u·∇)Ω_W with |∇Ω_W| ≈ d/b² = 12.3x^{−3/2}. Measured in W (≈ √x in the wake), that is ≈ 12.3/x per unit velocity. Integrated along the k=1 kernel (downstream decay e^{−ε₁s}), the Neumann coupling from R₀ on is
  12.3·e^{ε₁R₀}E₁(ε₁R₀):

| R₀ | 200 | 500 | 1000 | 2000 | 3000 | 5000 |
|---|---|---|---|---|---|---|
| coupling | 6.6 | 3.3 | 1.8 | 0.97 | 0.66 | 0.41 |

**So a Neumann (perturbative) treatment of the far wake closes only from R₀ ≈ 2000–3000 for k = 1.** For k ≥ 2, ε_k is 4–16× larger, so the threshold is R₀ of a few hundred at k = 2, and it falls off fast after that.

## What this means
- The k=1 weakness is structural. The k=1 long waves are damped only on 170 time units (ε₁ = ν(Ω/U)²), while the wake shear at Re_w ≈ 20 keeps feeding them, with production ∝ 1/x. The two balance logarithmically, which is the same log seen in the L¹ source (620).
- 556's WKB analysis says the **true** gain is bounded (≈ 3.7), because a packet's dimensionless wavenumber sweeps out of the unstable band. A Neumann bound cannot see that sweep; it bounds the shear term by its size and ignores its phase.
- Two ways to a rigorous far-field estimate for k = 1:
  1. **Computational:** extend the computed block (the wake strip) to R₀ ≈ 2000 for k = 1 only. The k=1 component is smooth on the scale of the wake width b ≈ 0.4√x ≈ 18 at x = 2000, so a coarse grid would do. The cost is moderate: a strip of length 2000 at spacing ~1 with |y| ≲ 3b.
  2. **Analytic:** a WKB/marching lemma for k = 1 in the Orr–Sommerfeld regime that captures the band sweep. 558 retracted the parabolic version. The correct version is an OS-regime adiabatic estimate, which is a genuine research lemma.
- **Recommendation: option 1.** It turns the hardest analytic piece into a computation with known structure. The Neumann coupling 0.97 at R₀ = 2000 is just under 1. Use R₀ ≈ 3000 (coupling 0.66) for margin, and treat k ≥ 2 analytically from R₀ ≈ 500.

## Item-6 status after 620–622
| piece | status |
|---|---|
| free Oseen per harmonic | **proved** (Lemma R, closed form) |
| W-norm constants | computed with a rigorous majorant (interval quadrature pending) |
| k ≥ 2 far field | perturbative from R₀ ≈ 500 |
| k = 1 far field | needs either a computed wake to ≈ 3000 or a new adiabatic lemma |
| k = 0 | A2/Theorem A (existing) |
| Biot–Savart and Z₂ in W | the existing Re=65 apparatus (R1 norm); re-certify at ν = 0.04 |
