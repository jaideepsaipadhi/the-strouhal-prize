# ASM_K0O — outward (inner-data → outer-output) W|ω| bound for the k=0 div-form Oseen inverse (asm_k0o_, round 1, awaiting referee)
Closes referee caveat C1 of asm-k0-norm (and C2 as a by-product: all outer data, not only the near shell).
Pure math. The only runs were a few seconds of formula evaluation and a crude sanity quadrature. There is no MORNING_RUNS entry.
Notation as in ASM_K0N: a = 1/(2ν) = 12.5, d(z) = |z| − z₁, W(x)² = (1+|x|)(1+d(x)), ω = −∇Φ*g, |∇Φ(z)| ≤ C_Φ e^{−a d(z)/2}/|z| with C_Φ = 18.195, G = sup W²|g|, ρ = |x| ≥ R, z = x − y.
Target: K(x) := W(x)∫ e^{−a d(z)/2}|z|⁻¹ W(y)⁻² dy over the data region. Then W(x)|ω(x)| ≤ C_Φ·K·G.

## 0. Tools [PROVED]
(T1) d is subadditive, so 1+d(x) ≤ (1+d(y))(1+d(z)).
(T2) ∫_{|z|<L} e^{−b d(z)}/|z| dz ≤ 2π√(πL/(2b)) (ASM_K0N).
(T3) For a ≥ 2, √(1+s)·e^{−as/4} ≤ 1 for s ≥ 0. Reason: log of the left side is concave and has slope 1/2 − a/4 ≤ 0 at s = 0.
(T4) Annulus integrals. For r = |y|, d(y) = r(1−cosθ), with 2θ²/π² ≤ 1−cosθ ≤ θ²/2:
  (a) ∫_{|y|=r} (1+d(y))⁻¹ dS ≤ ∫ r/(1+2rθ²/π²) dθ ≤ (π²/√2)√r.
  (b) ∫_{|y|=r, d(y)≥D} (1+d(y))⁻¹ dS ≤ ∫_{|θ|≥θ₀} π²/(2θ²) dθ = π²/θ₀ ≤ (π²/√2)√(r/D). Here θ₀ ≥ √(2D/r).
  Hence ∫_{|y|=r, d(y)≥D}(1+|y|)⁻¹(1+d(y))⁻¹ dS ≤ (π²/√2) r^{−1/2} min(1, D^{−1/2}).

## 1. Region I: |y| ≤ ρ/2 (data deep inside; the C1 wake-transport case) [PROVED]
Here |z| ≥ ρ/2, so |z|⁻¹ ≤ 2/ρ. By (T1) every y satisfies d(z) ≥ d(x)/2 (case A) or d(y) ≥ d(x)/2 =: D (case B).
- Case A: √(1+d(x)) e^{−a d(z)/2} ≤ √(1+d(x)) e^{−a d(x)/4} ≤ 1 by (T3). Then T4a integrated over 0 < r < ρ/2 gives ∫W(y)⁻² ≤ π²√ρ.
- Case B: e^{−·} ≤ 1. By T4b, √(1+d(x))·∫_{d(y)≥D} W(y)⁻² ≤ √(1+2D)·min(1, D^{−1/2})·π²√ρ ≤ √3·π²√ρ.
- Total: K_I ≤ √(1+ρ)·(2/ρ)·(1+√3)π²√ρ = 2π²(1+√3)√(1+1/ρ) ≤ 53.93·√(1+1/R). This is 54.06 at R = 200.
- Note: the bound does not use |y| ≥ R. It holds for any data in |y| ≤ ρ/2, including data inside R.

## 2. Region II: ρ/2 < |y| ≤ ρ [PROVED]
By (T1), W(x) ≤ √(1+ρ)√(1+d(y))√(1+d(z)). Then:
- W(y)⁻²√(1+d(y)) ≤ (1+|y|)⁻¹ ≤ 2/(1+ρ).
- √(1+d(z))e^{−ad(z)/2} ≤ e^{−ad(z)/4} by (T3).
- |z| ≤ 2ρ, and (T2) with b = a/4, L = 2ρ gives the rest.
So K_II ≤ √(1+ρ)·(2/(1+ρ))·2π√(4πρ/a) ≤ 4π√(4π/a) = 12.60.

## 3. Outer data |y| ≥ ρ, all shells (closes C2 of asm-k0-norm) [PROVED]
Use the same factorization as §2 on the shells 2^jρ ≤ |y| < 2^{j+1}ρ.
- On shell j: 1+|y| ≥ 2^{j−1}(1+ρ) for ρ ≥ 1, and |z| < 2^{j+2}ρ.
- Shell j contributes ≤ 2^{1−j}(1+ρ)^{−1/2}·2π√(2^{j+3}πρ/a) ≤ 4π√(8π/a)·2^{−j/2}.
- Summing over j: K_out ≤ 4π√(8π/a)/(1−2^{−1/2}) = 60.84.
This complements ASM_K0N §4. The near-shell constant there, 18.63, is sharper on 1 ≤ |y|/ρ < 2. The constant here covers all shells.

## 4. Result [PROVED, explicit]
For every |x| = ρ ≥ R ≥ 1:
- Inner and wake data (R ≤ |y| ≤ |x|): W(x)|ω(x)| ≤ C_Φ(K_I+K_II)·G ≤ 18.195·66.66·G = 1212.9·G at R = 200.
- All exterior data |y| ≥ R: W(x)|ω(x)| ≤ 18.195·(66.66+60.84)·G = 2319.9·G, uniformly in ρ ≥ R.
So sup_{|x|≥R} W|ω| ≤ 2320·sup_{|y|≥R} W²|g|. This is a closed explicit whole-exterior constant for the e-row (whole-plane kernel).
- Looseness: C_Φ is about 3.4× loose (ASM_N57). The case A/B overlap is counted twice.
- Sanity quadrature (crude polar grid, seconds; ESTIMATED, not part of the proof). The true K_I+K_II on R ≤ |y| ≤ ρ, at R = 200, is:
  | ρ | φ | K |
  |---|---|---|
  | 400 | 0 | 1.66 |
  | 1000 | 0 | 2.66 |
  | 3000 | 0 | 3.53 |
  | 1000 | 0.1 | 0.76 |
  | 400 | 1.0 | 0.11 |
  This is well below 66.66. It grows slowly along the wake axis, consistent with a bounded limit, but the grid is too crude to tell.
- Consequence for Z₀: the far/inner parts add to the near-shell 338.9. The honest k=0 coupling constant is ≤ 2·2320·2a₁/(1+R) = 46.2·a₁(200). This reinforces "DE into A, not Z₀".

## 5. Not done / caveats
- Whole-plane kernel only. There is no cylinder or DtN correction, which is the same scope as ASM_N57/K0N.
- Under Ŵ (the asm-lip cap), the proof must be redone. d̂ = min(d, h) is still subadditive for d ≥ 0, so T1 survives. But the case-A step uses the exponential e^{−a d(z)} in the unweighted d, and T4 uses the explicit form of d. The redo is NOT checked; OPEN.
- The W²|∇ω| and W|∇ψ| outputs remain as in ASM_K0N §6 (blocked or missing).
