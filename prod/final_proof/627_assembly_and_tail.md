# 627 — Assembly error closed (‖ΔB‖₂ ≤ 2e-11); base-wake model mismatch costs about ×1.2; the tail beyond x = 1000 has ‖T‖ ≈ 0.09. A memory wall (7 GB) blocks certifying [100, 2000] in one factorization, so the tail needs a decomposition argument.

## (1) Assembly error — CLOSED
‖ΔB_w‖₂ ≤ 8ε·√(‖|B_w|‖₁‖|B_w|‖_∞), taking ≤ 8 relative roundings per entry (generous):

| k | ‖\|B_w\|‖₁ ≈ ‖\|B_w\|‖_∞ | ‖ΔB‖₂ ≤ | certified s (626) |
|---|---|---|---|
| 1 | 8.9e3 | 7.9e-12 | 6.28e-3 |
| 2–4 | 2.0e4 | 1.8e-11 | 2.8e-2 to 1.6e-1 |

So s′ ≥ s − ‖ΔB‖ changes nothing at the displayed digits. **The certificates are for the exact discrete operator.**

## (2) Base-flow model: similarity wake vs the orbit's far field
The certified operator linearizes about the calibrated similarity wake, not ū itself. 605 measured a 10–15% deficit mismatch at r = 30–46, decaying downstream. Treat it as δC = production(ū − w_ss). With ‖A₀⁻¹C‖ ≈ 1 (624), ‖𝓛⁻¹δC‖ ≲ 0.15·159/152 ≈ 0.16, so ‖𝓛_true⁻¹‖ ≤ 159/(1 − 0.16) ≈ **190** (k=1).

To make this rigorous, bound ū − w_ss in W·|∇Ω| norm from the orbit. That is a k=0 data quantity which 605's script can evaluate rigorously on the Galerkin coefficients.

## (3) Tail beyond the certified strip
- **Memory wall.** [100, 2000] at dx=2, dy=1, Y=56 (real dim ≈ 4.3e5) is OOM in the LDLᵀ of B*B, whose stencil is wider than B's. The working limit is about 3.9e5.
- **Tail size.** On x ∈ [1000, 2600] (dx=2, dy=1, Y=60): ‖T‖ ≈ 0.094 and ‖T²‖ ≈ 0.009. The wake production is nearly dead there (d ≈ 0.06; Ω_W' ∝ x^{−3/2}).
- **Plan, all standard:**
  - (a) certify ‖𝓛⁻¹‖ separately on [900, 2600] on a coarse grid (b ≥ 12, so dx = 2–3 and dy = 1.5);
  - (b) combine the two strips by an overlapping-Schwarz / block-triangular argument. Information flows downstream, and the upstream influence of the downstream block is only elliptic Biot–Savart through ψ, which is small across a 100-unit overlap;
  - (c) beyond 2600, use the 622 Neumann tail, coupling ≈ 0.8 (< 1).
  - Alternative to (a)–(b): a stretched x-grid (dx 1 → 3), so [100, 2600] fits in one factorization at real dim ≈ 3.5e5. That is simpler to argue: one certificate, no interface lemma.

## Ledger of item 6 (unbounded exterior) after 620–627
| piece | status |
|---|---|
| free Oseen per harmonic (Lemma R) | PROVED |
| k=1..4 discrete far-wake resolvents on [100, 500–1000] | CERTIFIED (626) |
| assembly | CLOSED |
| base-wake mismatch | ×1.2, needs a rigorous data bound |
| tail x > 1000 | numerically ‖T‖ ≈ 0.09; needs a stretched-grid certificate or a decomposition |
| discretization error FD → continuum | OPEN (sensitivity ≈ 10%) |
| k ≥ 5 | Lemma R plus a small wake correction |
| k = 0 | A2 |
| interface to the disc block | OPEN (Schur coupling at x ≈ 100) |
