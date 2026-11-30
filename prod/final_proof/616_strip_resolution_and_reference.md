# 616 — Strip resolution SH 0.25 → 0.125: defect 3.75% → 3.37% (η=0.02 weighted: 6.05% → 5.31%). Resolution is not the main source either. Half of what remains is upstream, where neither the strip nor the far wake acts, which raises a question about the reference itself.

| variant (all DIP=−1) | G defect | η=0.01 | η=0.02 | η=0.03 | upstream / wake share (outer) |
|---|---|---|---|---|---|
| SH=0.25 (615) | 3.75% | 4.15% | 6.05% | 9.28% | 50% / 44% |
| **SH=0.125** | **3.37%** | 3.69% | **5.31%** | 8.09% | 48% / 46% |

The radial and m structure are unchanged: 51% of the defect at 30–44 and 28% at 44–48, local relative defect 3.4% and 6.9%; m=3–8 carries 36%.

## The upstream half is not a coupling-model error in the usual sense
Upstream (|θ| > 90°, r = 30–48) the flow is irrotational, so the strip, the conveyor and the history only enter through the induced potential. Three far-wake fixes changed the upstream defect only modestly (the dipole, X1, and SH; MF=0 makes everything worse). What is left there is set by the **disc's own exterior closure**: row A (Laplace DtN plus q_m) and row B (Oseen DtN).

The phase test asks whether Ψ_coupled(∂ₜx̄) = ∂ₜx̄, where x̄ is the **gal** orbit. gal closes r = R with its own rows A/B plus the 419 boundary defect g, computed self-consistently against W. The coupled model replaces g by live strip/conveyor/history induction. So x̄ is not exactly an orbit of the coupled model, and **the 3.4% includes the gal-vs-coupled closure mismatch, not only the coupled model's error against true Navier–Stokes.** Upstream is exactly where the two closures differ most: g is fitted to W's far field, while the coupled model's upstream potential comes from a truncated wake representation.

## What this means for the certificate
The Z₁ term the certificate needs is ‖DΦ_model − DΦ_true‖. The phase test is only a proxy, and it mixes in the closure mismatch. Two ways forward:
1. **Use g in the coupled model's upstream sector.** Take the upstream part of rows A/B from gal's g-linearization (dg/dx), since 527 has the R=48 closure mismatch at 4e-5. Keep the live strip only in the wake sector. This aligns the coupled model with the orbit's own closure where the strip does nothing.
2. **Settle the truth on a larger disc.** Run the phase test with RO=96 (the true field is nearly closure-independent at r = 30–48). This tells which closure is right upstream. It costs about 4× per Ψ application.

Option 1 is the principled one. The certificate's operator should linearize the same closure the orbit satisfies, with the closure error charged once through 527's 4e-5.
