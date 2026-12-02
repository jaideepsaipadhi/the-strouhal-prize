# 701 — SDC off-node defect, first look: the naive (M⁻¹-form, coefficient-norm) defect is O(1) and meaningless; the defect has to be measured in the weak form

Setup: libdisc (disc_F = Fexp + Fimp, disc_nodes, disc_tau, disc_setK), tdefect.py. Lobatto nodes τ = (0, ½, 1).
The collocation polynomial is p(s) = y₀ + H Σ_j F_j ∫₀^s ℓ_j (degree 3; p′ interpolates F at the nodes). The first attempt used the
degree-2 interpolant of the node values, which is wrong.

| quantity (smooth phase-mode start) | step 8 | step 16 | step 30 |
|---|---|---|---|
| ‖p′ − F(p)‖/‖p‖ off-node, s = 0.25 / 0.75 | 3.0 / 3.0 | 9.0 / 10 | 24 / 23 |
| same at the node s = ½ | 2.7e-2 | 2.8e-2 | 1.0e-3 |
| share in m ≤ 4 | ~100% | ~100% | ~100% |
| change with sweeps K = 3 → 6 → 12 | none | none | none |

Reading:
- The sweeps are converged, yet the node residual is not ~0. So Fexp + Fimp, read as the ODE y′ = F(y), is not exactly
  what the SDC nodes satisfy at the constrained rows. The pivot/fill rows, the Oseen row-B terms in the mass operator
  inside implicit(), and the Sherman–Morrison corrections make the disc system a DAE-like weak form,
  M(y)ẏ + K(t)y = 0 with boundary terms on both sides, not an explicit ODE.
- The O(1)–O(20) off-node values sit in m ≤ 4 and come from stiff boundary-row dynamics (Oseen row B carries
  R/(2ν) = 600). In coefficient norm they are not a temporal error indicator.

Consequence for 700: η cannot be read off this way. The defect for the validated bound must be the **weak-form residual**
r(s) = M p′(s) + K(s) p(s) (mass and stiffness applied, boundary terms included), measured in the V′ norm dual to the
energy norm in which M₀ is proved. Next: expose a mass-form residual from libdisc (bmatvec with Mb/Ab plus the
OSEEN/ABC boundary terms exactly as implicit() assembles them), and redo the table.
