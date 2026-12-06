# 789 — Where the phase is sensitive: E's left phase vector sits at the disc/exterior interface, in m = 1, 2

Y part of E's left vector for 0.9574 (744), unpacked into the libdisc basis:
- m content (share of coefficient norm): m=0 0.007, **m=1 0.32, m=2 0.37**, m=3 0.13, m=4–8 ≤ 0.04 each;
- radial location of its ψ-profile: r ∈ [1, 35) carries ≤ 1 % per band; **r ∈ [35, 48] carries essentially all of it**.

Caveat. A left vector is a dual object: it acts on residuals through the test functions, so its raw coefficient
profile is not a physical field. The physical sensitivity field is M⁻¹w (M = the disc mass matrix). Coefficient
localisation at the outer elements still says the functional reads the residual through the outermost basis
functions, i.e. at the gluing interface. Combined with 784's block structure (full left vector: Y 1.00, records
≤ 1e-2), the phase is controlled by what the disc sees at its boundary in m = 1, 2: the exterior data channel
(row-A Q tables) and the Kelvin/m=0 edge. This matches 581–584's hypersensitivity and 776–777's finding that
the phase mode's defect lives in the edge datum.

Consequence for 788b's scalar w_E·r. The near-body disc residual (2.0e-5 of 742's Y) is nearly invisible to the
phase functional. What it sees is the interface residual: 742's gluing term (1.8e-5) and the part of the strip
residual that reaches the disc through Q in m = 1, 2. So the split-norm check reduces to
  |w_{E,Y}·r_glue| ≲ γ_E · Y₀ · ‖w‖*,
with r_glue the gluing residual (glue3.py, at the overlap), projected onto m = 1, 2 near r = 40–48. That is a
much smaller computation than the full space–time pairing of 788b: one gluing-residual evaluation, no adjoint
period.

## 789b — Correction: the physical sensitivity field M⁻¹w is also concentrated at the body
Solving with the disc mass matrix per m (pivot-reduced, the energy block of c48U), the physical field x = M⁻¹w_Y
has, by radial band (norm shares; bands overlap in square, so shares do not sum to 1):

| r band | velocity share | vorticity share |
|---|---|---|
| [1, 2) | 0.43 | **0.94** |
| [2, 5) | 0.38 | 0.011 |
| [5, 10) | 0.17 | 0.002 |
| [10, 35) | ≤ 0.13 | ≤ 0.002 |
| [35, 44) | 0.05 | 0.001 |
| [44, 48] | **0.78** | **0.33** |

So the period-sensitivity field has two lobes:
- a near-body vorticity lobe at r < 2, the classical wavemaker region of the cylinder wake (Giannetti–Luchini);
- an edge lobe at r ≈ 44–48, the boundary-data channel of 789.

The raw-coefficient picture of 789 saw only the edge lobe, because a dual vector's coefficients are dominated by
the outermost test functions. 789's reduction "only the gluing residual matters" is **withdrawn**. The phase
check must pair the sensitivity field with **both** the near-body disc residual (742: 2.0e-5, which yest48h shows
is concentrated near the wall) and the interface residual. That is 788b's full space–time pairing again. The
saving that survives: only two radial windows, r < 5 and r > 40, need the residual evaluated, since the field is
< 1 % elsewhere.
