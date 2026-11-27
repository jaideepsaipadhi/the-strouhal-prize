# 551 — Option 1 of 550 tested, and the metric corrected to the NK norm (velocity). In velocity norm the separation error is 18–76%: the global (no-slip) part carries most of a column's velocity. Probing is not viable without attributing that part to columns, so the deterministic route is direct columns.

## Increments (wall7.py)
The vorticity increment δ = ω(Φψ_i) − ω(ψ_i) has |δ|/|ω(ψ_i)| ≈ 1.8, and 99% of it lies outside the footprint. Diagnosis (dbg): in ψ the step is
benign (correlation 0.985 between input and output coefficients), but in vorticity the correlation is −0.90. The vorticity L² norm is dominated by the
**thin wall layer**, which the step reshapes (the static Poisson sheet becomes a diffusive Stokes layer, of opposite sign in the bulk of its L²).
**So all vorticity-L² separation numbers in 547–550 were dominated by wall-layer content and are not the relevant metric.**

## The NK metric: velocity L² (G-norm) (wall8.py)
Separate in vorticity as before (global fit, then footprint mask), invert each column by Galerkin Poisson (which re-adds slaving), and compare with
the single run in the G-norm.

| colour 0 | r | velocity-norm separation error |
|---|---|---|
| col 110 | 2.5 | 0.18 |
| col 876 | 18.4 | 0.25 |
| col 1442 | 43.9 | 0.76 |

The fitted global part, which is subtracted and thrown away, carries a large share of each column's **velocity**. It is the wall sheet's induced
flow, the m ≤ 2 outer response and the BS far field. It cannot be thrown away: it must be **attributed** to the columns.

## What attribution would need
The global coefficients of a colour probe are Σ_i f(local_i), with f the linear functional (moments) mapping a column's local vorticity to its global
response, rank ≤ 4 per m ≤ 12 (549). Learn f by regressing the 100 global coefficients on local multipole moments over a training set. Then give each
column its f(local_i)·Bm. **This is a further research step with no guarantee of reaching ε_seg ≲ 1e-4 (550).** Accumulation over 82 segments is still the binding constraint.

## Verdict
After 541–551, short-segment probing is blocked by the no-slip wall's global coupling plus error accumulation. **Deterministic route: direct
half-period columns.**
- Band 1529 (546), or the r ≤ 10 near part (445) plus the wake strip.
- Each column is a half-period integ7c run. Several probes per call share the setup, and each probe is an independent single column, so there is no
  separation issue.
- **Cost:** ≈ 23 s per half period at nb = 177 (H = 0.2, M4K4, 47 s per period), so 1529 × 23 s ≈ **10 h**. About 2× on the refined basis (≈ 20 h).
  Embarrassingly parallel: 2 cores here, ≈ 5–10 h.
- Output: a dense 1529 × 1529 band block plus buffer rows, then the 541 algebra (b, Φ*, Γ, Γ*, leak, Z₂) in minutes.
- **The runs exceed what this session can keep alive unattended** (background jobs are stopped a few minutes after a reply). They need to be
  launched where a multi-hour job survives.

## Smaller deterministic reductions still available
- **Symmetry:** K = RΦ_{T/2} (540) is already used.
- **Only the slow part needs high accuracy.** Columns far from the slow subspace contribute to b only through ‖(I − M)⁻¹‖ on the complement, which
  is ≤ 1/(1 − q) once ‖M_c‖ ≤ q is shown. q can be bounded from a subset of columns plus Lemma B decay. This is not yet worked out.
