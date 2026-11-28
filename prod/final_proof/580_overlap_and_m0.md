# 580 — Loop gain is small (0.10); the drift was the disc's last-element vorticity being handed to the strip. With a 2-unit overlap the coupled map reaches 0.57% (with exact m=0 edge data). The m=0 closure is now the only open piece.

## Loop gain (gain.py; c48S, p=10)
Start from the exact Q and run disc → strip → Q1 → disc → strip → Q2.

**|Q2−Q1| / |Q1−Q0| = 0.097.** The gain is small, so the drift of 579 is a one-way error: |Q1 − Qe|/|Qe| = 0.236.
- The strip driven by the exact disc states is accurate over the whole window: 1.4% (gain2.py, with or without EXTBS).
- The disc driven by the exact Q is accurate in the interior, but its **vorticity is 26–33% wrong in the last unit, 47<r<48** (werr.py). It is 1–2% on 45–47 and ≤0.8% inside 45, at all t. The Robin/Oseen boundary row only controls combinations at R, so the boundary-adjacent ω carries the last element's error.

## Fix: the strip owns the annulus
Disc vorticity is handed over only for r ≤ RO − DOV. The strip evolves the annulus itself, and ψ_ind still counts r>RO. With DOV=2, strip(disc(Qe)) has error **1.6%** (down from 24%).

## Coupled results (couple_abc, X1=400, frac weights, DOV=2, 3 sweeps, converged 1e-3)
| m=0 closure | defect r<10 / 20 / 48 | μ |
|---|---|---|
| dtn1 + exact ψ₀(R) data (GBC from phase mode; not a model) | **0.0057 / 0.0041 / 0.0066** | 0.9999 |
| dtn (ψ₀,r pivot) + Kelvin u_θ(R) from strip circulation | 0.091 / 0.052 / 0.033 | 0.9988 |
| + circulation bookkeeping (exact Γ(R,0), outflow at x1) | 0.087 / 0.050 / 0.031 | 0.9992 |
| nesting, dtn with exact u_θ(R) | 0.062 / 0.037 / 0.025 | 0.9982 |
| + Oseen row B on the m=0 vertex test (M0S) | 0.025 / 0.014 / 0.012 | 0.9985 |
| + the Mass boundary term R ψ_tr φ(R) with prescribed ψ_r | ≈1.0 (both signs) | |

With exact m=0 edge data, the coupled disc+strip reproduces the phase mode to 0.57%, essentially the 0.47% nesting floor. **Everything else in the coupled model now works.**

The m=0 formulation with prescribed u_θ(R), i.e. the slope pivot, is worse than prescribing ψ₀(R), i.e. the vertex Dirichlet: 2.5% against 0.5% even with exact data. Adding the "missing" Mass boundary term destroys it, so my weak-form bookkeeping for the slope-pivot m=0 is off somewhere.

Strip circulation also tracks −Γ(R) only to 6% (0.672 vs 0.7165 at t=0, with x1=200 in that check).

## Next
Model ψ₀(R) itself; the vertex-Dirichlet form is the accurate one.
- ψ₀(R) = −∫₁^R Γ(r)/(2πr) dr. This is an identity of the disc state, so it carries no information on its own.
- The information is Kelvin: Γ(R) = −Γ_ext. So the plan is a Picard correction a ← a + κ(Γ_Kelvin − Γ_disc(R)) inside the sweeps, with Γ_Kelvin from the strip bookkeeping.
- Alternatively, find the slope-pivot weak-form error directly.
