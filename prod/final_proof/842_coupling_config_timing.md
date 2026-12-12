# 842 — Step 1 of 841's order: production coupling configuration and cost

**Production closure loop (round 4, docs 714–719)** is couple3.sh in three stages: prep (couple.py), W (w_s3.py in a fresh process), post (couple.py) → g.npz. The env (/tmp/cplW176d/wenv.json, the round on /tmp/R48M176d/orbit.npz) is W48_1's recipe:
- discretisation: HMODE c, HD 1, KW 6, ND/NDL 20, NE 40, EM 8;
- solver: NPIC 8, RELAX 0.4, STREET_NK 1, LU32 1, SIGN 10, RHS 42,45,48;
- geometry: X0 36, XN 44 (nudging zone), XE 36,…,2000;
- coupling: Ω = 0.383158623, NUDGE = nudge.npz.

The closure used by the orbit is Anderson-mixed (718): g₄ = (1 − α)W₃ + αW₂ per row family.

**Cost of one evaluation of x ↦ g(x)** on this box (file timestamps): prep and nudging about 41 min to W start, W about 1 min of the visible span plus its outer passes, post about 8 min. In total **≈ 50 min per coupling evaluation**.

Consequences for Γ = ∂g/∂x:
- **Forward Γv by central FD** = 2 evaluations ≈ 100 min. Enough for a reference check and for occasional Newton–Krylov steps on the coupled fixed point. Not enough for GKL, which needs about 10–30 products.
- W is itself an outer fixed point (NPIC Picard passes with relaxation 0.4 over mean, street and Biot–Savart). Its tangent is δW = (I − G_W)⁻¹ G_d δd at the converged state. So the tangent exterior is a linear solve with the same block structure (mean Newton J, street blocks, Reynolds-stress and BS couplings), and Γᵀ is the transpose of that solve. This is the 841 build.
- Most of the 50 min is prep: sampling gal on W's nudging nodes, plus vorticity quadrature for BS on 240 × 512 points. Both are explicit linear maps of x, so in the tangent they are cheap matvecs and their transposes are explicit.

**Order from here.**
1. A tangent-W prototype at a small W size (ND 8, NE 16, KW 2), with a dot test against FD of w_s3 at the same size.
2. Then the prep/post transposes.
3. Then production.
