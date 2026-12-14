# 876 — After the exact inner block: rounding is not the issue; the next defect is the nonlocal pressure-harmonic rows

1. **Rounding test.** With multiplicative noise of 6e-8 added to all four probed blocks at k = 1 (RED_NOISE), the ratio on 875's test vector stays at 3.787 (J₀) and 8.775 (J), identical to the noiseless values. So the complex64 probe storage is **not** what limits the PC. No f64 re-probe is needed.

2. **New worst direction for the exact-inner P** (power iteration in the H¹ metric on J₀, restricted to k = 1; pw1.py). It locks at **346.3** in one step, so the dominant direction is isolated. Its profile (wnorm5.py):
   - v: 92% in r = 1–2, top dofs **0**, 61, 58, 55, … (dof 0 = wall), almost entirely |m| ≤ 3;
   - (I − PJ₀)v: 81% in r = 16–48 (the same downstream transport).

3. **Cause.** Gal's test functions for the dofs carrying pressure harmonics (π = p_a(r/R)^|m| + p_b r^−|m|, columns 0–3 at the wall and 61–66) are **nonlocal in r**. A column anywhere in the domain contributes to those rows. The radially coloured probing (858, 875) attributes each output row only to the probe column whose radial neighbourhood contains the row's dof, so it drops these long-range entries. The B-based (J.block) blocks keep them, but with the m-truncation. Either way the PC is inexact on wall low-m directions. The mean-flow Oseen transport then amplifies that to O(10²–10³) in the far wake.

## Fix
Obtain the pressure-harmonic **rows** exactly, by transposes instead of probes:
  row_i = red(Jᵀ full(e_i)) for each reduced residual coordinate i whose dof ∈ {0–3, 61–66}.
Using jt.jacT (837) at the mean base, one transpose gives a whole row over all columns. Count: about 10 dofs × (inner 193 or outer ~60–110 reduced columns) × (re, im) ≈ 2–3k transposes at about 5 s each, so **3–4 h** for one harmonic set (the rows are affine in k like the rest). Then overwrite those rows in A11/A12 (inner) and A21/A22 (outer) before factoring.

Disk: the bm = 8 all-k PC files (pcsave64/band64, 4.9 GB) were deleted to make room. They will be rebuilt with exact blocks. 7 GB are free now.
