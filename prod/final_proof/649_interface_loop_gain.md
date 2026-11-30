# 649 — Interface: norm-product loop gain is ≫ 1; the interface needs a joint certificate

## Far vorticity → velocity in the disc region
(a) Pure kernel bound (bsfar.py): for ω supported on x ≥ 100, sup|u(p)| ≤ ‖Wω‖_{L²}·‖K(p,·)/W‖_{L²}, which is
0.008 (p at x=0), 0.012 (x=50), 0.015 (x=70) per unit ‖Wω‖. Finite (1/W² is integrable against |p−q|⁻²).
(b) Through the far-field solve (fb.py, box [60,1000], k=1, PH+WB): forcing f ↦ u at probes x ∈ [20,58],
|y| ≤ 10: ℓ²-norm 1.67, worst pointwise |u| ≈ 0.17 per unit ‖Wf‖. This is dominated by vorticity just past the
cut, responding locally (O(1) amplification, not the 160 long-wave one).

## Loop gain by norm products
Disc-side production P_D = u·∇Ω_D on x < 60: |∇Ω_D| ~ d/b² ~ 0.05 at x ~ 40, over a wake patch of area ~200.
So ‖P_D BS L_F⁻¹‖ ~ 0.17·0.05·√200 ≈ 0.12. Times ‖L_D⁻¹‖ ~ 160 and C_FD = O(1) (the outflowing wake is the far
box's inflow) gives g ~ 20. **The norm-product loop gain is ≫ 1**, at x=60 just as at x=100 (648).
This does not mean the coupled problem is ill-conditioned: the cut separates a continuous wake, and the product
of norms charges the near-cut local coupling at its worst on both sides independently. But it does mean that
**no a-posteriori Schur/Neumann bound from separately certified blocks can close the interface.**

## What closes it
A joint certificate of the coupled operator across the cut. Options:
1. **One harmonic-resolvent certificate from the cylinder to x = 1000**, per harmonic, with the cylinder wall,
   and the street coupling between harmonics (≤1% in the far field but O(1) near the body) put into Z₁. That
   abandons the period-map/Floquet disc block for the linear bound b. It is a big architectural change; the near-body
   harmonic coupling is not small, so it is probably not viable as is.
2. **Disc block extended into the far box's coordinates**: the period-map disc block (time domain) on x < X_c, the
   far field (harmonic-wise) on x > X_c, and the coupling certified through the period map's own outflow closure g
   (419/520). Then the far field enters the disc block only as the closure operator g — its accuracy is exactly the
   object 606/608 track (F_A ≈ 4e-5 mismatch). In that architecture the far-field resolvent bound enters b only
   through ‖g‖'s rigorous version, NOT additively. That is the architecture the budget of 621 implicitly assumed
   ("max(disc, exterior) up to coupling").
3. A Schwarz iteration with a certified contraction on the overlap: needs the overlap to be where |∇Ω| is
   small (x ≳ 300, d/b² ≲ 3e-3), i.e. the disc block run out to x ≈ 300. Expensive on the disc side.

Recommendation: option 2. The concrete next object is a rigorous bound for the outflow closure g as a map from
disc outflow data to the far-field response and back, using the certified far-field block (≤160.5 on [60,1000]).
