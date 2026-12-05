# 763 — Clean ẏ; the shift defect sits in the m = 1 exterior boundary data

1. m = 0 convention fixed. In E/Ψ the m = 0 pivot is overwritten by the edge datum A0, so m = 0 is not
   SV-filled. An unconstrained least-squares fit of ψ̇_0 on all nb columns is exact (residual 2e-15), with
   ‖c‖ = 0.062 (against 24 for 762's SV-constrained fit), pivot value 0.0080, u_θ(R) = 0.0024. Saved as /tmp/ydot1.npy.

2. Ψ on the clean ẏ (`psishift.py`, YD=ydot1, KEEP0=1, WSMOOTH=1): ‖Ψẏ‖/‖ẏ‖ = 0.46, cos = 0.18. Per-m cosines
   are 0.13–0.26 for m = 1…10, and against conj(ẏ) 0.13–0.22, so this is not a θ-orientation issue. Ψ does not keep
   the shift. This confirms 760 with a correct test vector.

3. Where it goes wrong: one disc step on ẏ (`dstep.py`), vorticity compared with ẏ(H) from the orbit.
   - With the m = 0 table G set from ẏ's own pivot at t_j and the m ≥ 1 boundary tables Q = 0:

     | region | ‖W_model − ẏ(H)‖/‖ẏ(H)‖ | true change over the step |
     |---|---|---|
     | r < 10 | 8.4 % | 3.5 % |
     | r < 44 | 5.4 % | 4.9 % |

   - Per-m error at r < 10: m=0 7.3 %, **m=1 14.5 %**, m=2 2.1 %, m=3 0.8 %, m=5 0.1 %.
   - With G = 0 as well, m = 0 is 254 % off. So the edge datum matters at first order, and setting it from ẏ fixes it.

   m ≥ 2 step correctly from the interior alone. m = 1 does not: with Q_1 = 0 the step drops the harmonic
   (potential) m = 1 field carried by the exterior. Its velocity advects the strong base vorticity near the
   cylinder, so the error appears at r < 10 within one step. The time shift is therefore decided by the m = 1
   boundary data Q_1(t), i.e. by the exterior's m = 1 response.

4. Why Ψ and the orbit can disagree there. The orbit R48M176 was computed with gal's own exterior closure at R = 48
   (GAL_BC_G = g48_M176, DtN at m = 0, the "closure g₄"). ẏ is the time derivative consistent with that closure. Ψ
   instead produces Q from the strip state plus far/history terms (psi_ind + qfar + qhist). The shift test asks
   whether these two exteriors give the same m = 1 response to the orbit's own motion. They don't: per-m cosines
   ≈ 0.2. The gluing term of Y (1.8e-5, H⁻¹) compares closure fields, not this dynamic m = 1 response.

Next: instrument period_fwd to record the Q table produced on ẏ, and compare Q_1(t) with d/dt of the g48 closure's
m = 1 boundary data along the orbit. If they differ at O(1), the strip/memory exterior and the orbit's closure are
two different exteriors, and either Ψ must be rebuilt on the g48 closure, or the orbit recomputed with the
strip/memory exterior. Both decide what the NK is actually about.
