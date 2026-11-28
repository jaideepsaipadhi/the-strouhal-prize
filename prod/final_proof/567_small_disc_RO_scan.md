# 567 — Small-disc RO scan under the true closure (566): the error decays exponentially; RO=24 is good to 4e-4 over a half period

Setup: exports from the production orbit basis (R48M176: GAL_R=48, size 6,10,176,10,G8:2:24:3,Z8.0:96; match.py confirms that c36 is
reproduced bit-for-bit). The meshes are nested, with elements identical on r<RO. Each run uses integ9c with CVEC dtn, the same smooth data (supported r<7), H=0.1, M3K3, MM=160, T/2.

| RO | 16 | 20 | 24 | 30 | 36 |
|---|---|---|---|---|---|
| ‖u(T/2)‖ (RO48: 7.5056) | 7.4934 | 7.5031 | 7.5051 | 7.5056 | 7.5055 |
| velocity difference vs RO48, r<12 | 9.5e-3 | 1.9e-3 | 3.7e-4 | 3.6e-5 | 5.7e-5 |

- From 16 to 24 the difference drops by ×5 per ΔRO=4, i.e. ≈ e^{−0.40·RO}. It is not algebraic, so 560's RO^{−0.6} came from the bug.
- It is 88–90% m=0. That is the expected residual: the vorticity that has crossed RO within the window carries circulation Γ_out, and the homogeneous condition u_θ(RO)=0 ignores it.
  The exact condition is u_θ(RO) = −Γ_out(t)/(2πRO). This is a single scalar per step, and the strip coupling (couple_lin.py) computes it.
- At 30–36 the floor is ~5e-5, which is the discretisation and time-step level.

Cost: per-m dofs are 105 (RO24), 145 (RO36), 177 (RO48). The half-period wall time is about 0.55× that of RO48 at RO24, measured under 4-way contention.

Next: impose the affine m=0 condition u_θ(RO)=g(t), with g fed from the strip's circulation. That should remove the m=0 residual and allow RO≈20 with near-RO48 accuracy. After that, rerun the Γ/Z₁ inputs (547–552) under CVEC.
