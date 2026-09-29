# Convention note (DRAFT for ratification by the FORWARD and ASSEMBLY teams): the r^2 omega row

From the middle team, item mid-r2-omega-row. Proof: MID_R2_OMEGA_ROW.md.

PROPOSED CONVENTION:
1. F_om := r^2 x (physical vorticity equation) = e^{2xi}[d_t om + U.grad om] - nu Delta_{xi theta} om (plus the perturbation terms, likewise times r^2). This applies on ALL rows, both the Galerkin P rows and the tail Q rows.
2. Row multipliers (Lemma T2 clearing): M_om = Th^3 and M_psi = Th^3. BC, DtN, drag, phase and amplitude rows: M = 1. Th is NOT folded into F_om.
3. The psi row stays Delta_{xi theta} psi + e^{2xi} om = 0 (no change).
4. Q-row data norm on the omega row: the dual norm ||h||_{T'_b} = sup <h, psi>_{dxi dtheta}/||grad v||, which equals the physical H^{-1} norm of r^{-2} h. If a coordinate norm is used, it must carry the weight e^{xi}; the bound is Th_max^{1/2} ||e^{xi} h||_{L2(dxi dphi)}/(n0 sqrt(n0^2-4)).

EFFECTS (all PROVED in MID_R2_OMEGA_ROW.md):
- d, mu, Y0, Y0^T, tau_T, tau_Q, C_f: UNCHANGED (factor exactly 1).
- A^#, B^# and the finite certificate: numerically IDENTICAL, since e^{2xi} simply moves from M into F. Forward-team files need no change IF they already apply e^{2xi} Th^3 to the old omega row. If a code instead defines the omega row with the r^2 already in (log-polar form), it already follows this convention: check which of the two it does.
- c^#, the Q-residual and Q-Lip: unchanged in T'_b.
- ||PMQ|| / ||S||: the R^2 factor in iota_xi disappears (Z2 only).
- E_st: unchanged. E_ts: only its omega-row coordinate form changes (item 4).

To ratify: FORWARD confirms item 2 against the residual/certificate code (which row weight is applied). ASSEMBLY adopts item 4 as the Y-norm on Q omega rows in ASM_THEOREM N5.4/N5.5.
Standing direction: computation is handed over only when we are absolutely sure, with referee agreement, that the small run closes the gap.
