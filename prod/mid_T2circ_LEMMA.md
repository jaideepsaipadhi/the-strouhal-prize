# mid-T2-circulation-alt (mid_T2circ_) -- pure math, nothing run

Setting: uncapped ASM_THEOREM §8.4 option, k!=0 velocity controlled only by W|grad psi_k|, formulation posed on all of D (or annulus + DtN, see §4). nu = 0.04.
Conventions: u = grad^perp psi (total velocity, including the free stream), omega = curl u, Delta u = grad^perp omega, grad^perp f . e_theta = d_r f.

## 1. Negative result: Gamma_k = 0 is NOT implied by the uncapped weights [PROVED]
psi = a log r has W|grad psi| = W|a|/r = O(r^{-1/2}), so it is admissible. It is harmonic, so it adds nothing to the vorticity rows. Linear kernel: for odd k, let v_a be the time-harmonic Oseen solution in D with v_a = 0 on r=1, forced by the multivalued gradient a grad(theta) = a e_theta/r. Far field: v_a ~ (a/(ikOmega)) e_theta/r. Its vorticity is a wall layer that decays exponentially (Re gamma_k > 0). Then curl kills grad(theta), so omega(v_a) solves the homogeneous linearised vorticity row, psi(v_a) satisfies psi = d_r psi = 0 at the wall, and v_a lies in the uncapped X with Gamma_k(inf) = 2 pi a/(ikOmega) != 0.
=> On the uncapped all-D X, DF(xbar) has a (>=)1-dim kernel per odd k (and per sign of k). NK cannot close there, and a zero of F need not be an NS solution (its pressure would carry a theta term). The row is NECESSARY, not optional. [PROVED modulo the existence of v_a, which is standard linear time-harmonic Oseen theory; the exponential decay of omega(v_a) is PLAUSIBLE, cf. MIDDLE_LOG item 733(3)]

## 2. The row [PROVED]
    G_k(x) := nu * \oint_{r=1} d_r omega_k dtheta = 0,   k odd.
Lemma. Let x* be a zero of F plus these rows, with the T2 local regularity up to the wall (mid_T2reg_, unaffected). Then the momentum residual M_k = ikOmega u_k + (omega u^perp)_k + grad(|u|^2/2)_k - nu grad^perp omega_k satisfies curl M_k = F_omega,k = 0 in D, and
    \oint_{r=rho} M_k . tau ds = \oint_{r=1} M_k . tau ds = -nu \oint_{r=1} d_r omega_k dtheta = -G_k   for every rho,
because u = 0 on r=1 for all t kills the ikOmega, convective and Bernoulli terms. Hence M_k = grad p_k with p_k single-valued (de Rham on D, H^1_dR = R) iff G_k = 0.
- Even k (incl. 0): omega_k is odd in x2 (the ASM §2.1 parity is swapped, a typo already flagged), so d_r omega_k is odd and G_k = 0 automatically. There is no row for even k.
- The row uses ONLY the wall trace. It needs no decay rate, no sigma, and no Gamma limit => T2 is independent of the sigma>0 choice.
- Corollary [PLAUSIBLE]: integrating the vorticity row over A_rho gives ikOmega Gamma_k(rho) = G_k + (flux through r=rho). Gamma_k(1)=0 by no-slip. If the fluxes vanish as rho->inf (needs decay beyond W^2|grad omega_k|; true under the exponential wake decay of §8.4), then G_k = 0 <=> Gamma_k(inf) = 0.

## 3. Weight and NK bookkeeping [PROVED]
- The row is linear and bounded: |G_k(h)| <= 2 pi nu sup_{r=1}|grad omega_k| <= 2 pi nu b_k (W, W_grad >= 1 at the wall).
- Y-component: ||(g_k)|| = sum_{k odd} rho^{|k|} mu |g_k| with **mu = 1/(2 pi nu) = 3.979** (nu = 0.04). Then ||G||_{X->Y} <= 1, and it adds 0 to Z2 (linear), so Lip(DF) <= 1 and Z2 = ||A|| are unchanged. Equivalent: impose sum_k rho^{|k|} |\oint d_r omega_k| directly with unit weight and rescale.
- Squareness: the uncapped operator has index +1 per odd k (the kernel in §1) [PLAUSIBLE, index count]. So add the row with NO new column. In the finite block, either include the log mode chi(r) log r in the psi_k basis and add the row, or keep the basis log-free (capped) and drop the row. Do not add a row without the matching basis direction, or the finite matrix goes non-square.

## 4. Annulus + DtN formulation
If the exterior is closed by an exact time-harmonic DtN built from the exterior solution with a SINGLE-VALUED pressure, the log mode is excluded by the closure. Then c_k = 0 is inherited from the exterior and no row is needed. That holds only if the DtN encodes this (see flag H0 in MIDDLE_LOG / the 1514 referee). Using G_k explicitly makes T2 closure-independent at a cost of one row per odd k.

What remains: the existence and decay of v_a written out (it only sharpens §1, and the row is valid regardless); the index +1 claim; the forward team's choice of the log-mode basis direction for the finite block.
