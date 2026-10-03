# 333: Oseen far-field subtraction before the k0 band fit (answers 331/332: swinging x_v, M0 = ∞)

## (1) What group A's unknown actually is
Group A does **not** pose Theorem A on the raw deficit. A_ROUND4 l.6–8:
> "Split the exterior k=0 solution as f = f0 + f1: f0 is the free e1-Oseen solution of the data, using the EXACT Oseen kernel ... never enters H. f1 solves the OU far-wake problem ... handled in H."

205 (a′): "f₀ = **exact** Oseen extension of the trace ... ≡ 0 by construction". The centre is f₀[τ̄], and (f₂, k₁) is the Theorem-A unknown.

The A1 border carries the constant-flux part separately. A_ROUND4 l.538–539, 565: "M_1-line ... is exactly a point source (Q/2π)∇log|z−x_e| ... the potential part of the Oseenlet ... not in H ... ROUTED ... amplitude = A1 border unknown Q". The potential/vortical split u = u^ω + ∇φ is at l.1590–1597.

Initial data (l.578): k(τ₀) = −ε₀T̃φ(τ₀), "Gaussian by construction", so "C_tr never meets algebraic tails". The data sups S_w and S_u are needed only on |η| ≲ 8.

**Consequence.** The subtraction in the definition is the full exact-Oseen extension f₀, not a closed-form Oseenlet plus dipole. Its algebraic part (the source Q, the dipole, and higher multipoles) is removed by definition. Lemma K0's M0 must therefore be measured on the remainder, never on the raw deficit.

## (2) Implementation: `a327/trace327_k0.py` (default ON, `--no-ffsub` turns it off)
- Closed-form leading part of f₀ on the ring r = R0: f_ff = √x·[−(Q/2π)x/r² − μ(x²−y²)/r⁴].
- U = 1 and d = 2 (Re 65 with ν = 2/65), so Q = Cd = 1.36977. Env: FF_CD, FF_Q.
- μ is fitted on the outer band |η| ∈ FF_OUT = [9, 14]. FF_FITQ=1 also refits Q.
- The Gaussian part of the Oseenlet is the A·h family and stays in the core fit.
- New outputs: `k0.ffsub` = {Q, μ}; per band, `sup_band`, `sup_beyond` and `sup_by` (= sup|f e^{η²/4}|/A); a `333` log line.

## (3) Synthetic test
Setup: x_v 6.41, a₄ 0.03, a₆ −0.01, far field Q = Cd and μ = 40, R 300.

| run | ETA 8 / 10 / 12 x_v | band x_v at η_c 5 / 6 / 7 |
|---|---|---|
| raw (`--no-ffsub`) | −119 / −249 / crash (ξ < −1) | — |
| subtracted | 6.414 / 6.413 / 6.407 | 6.410 / 6.410 / 6.410, rel_band 0 |
| true Q off by 1%, Q fixed | — | 6.418 (μ absorbs it) |

The subtraction alone reproduces the pod's swinging-x_v symptom and removes it.

## Two findings: M0 is still not measurable as defined
1. **The rate-1/4 sup is numerically meaningless beyond η ≈ 8.**
   - The factor e^{η²/4} is 2e21 at η = 14, so any residual ε gives M0 ~ ε·e^{η²/4}.
   - Even with an exact, noise-free subtraction, float round-off gives sup_by 15.9 at η = 8, 174 at 10, 1.6e7 at 12 and 7e12 at 14.
   - With the Q error at 1%, the value at η = 10 becomes 2.2e4.
   - So (D) cannot be verified pointwise past η ≈ 8. Use 332 option (b): a band sup plus an L¹/Mehler bound. Alternatively, an analytic far-field bound for the remainder of the exact Oseen extension.
2. **Lemma K0 at λ = 1/4 fails even for the exact heat family when x_v > 0.**
   - A·h_{1+ξ}·e^{η²/4}/A = t^{−1/2}e^{ξη²/(4t)}, which tends to ∞.
   - Fix: run the lemma with the shifted Gaussian G_{1+ξ}, i.e. λ = 1/(4(1+ξ)) = 0.2448 at x_v 6.41. The OU reduction is the same after rescaling τ.
   - The arb share per unit K is 4.46e-3 / 5.52e-4 / 4.80e-5 at η_c 5 / 6 / 7, compared with 3.86e-3 / 4.51e-4 / 3.67e-5 at λ = 1/4. The budget is essentially unchanged.
   - On the band, sup_band is 1.57 at η_c 6, so M0 = O(1) there.

## Pod
See the report for the command. Read the `333 FFSUB` (Q, μ) and `333 eta_c` lines. If μ comes out O(R0) and sup_by(8) is O(1–10), the far-field explanation is confirmed.
