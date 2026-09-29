# C1c referee notes

## Referee (2026-09-25)
Verdict: CERTIFIED_WITH_PATCHES. The tail block does NOT close; that is the certified finding, not a defect.

Reran spec_tail.py: 11.5 s CPU. Every number in C1c.md reproduces exactly.

Math checked by hand:
- Lemma T arithmetic: Y0 = 1.381·sqrt(3.41/0.04) + 6.82 = 19.57; k0_min = 52; at k0 = 35 the margin is −6.18.
- Phi-Poincare: phi is the computational (Fourier) angle and theta the physical one (spec_ops.py line 5). For |m| > M, ∫psi² dtheta ≤ Θmax²/(M+1)² ∫psi_theta² dtheta, so eps = (2−delta)/(M+1). Correct.
- IBP chain: |∫p psi Δpsi| ≤ sqrt(kappa1 J)·‖om‖, and |∫p' psi psi_xi| ≤ beta·epsbar·J. This gives J ≤ kappa1‖om‖²/(1 − beta·epsbar)². Correct.
- 1/Θ Fourier series: beta·rho^|j| with rho = (1 − sqrt(1−a²))/a. Correct. s(b) is conservative (factor 2).
- Wall strain |S| = |om|/2: correct.
- Row scaling r²Θ: this scaling makes the dxi dphi pairing equal the physical ∫E psi dA. Correct.

Patch: the spec_tail.py docstring runtime said "< 5 s"; corrected to ~11 s CPU.

Open items (unchanged from the builder): B_R, Q_xi, M* ≈ 234, ASM R4, FD-grid strain sups. The item is not usable for Z until these are resolved.
