# 679 — Inner monodromy on the true disc r ≤ 12: clean spectrum, but no phase mode; the r = 12 closure changes the physics

Core: make_basis(6, 8) on [1, 12] (n = 37), |m| ≤ 48, N = 3,589. Closure at r = 12: gal_bc free-Oseen DtN frozen at k = 1,
as in 677. Crank–Nicolson, 128 steps per period (~2 h).
Floquet multipliers:
| μ | |μ| | |1 − μ| |
|---|---|---|
| 0.952 ± 0.338i | 1.01 | 0.34 |
| 0.157 ± 0.228i | 0.28 | 0.87 |
| −0.038 ± 0.106i | 0.11 | 1.04 |
| all others | < 0.03 | ≈ 1 |
(The conjugate pairing is clean on this domain. On the [1, 100] hybrid of 677 it was not: another sign that model was off.)

## Reading
- Everything except one pair is strongly damped within a period: transport through r ≤ 12 is fast. The |μ| ≈ 0.83 ring
  and the 0.905 mode of 677 were artefacts of the hybrid [1, 100] model (678).
- **There is no multiplier at 1.** The orbit's ∂ₜu is not a solution of this truncated linear problem, because the
  free-Oseen closure at r = 12 is grossly wrong there: the wake crosses r = 12 with a centre-line deficit ~0.5, and
  651 already found a 17–37% closure defect at r = 48. The pair at |μ| ≈ 1.01 is the truncated problem's own
  near-marginal global mode. It is phase-rotated (arg μ ≈ 0.34 rad) relative to the true orbit.
- **So the near-body spectrum is closure-sensitive at R = 12.** The inner block's b is set by how the outside is
  represented. Lemma G gluing at r = 12 needs the feedback across the cut to be small, and it is not: the cut runs
  through the absolutely/convectively unstable near wake, which is the 648–649 situation, now near the body.
- Consequence for 674's reduction: the inner certificate must contain the near wake jointly. Disc r ≤ 12 plus the strip
  to x ≈ 60 must be ONE linear object, not two glued blocks. Lemma G is valid only at a cut where the feedback is
  small (x ≳ 100–200, 657/662).

## Size of the joint inner object (dense monodromy)
Polar disc (3.6e3) + Cartesian strip [12, 60] × [−6, 6]: at h = 0.25, 9.2e3; at h = 0.5, 2.3e3.
Dense period map at ~6e3 (h = 0.5 strip): ~3× the per-step cost of this run, ~6 h. At h = 0.25 (~1.3e4): ~20 h, 1.3 GB.
The time-domain coupled model already exists (couple_abc: disc + strip with W base); it would need a reduced disc
(r ≤ 12–20) and a dense-propagation driver.
