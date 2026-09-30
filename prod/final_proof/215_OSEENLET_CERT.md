# 215 — Fast rigorous Oseenlet sup certificate (replaces the slow 195 B&B)

Script: `scripts/cert_oseenlet_fast.py [target]` (python-flint arb, prec 64). Runtime **3.9 s** (2 CPU container, concurrent job).
Claim: **sup_{r≥1, θ} r^{1/2}|u|/D ≤ 1.608232 ≤ 1.65**, u = D[e1 g − ∇ln r/2π − ν∇g], ν = 2/65. Holds for **all r ≥ 1** (not only r ≤ 200).
Status: **CLOSED** (every step analytic or arb-enclosed; see caveats).

## Exact reduction
a = 1/(2ν) = 16.25, z = a r ∈ [a, ∞), c = cos θ, E = e^{−z(1−c)}, k_n = e^z K_n(z). Using g = (a/π) e^{x a} K0(a r), K0′ = −K1:

| quantity | closed form |
|---|---|
| u/D | (a/2π)·( E(k0 + k1 c) − c/z ,  sin θ (E k1 − 1/z) ) |
| r^{1/2}\|u\|/D | C·\|W\|, C = √a/(2π)·√(π/2) |
| W | ( E(p0 + p1 c) − c q ,  sin θ (E p1 − q) ),  p_n = √(2z/π) k_n,  q = √(2/(πz)) |
| target | \|W\| ≤ 1.65/C = 2.0520 (limit value 2 ↔ 1/√(4πν) = 1.608188) |

Checked against the 195 script's `Fpt` at 4 points (agree to 1e-20).

## Bessel enclosure (replaces all K evaluations)
DLMF 10.40.2 with 10.40(ii): for real z>0, ν real, remainder after ℓ terms is bounded by, and has the sign of, the first neglected term when ℓ ≥ ν − ½. With a_1(0) = −1/8, a_2(0) = 9/128, a_1(1) = 3/8, a_2(1) = −15/128:

p0 ∈ [1 − 1/(8z), 1 − 1/(8z) + 9/(128z²)],  p1 ∈ [1 + 3/(8z) − 15/(128z²), 1 + 3/(8z)]   (ℓ = 1, 2; all z ≥ a).

## Variables and regions
v = z^{−1/2} ∈ [0, a^{−1/2}] (v = 0 is r = ∞, included), y = z(1−c) ≥ 0: c = 1 − y v², sin²θ = y v²(2 − y v²), E = e^{−y}.

| region | method | bound on \|W\| |
|---|---|---|
| (i) far wake, v→0, y = O(1) | same B&B box; p_n→1, q→0, W→(2e^{−y},0) | ≤ 2.0001 (sup → 2 as v→0) |
| (ii) off-wake y ≥ 12 | analytic: \|W\| ≤ e^{−12}(p0+2p1) + 2q | 0.3959 |
| (iii) compact y ∈ [0,12], v ∈ [0, a^{−1/2}] | arb interval B&B on elementary expression (no Bessel calls) | ≤ 2.0520; achieved with the initial 32×32 grid, 1024 boxes, no splits |

## Result
| item | value |
|---|---|
| certified upper bound | **1.608232** (target 1.65; also passes target 1.61) |
| float/arb point lower bound (grid, r ≤ ~1.4e4) | 1.602081 |
| r→∞ on-axis limit 1/√(4πν) | 1.608188 |
| margin to 1.65 | 2.6% |

The certified bound exceeds the true sup (= the r→∞ limit, up to box width) by 4e-5. Derivative/Taylor bounds from the task spec turned out unnecessary: once the Bessel functions are replaced by the DLMF polynomial enclosures, plain interval boxes are already sharp enough.

## Caveats
- The DLMF 10.40(ii) sign/bound statement is cited, not re-proved (standard: Olver, *Asymptotics and Special Functions*, Ch. 7 §13).
- The 195 run (`cert_oseenlet_165.log`) was left running; this result does not depend on it.

## Referee 215
| item | verdict |
|---|---|
| reduction to \|W\| | ✓ re-derived by hand from 193's g = (1/2πν)e^{x/2ν}K₀(r/2ν) = (a/π)E k₀: u_x/D = (a/2π)(E(k₀+k₁c) − c/z), u_y/D = (a/2π)s(Ek₁ − 1/z); E k_n = √(π/2z)E p_n, 1/z = √(π/2z) q ⇒ C = √a/(2π)·√(π/2) = 0.8041, 1.65/C = 2.052 ✓. Matches cert_oseenlet_sup.py `Fpt` |
| DLMF 10.40(ii) enclosures | ✓. Condition ℓ ≥ ν − ½: ν = 0, ℓ = 2 and ν = 1, ℓ = 2 both satisfy; real z > 0. a₂(0) = 9/128, a₂(1) = (3)(−5)/128 = −15/128 ✓; interval directions follow the sign of the first neglected term ✓ |
| r ≥ 1 ⇔ z ≥ a | ✓ (z = ar) |
| θ, r coverage | ✓. y = z(1−c) ∈ [0, 2z]; y ≤ 12 < 2a = 32.5 so every (v, y) box with y ≤ 12 is physical (no c < −1 artefacts); y ≥ 12 handled analytically; v = 0 (r = ∞) included |
| off-wake 0.3959 | ✓: \|W\| ≤ E(p₀+p₁) + q + (Ep₁ + q) ≤ e^{−12}(p₀+2p₁) + 2q, 2q ≤ 2√(2/(πa)) = 0.396 |
| rerun | `python3 cert_oseenlet_fast.py 1.65` → 1.608232, 1024 boxes, 3.9 s user ✓ |
Final: **CLOSED** (sup_{r≥1,θ} r^{1/2}|u|/D ≤ 1.608232), modulo citing Olver Ch. 7 §13 for the enclosure property.
