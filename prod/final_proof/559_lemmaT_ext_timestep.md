# 559 — Lemma T via the exact exterior (DtN) outer condition, which is stable at H = 0.1. Correction to 543: H = 0.2 is unstable over a period.

## Time-step correction (RO = 48, MM = 96, smooth initial data, one period and more)
| H, M, K | outer condition | \|u\| at t ≈ 16.4 | verdict |
|---|---|---|---|
| 0.2, 4, 4 | m0free | 1.6e7 (2e2 at t = 8.4) | **unstable** |
| 0.2, 4, 4 | ext + sponge | 1e18 by t = 33 | **unstable** |
| 0.1, 4, 4 | m0free | 12.5 | stable |
| **0.1, 3, 3** | m0free | 12.5 (identical) | **stable, 18.7 s per period at MM = 96** |
| 0.05, 4, 4 | m0free | 12.5 | stable (reference) |

543's H = 0.2 was chosen on a 2.8-time-unit forced test from zero, too short to show the instability. That choice is withdrawn.
**Use H = 0.1, M = K = 3:** 6e-5 relative accuracy (543 table) at ≈ 65 s per period at MM = 256.

## The exterior outer condition is stable at H = 0.1
- BCR = ext (522) imposes, for m ≥ 1, ψ_r(RO) = −(m/RO)ψ(RO): an exact match to a decaying potential exterior. Kinetic energy and viscous boundary
  terms are included.
- 522's "ext blew up" was at the old step settings. At H = 0.1, M3K3 it stays bounded over two periods: 9.6 → 15.7 → 22.4 at t = 4, 21, 29. This
  is the same physical growth as the m0free model, which carries the near-neutral pair. It holds with or without the velocity sponge on [40, 48].

## Lemma T (near-body truncation), with ext
With the DtN condition, the computational disc is **exact for any perturbation whose vorticity stays inside r < RO**: the outside flow is then a
decaying potential, which is precisely what DtN encodes. So the truncation error is **only from vorticity that has crossed r = RO.**
- For a near-body column (support r ≤ 10) over the half period T/2 = 8.2, transport (|U| ≤ 1.2) plus diffusion (6√(νt) ≈ 3.4) keep the vorticity
  within r ≲ 10 + 9.8 + 3.4 ≈ 23 < 48.
- The heat tail beyond that is ≤ e^{−(48 − 23)²/(4ν·8.2)} ≈ e^{−480}. **The truncation error is numerically zero.**
- For m = 0, m0free (free circulation) is exact anyway (519).
- **Lemma T is proved, modulo the transport/heat-tail bound for the linearized vorticity equation with the source u·∇Ω, which 540 Lemma (a) controls.**
- Wake-strip columns do cross RO. They need the W linear stepper (552/558), which is unchanged.

## Effect on costs
Per period at MM = 256 with H = 0.1, M3K3: ≈ 65 s (543 table), so a half period is ≈ 33 s. Near-body columns (r ≤ 10, about 445) need ≈ 4 h of direct
runs. The wake strip to x ≈ 500 needs the W stepper (k ≠ 0 lemma still open, 558).
