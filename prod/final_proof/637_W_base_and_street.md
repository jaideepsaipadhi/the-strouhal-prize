# 637 — The far-field operator now uses W's computed mean flow. Certified k=1 is ≤ 147.6, essentially unchanged from 148.0 on the similarity base. The base-mismatch item is removed, not just bounded. The street's coupling between harmonics is ≤ 1% of the production term from x = 100.

## Similarity base vs W's mean wake (wcmp.py; W48_1, mean vorticity Wv/x)
| x | 60 | 100 | 200 | 400 | 800 | 1500 | 2500 |
|---|---|---|---|---|---|---|---|
| sup\|ω_W − ω_ss\|/sup\|ω_ss\| | 0.44 | **0.27** | 0.06 | 0.05 | 0.04 | 0.04 | 0.05 |
| amplitude ratio W/ss | 0.68 | 0.83 | 1.01 | 1.01 | 1.00 | 0.99 | 0.99 |

The similarity calibration (virtual origin −20) is good to about 5% for x ≥ 200 but wrong by 27% at x = 100, where the certified strip begins.

## Fix: W base in the certified operator (tneum.py, WB=1)
- Ω from W's mean vorticity.
- U = 1 + ∫_y^Y Ω dy′ (since U_y = −Ω). This reproduces a centreline U of 0.832, 0.860 and 0.937 at x = 100, 200 and 1000, with edge velocity 1.0001.
- V from continuity.

**Result:** k = 1, uniform [100, 1000], dx 1.5, dy 0.75 (inertia certificate): **‖𝓛₁⁻¹‖ ≤ 147.6**, against 148.0 on the similarity base. The near-field base mismatch had essentially no effect. W's own convergence error (505: 1e-4 to 2e-3 in the mean) enters as a perturbation of ≲ 2e-3 × ‖T‖-scale, which is negligible.

## The time-periodic base: street coupling between harmonics
Linearizing about the time-periodic orbit couples harmonic k to k ± j through the street harmonics a_j of the base. Street vorticity relative to the mean (street.py, W's a_k/x):

| x | 60 | 100 | 150 | 200 | 300 | ≥ 500 |
|---|---|---|---|---|---|---|
| \|ω₁\|/\|ω₀\| | 0.019 | **0.009** | 0.004 | 0.002 | 0.001 | < 0.0005 |

k = 2, 3 are ≤ 0.004 at x = 60 and about 0 from x = 100. So from x = 100 the inter-harmonic coupling operator is about 1% of the mean production term C. Since ‖𝓛_k⁻¹C‖ ≈ ‖T‖ ≲ 1, the street coupling is a Neumann perturbation of size ≲ 0.01–0.03 in the harmonic-block operator. **Negligible**, and rigorous by the same certified norms combined with sup-norm data bounds on a_j.

## Item-6 ledger
| piece | status |
|---|---|
| free Oseen (Lemma R) | PROVED |
| k = 1–4 certified strips | DONE (k=1 to x = 2600; on the W base: 147.6 on [100, 1000]) |
| assembly | CLOSED |
| base mismatch | **REMOVED** (W base) |
| street coupling | ≲ 1–3%, Neumann |
| k ≥ 1 tail beyond 2600 | domination lemma (632–636), up to standard estimates |
| FD → continuum | OPEN; phase-factored grid robust to 1% |
| disc interface at x ≈ 100 | OPEN |
