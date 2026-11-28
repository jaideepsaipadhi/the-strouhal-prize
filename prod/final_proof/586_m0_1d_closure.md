# 586 — m=0 solved: a 1D velocity solver for u_θ supplies ψ₀(R). The fully model-based coupled period map passes the phase-mode test to 0.77% near the body.

## Mechanism (this replaces the 581–585 "hypersensitivity" picture)
The m=0 perturbation obeys, exactly, the θ-momentum equation in rotational form:

  ∂_t u₀ = ν(u₀″ + u₀′/r − u₀/r²) − ⟨Ω̄ u_r′ + ω′ Ū_r⟩_θ,   u₀(1) = 0,   u₀(R) = Γ(R)/(2πR).

The forcing involves only the m≠0 perturbation (u_r′ and Ū_r have no m=0 part). It is a 1D second-order problem.

**The edge datum reaches the interior only diffusively, over a width √(νt) ≈ 0.6 per half period.** So the near-body m=0 field is insensitive to Γ(R). The 581 sensitivity, ψ₀(R) ≈ −0.62 Γ(R), was an artefact of prescribing ψ₀(R) directly: that is a global flux constraint.

## Checks (m0test.py, m0sens.py; exact m≠0 forcing from the phase mode)
- With exact edge data, u₀ on r<10 matches to **2.7e-4**, and stays there over T/2.
- Scaling the edge data by 1.05 leaves the near-body error unchanged at 2.7e-4.
- ψ₀(R) = −∫u₀ dr, fitted onto the disc's m=0 basis, has max relative error 5.2e-4 (exact edge), 2.5e-3 (edge +2%) and 5.5e-3 (edge +5%). The strip Kelvin error (~1%) is therefore harmless.

## How it enters the disc
- Imposing the whole m=0 trajectory (integ9c M0FIX) is **wrong**: 4.1% defect, with m=1,2 corrupted. The gal-discretised m=0 wall layer is inconsistent with integ's m≥1 near-wall dynamics. With the disc's own m=0 trajectory, M0FIX reproduces nesting (0.51%).
- So only **ψ₀(R) from the 1D solver goes in as vertex-Dirichlet data** (GBC, dtn1). The disc evolves its own interior m=0. With exact m≠0 forcing this reproduces nesting exactly (0.47%).

## Fully model-based coupled run
Settings: couple_abc, M01D + GKCONS + DECOMP, DOV=2, p=10, x1=400. Each sweep runs disc (dtn1 + Oseen row B + ABC + GBC), then strip (conservative), then 1D m=0 (forcing from the disc states, edge from Kelvin).

The iteration converges geometrically: |dQ|/|Q| = 1.9, 6.4e-3, 3.1e-5, 5.3e-7, and |dA0| = 1.7e-2, 6.7e-4, 3.6e-5, 2.7e-6.

| | defect r<10 / 20 / 30 / 40 / 48 | μ (r<20) |
|---|---|---|
| exact nesting (all edge data exact) | 0.0047 / 0.0032 / 0.0031 / 0.0042 / 0.0076 | 0.9998 |
| **model-based coupled** | **0.0077 / 0.0072 / 0.0085 / 0.0129 / 0.0227** | 0.9993 |
| (580) coupled with exact m=0 data | 0.0057 / 0.0041 / 0.0066 | 0.9999 |
| (579–585) every earlier model-based m=0 closure | 0.066 – 0.163 | |

Model ψ₀(R) against exact: 0.00825 / 0.0097 / 0.00626 / −0.00849 against 0.00825 / 0.00981 / 0.00655 / −0.00801 at t = 0.1, 1, 4.1, 8.2 (max relative 4.8%). The remaining edge defect, 2.3% at r<48, is the strip/Kelvin and row-A data error near R.

## Status
The period map is now a closed linear model: disc, wake strip and 1D m=0. Over a half period it reproduces the exact phase-mode eigenvector to 0.7–0.9% on r<30, with the eigenvalue estimate at 0.9993. Next:
- the full period (NST=164);
- the phase-mode multiplier from a full-period Arnoldi;
- the true μ_a, b and Z₁ on this map.
