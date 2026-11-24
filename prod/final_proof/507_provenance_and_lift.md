# 507: the Lz12m environment found; Ω is insensitive to the lift representation

## The missing setting
Lz12m/ck3 was solved with `GAL_BC_G=/tmp/Lg6/g_used.npz`. That is the outer-boundary correction (gA, gB on rows A/B at r=R) from the lifted gal↔W loop iterate Lg6 (Nov 21), built from the W solution of that loop (Lw6).

Residual of Lz12m/ck3 under the documented env plus each g:

| GAL_BC_G | \|R\| |
|---|---|
| none | 0.52 (all in r=R row A, k=0,±1) |
| Kg0 / Kg1 / Kg2 / Fg3 | 2.1e-3 |
| Lw6/g | 3.4e-4 |
| **Lg6/g_used** | **1.137e-6** (= the recorded value) |

The doc 506 conclusions about Ω drift (and the "Lz12m not reproducible" note) came from runs missing GAL_BC_G. gal_newton now stores every GAL_*/LIFT_* env variable and the lift file's sha256 in the orbit meta.

## Polynomial (global C³) lift, correct env
Newton from Lz12m/ck3, lift /tmp/lift12p_z9_m128_poly.npz, GAL_BC_G=Lg6:

| it | \|R\| | Ω | Cd |
|---|---|---|---|
| 0 | 6.1e-2 | 0.3831331428 | 1.405195 |
| 1 | 4.1e-3 | 0.3831455578 | 1.405196 |
| 2 | 4.2e-5 | 0.3831311750 | 1.405194 |

Stopped there (step-3 GMRES slow). Iterate in /tmp/Lp1/orbit.npz.

- Ω changes by 2.0e-6 (5e-6 relative), Cd by 1e-6. **The orbit is insensitive to the lift's sub-element representation.** The consistent lift is therefore free to use, and it makes ū exactly polynomial per element, which is what the exact radial quadrature of doc 506 needs.

## What the provenance finding means for coupling
- gal's outer rows still carry the g from the old W (Lw6), while the latest W (Wk24) was solved against Lz12m. The coupled fixed point is not closed: g must be regenerated from the current W and gal re-solved, iterating until g and the orbit stop moving.
- The machinery exists: the cp*/h*/r*/s*/L*/F*/K* loops of Nov 19–22. It has not been run since W gained the overlap zone, HSPLIT and the refined gal.

## Coupling loop, iteration 1 (Wk24 → g → Lc1)
- **New g:** couple.py now adds the harmonic part H_k back when sampling an HSPLIT W solution for g (ψ_k = e^{-ikΦ}H_k + ψ^loc). g from Wk24 vs Lg6's g:
  - k=0: gA changes 1.6e-4 out of 3.2e-2;
  - k=1: gA changes 1.1e-2 out of 0.11;
  - k=3: gA changes 7.7e-4 out of 1.4e-3.
- **Starting point:** Lz12m against the new g has |R| = 2.6e-3, all in the r=R boundary rows.
- **Lc1 = gal re-solved with GAL_BC_G=/tmp/Wk24/g.npz:** /tmp/Lc1/orbit.npz, converged |R| = 9.9e-7 in 4 steps (forcing floor 3e-2 after a wasted PC refresh at 2.28e-2 against η = 1.9e-2).
- **Change from Lz12m:** Ω 0.3831331 → 0.3830947 (−1.0e-4 relative), St 0.121955 → 0.121943, Cd 1.405195 → 1.405200.
- **Next loop iteration:** re-solve W against Lc1 (warm start from Wk24), new g, gal again. Stop when ΔΩ between iterations < 1e-6.

## Coupling loop, iteration 2 (Lc1 → Wk25 → g → Lc2)
- **Wk25:** W against Lc1, lateral data from Wk24 (has H), warm start; |dSrc| 1.6e-9 after 5 passes.
- **g change vs pass-1 g:**
  - k=1 gA: 3.6e-3 at |m| < 4 (pass 1: 1.1e-2), but 1.9e-3 at 4 ≤ |m| < 16 and 1.2e-3 at 16 ≤ |m| < 48 (pass 1: 5.7e-4 and 3.7e-4);
  - k=0: 2.1e-5; k=2,3: 6e-5.
- **Starting point:** Lc1 against the new g has |R| = 7.9e-3, larger than pass 1's 2.6e-3.
- **Lc2:** /tmp/Lc2/orbit.npz, |R| 3.3e-6 at it 4 (stopped; Ω stable to 2e-6 over the last two steps).

| orbit | Ω | St | Cd |
|---|---|---|---|
| Lz12m (Lg6 g) | 0.3831331 | 0.121955 | 1.405195 |
| Lc1 (Wk24 g) | 0.3830947 | 0.121943 | 1.405200 |
| Lc2 (Wk25 g) | 0.3829440 | 0.121895 | 1.405165 |

- **ΔΩ:** −3.8e-5 in pass 1, −1.5e-4 in pass 2. **Not contracting.** Either pass 2 carried a one-off W change (its lateral BS data now includes the street's harmonic part H, which Wk24's did not), or the gal↔W loop has a gain ≳ 1 in the mid-m (4–48) part of the k=1 row-A correction. Pass 3 distinguishes the two: no input changes except the loop itself.

## Iteration 3 and the loop's instability
- **Pass 3 (Lc2 → Wk26 → g₃):** with no other input changes, the k=1 gA increment grew 3× in every |m| band (m<4: 3.6e-3 → 1.1e-2; 4–16: 1.9e-3 → 6.3e-3; 16–48: 1.2e-3 → 3.9e-3). Successive increments (g₃−g₂ vs g₂−g₁) are parallel (cos 0.999) with ratio 3.26. **The plain gal↔W alternation has a dominant real eigenvalue μ ≈ +3.26 and diverges.** Pass 2's apparent ratio (0.55, cos 0.53) was polluted by its one-off lateral-data change. Damping cannot fix μ > 1.
- **Secant step:** g* = g₂ − (g₃ − g₂)/(μ − 1), /tmp/gstar1.npz.
  - Ls1 = gal with g*: /tmp/Ls1/orbit.npz, |R| 8.9e-6, Ω = 0.3831664, St = 0.121966, Cd = 1.405229.
  - Ws1 = W against Ls1 (|dSrc| 1.0e-8), giving g(W(Ls1)).
- **Fixed-point mismatch |g(W) − g|:** 5.41e-2 at g₂, 1.28e-2 at g* (4.2× smaller). The remaining mismatch is nearly orthogonal to the first one (cos 0.27). An Anderson(1) combination predicts only 1.13e-2, so the rest lies in directions not yet sampled.

| orbit | g | Ω | Cd |
|---|---|---|---|
| Lz12m | Lg6 | 0.3831331 | 1.405195 |
| Lc1 | g₁ (Wk24) | 0.3830947 | 1.405200 |
| Lc2 | g₂ (Wk25) | 0.3829440 | 1.405165 |
| Ls1 | g* (secant) | 0.3831664 | 1.405229 |

- **Status:** the coupled Ω is not yet pinned below ~1e-4 relative. Each further fixed-point evaluation (gal + W + g) costs ~3 h on this machine, so closing the loop by Anderson/Broyden on g needs several more. The positive eigenvalue says the partition itself is ill-posed in one mode: the r=R correction g and gal's response reinforce each other. The better fix is structural: identify that mode (low-m, k=1 row A, i.e. the far-field ψ trace that both sides claim) and either let gal own it, by matching g only on the complement, or solve for it jointly.
