# 895 — How far the actual errors move the flow: grid error ≈ 7e-4 in H² (amplification ≈ 38×, not 3300×)

**Correction to 894 §5.** That section multiplied V′-type residual norms (712, 718) by an L²→H² ‖𝒜‖. The norms do not match, so "about 1000× too large" was not a valid statement. This document replaces it. Everything is floating point, frozen closure (no Γ).

## 1. Grid error in the right norm
`fine0.py` embeds the K = 26 orbit in a finer gal space (embedding error 2.7e-15) and takes the Stokes-dual L² norm of the residual there, trace rows excluded.

| fine space | ‖F‖_{L²} | \|m\| ≤ 96 | 97–176 | > 176 |
|---|---|---|---|---|
| p 11, M 176 | 1.21e-5 | 1.20e-5 | 1.6e-6 | – |
| p 13, M 176 | 1.33e-5 | 1.32e-5 | 1.7e-6 | – |
| p 11, M 240 | 1.65e-5 | 1.20e-5 | 1.6e-6 | 1.13e-5 |
| p 13, M 208 | **1.75e-5** | 1.32e-5 | 1.7e-6 | 1.13e-5 |

- Two sources: the first two cells at the body (r < 2, \|m\| ≤ 15, ≈ 1e-5), and the modes just above the angular cutoff in r > 24 (\|m\| = 176–191, 1.1e-5).
- Angular decay beyond the cutoff: 1.1e-5, 6.6e-7, 8.8e-8, 1.2e-8 per 16 modes. M = 208 should remove that part.
- The wall part should fall quickly with 1–2 extra cells near r = 1. Not yet tested.

## 2. Response to the grid error (fine2.py, one two-level cycle, K = 13)
Fine Stokes correction, then the full coarse 𝒜 on what is left (30 GMRES iterations):

| | H² size |
|---|---|
| fine part (≈ ‖F‖/ν) | 4.4e-4 |
| coarse part 𝒜r | 5.1e-4 |
| **total** | **6.7e-4** |

**Not converged.** The second cycle grows: the fine step contains viscosity only, and for r ≈ 10–40 the unresolved scales are advection-dominated. So 6.7e-4 is a one-cycle estimate. A converged value needs an advective fine solver, or a re-solved finer orbit to compare with. Plain GMRES with the same preconditioner stalled near 0.7.

## 3. Response to a closure mismatch (glueresp.py, unit δg per entry, K = 13)
| entry | k=1,m=1 | 0,1 | 1,2 | 1,4 | 0,4 | 2,2 | 1,8 | 1,24 |
|---|---|---|---|---|---|---|---|---|
| g_A | 10.2 | 1.5 | 1.2 | 0.9 | 0.6 | 1.3 | 0.6 | 1.8 |
| g_B | 2.6e3 | 1.5e3 | 1.7e3 | – | – | – | – | – |

The round-4 mismatch was 5.8e-6 weighted by 1/\|m\| (718). If it is mainly g_A in low modes, the response is of order 1e-5 to 1e-4. The mismatch file itself was not kept, and g_B was never reported separately. With a gain of 2e3, **δg_B must be known to about 1e-8.** Γ (the feedback of the response on g) is not included.

## 4. Budget
With a quadratic term ‖B(u,v)‖ ≤ C_B‖u‖‖v‖, NK needs Y ≤ 1/(4‖𝒜‖C_B) ≈ 7.6e-5/C_B at ‖𝒜‖ = 3.3e3.
- Now: Y ≈ 7e-4 from the grid, so **about 9×C_B too large**. C_B is not computed.
- C_B needs a norm that also controls ∂_t; ‖𝒜‖ in that norm must be re-measured.

## Next
1. New orbit with M = 208 and extra wall cells (new probe pass, about 2 h here).
2. C_B, together with the norm including ∂_t.
3. Regenerate the coupling round; record δg_A and δg_B separately; build the low-rank Γ.
4. Trace-row norm at r = 48 (894 §4).
