# 566 — The RO drift was a boundary-condition bug, not wake feedback. Under the true exterior closure, RO=36 and RO=48 agree to 6.5e-5.

## The bug
integ6c/integ8c never imposed the DtN condition of 559. The export passes one constraint index per m (the ψ(RO) vertex dof), and the C stepper
**eliminates that dof** for every m. The effect:
- m ≥ 1: ψ(RO) = 0. This is a slip wall at RO, not the decaying potential exterior ψ_r = −(m/RO)ψ.
- m = 0: ψ(RO) = 0 is pure gauge, and ψ_r(RO) is free. **The perturbation circulation at RO is unconstrained.**

The circulation is the defect. 565's diagnostics:
- The disc builds Γ(RO) = 2.44 (RO=36) and 2.20 (RO=48) within half a period.
- The strip outside holds only 0.006.
- The RO36−RO48 difference is an exact 1/r swirl for r ≥ 8 (r·Δu_θ = 0.0374 constant). It decays into the wall layer.

The correct closure is Kelvin's theorem. The exterior is irrotational, and the body has zero circulation. So Γ(RO) = −∫_{r>RO} ω′, which is 0 while no perturbation vorticity has crossed RO.

## Fix: integ9c.c with CVEC (file from cvec2.py)
- Per m, a pivot p and an elimination vector s, with y_p = s·y. The factors use TᵀXT, the right-hand sides use Tᵀ, and solutions are filled back.
- m ≥ 1: ψ_r(RO) + (m/RO)ψ(RO) = 0, with pivot the ψ(RO) dof (s = −RO·v1/(m·v0) on the slope dof).
- m = 0: ψ_r(RO) = 0, with pivot the slope dof.
- A: the export's nonsymmetric boundary term m·v0·LapRᵀ is removed, and A is symmetrised. The natural condition is then ω(RO) = 0, which is consistent with an irrotational exterior.
- Endpoint values and derivatives come from an exact degree-15 fit on the last element. The check against the exported B1 is 1e-13.
- Regression: `old` mode reproduces integ6c to 2e-13.

## Result (same smooth data, H=0.1, M3K3, MM=160, half period)
| closure | ‖u(T/2)‖ RO36 / RO48 | RO36 vs RO48 (vel, r<20) |
|---|---|---|
| old (wall + free circulation) | 7.7245 / 7.7060 | 2.43e-2 |
| DtN for m≥1, m=0 free | 7.7227 / 7.7051 | 2.32e-2 |
| **DtN + zero circulation** | **7.5055 / 7.5056** | **6.5e-5** |

## Consequences
1. **Retract 560's RO^{−0.6} law and its mechanism, and the "every column needs gal+W" conclusion of 560/562.** On this window the near-body response is RO-converged to 6.5e-5 at RO=36. Small discs are back in play.
2. **All earlier ext-disc numbers carry an O(3%) m=0 error** (‖u‖ 7.72 vs 7.51). This includes the probe and Γ runs of 547–552 and the Z₁/Z₂ estimates built on them. They must be rerun under CVEC before they count.
3. Beyond the window (vorticity crossing RO), the m=0 condition becomes inhomogeneous: u_θ(RO) = −Γ_out/(2πRO), with Γ_out the strip's circulation. couple_lin.py supplies exactly that, so the coupling is still needed later, but only for this single scalar plus the BS feedback (565: 1e-5).
