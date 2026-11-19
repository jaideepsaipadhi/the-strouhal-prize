# 410 — The truncation is not a DtN-approximation error: exact uniform-Oseen DtN changes nothing

Status: 2026-11-18. RUN.
R = 100, 12,10,48,10, Re 50, re-solved with the **exact** band-limited Oseen DtN rows (GAL_DTN_K0=arb, doc 313; GAL_DTN_KNZ=arb, doc 326, Ω* = 0.390; tables built in-process):
Newton |R| 5.9e-2 → 5.5e-4 → 5.0e-5 → 3.5e-7 → … with **Ω = 0.371914, St = 0.118384, C_D = 1.396617**, against the symbol-DtN solution 0.372023 / 0.118419 / 1.396858.
**Change 3e-4 (relative), against the 4.5 % / 0.7 % domain dependence of 409.**

**Conclusion.** The domain-truncation error comes from the **physics of the exterior model**, not from approximating the DtN. Every existing outer row linearises about the
**uniform** stream, but at r = 100 the mean-wake deficit (≈ A/√r with A ≈ 2, so ≈ 0.2) and the street are O(0.1–0.4) and nonlinear. An exact DtN of the wrong exterior operator
is still wrong.

**What domain = R₀ requires:** outer rows that are the transmission conditions of the **nonlinear far-wake exterior the proof uses** (105 table: "x̄_ext must be the true nonlinear
far field (Oseen wake plus higher-order terms)"). Concretely:
- k = 0: the far-wake similarity solution beyond R₀ (group A: η = y/√(νx), deficit amplitude from the drag D, marching in x), coupled to the interior at r = R₀ (traces of ψ, ω),
  with its linearisation (the OU operator of group A) supplying the Jacobian rows;
- k ≠ 0: the street model (312 street solver, linear in the k ≠ 0 traces about the far-wake mean), as a DtN at R₀.
This is a coupled interior (gal) + exterior (similarity marching + street) solve. **It is the real build item for both "domain ≤ R₀" and EXT-XBAR.** The existing pieces:
group-A profile code (agrp_*), the street solver (a312/a343), and trace extraction (a232/a314).
