# 773 — Explicit Kelvin relaxation of the ψ₀(R) pivot is unstable for κ = ±2; κ = 0 reproduces the unforced case

Closure tried (floqc.Efwd_inline, RELAX=κ, NOF=1, value pivot cv48Ud1):
  A0(t_{n+1}) = y_p(t_n) + κ H (u_R^{Kelvin}(t_{n+1}) + ψ_r^{disc}(R_q, t_n)),
i.e. one m = 0 dynamics (the disc's), with the vertex value relaxed so that the disc's edge swirl −ψ_r follows
Kelvin.

Power growth (`powgrow.py`):

| κ | per-period ratio |
|---|---|
| +2 | 5.75, clean real, from k = 4 |
| −2 | 3.70, clean real |
| 0 | 0.988, 0.432, 0.834, 2.670, 0.927, …: the NOF pattern of 769 (≈ 0.98 per period, stable) |

Both signs of κ give an exponential real instability. So the edge swirl reacts to the vertex value through the
implicit solve with a large gain, and an explicit, one-step-lagged relaxation overshoots either way. This is the same
lesson as 771: boundary information entered between steps, by overwriting the pivot, is unstable here. The stable
options found so far are only the two ends of the scale. With κ = 0 the closure is stable but has no phase mode
(770). With the m0lib forced profile it has a phase mode at 0.9956 but a 1.22 pair (767).

Summary of the m = 0 closure search (767–773):
- The phase mode needs the m = 0 pivot to follow the orbit's ψ₀(R, t), which is driven by the m = 0 forcing.
- Every way of supplying that information explicitly between disc steps has been either looped (forced profile,
  1.22–1.29), unstable (edge-value overwrite, relaxations), or silent (no forcing, no phase).
- The only implicit m = 0 boundary row available (slope pivot / M0S) is the one 580 already found
  inconsistent in its weak form.

So the m = 0 closure has to go inside the implicit disc solve. Either find and fix 580's slope-pivot weak-form
error (the missing or extra boundary term in the Mass/stiffness for m = 0 with ψ_r prescribed), or add ψ₀(R)'s
evolution equation, d/dt ψ₀(R) = −∫ ∂_t u_θ dr, as an extra implicit row coupled to the m = 0 block.
