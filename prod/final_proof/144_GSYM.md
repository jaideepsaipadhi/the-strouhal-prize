# 144 — G_sym (and G_full): what the field is, per-element certified sups, and Q recomputed

2026-09-28, round v27, item B (P1/Q G_sym). **02_LEAF_LEDGER.md was not edited**, and neither was scripts/gal/*.py.
New files: `scripts/gs_sup.py`, `scripts/gs_Q.py`, plus their outputs `gs_sup_pol_k16_pass1.json`, `gs_sup_pol_k16_far.json`, `gs_sup_k16_far.log` and `gs_Q_k16.log`.

## 0. Status

| # | item | status | evidence |
|---|---|---|---|
| G1 | What G_sym is: sup over x ∈ e **and t** of \|sym ∇U\|_op, where U is the **total** velocity of the time-periodic orbit x̄. That means ψ = c + ψ_base, with the uniform flow included (it drops out of ∇U) and **not** time-averaged. So G_sym depends on x̄ | **CLOSED** (derivation §1) | 54 §2.2 row 3; 37 §4 |
| G2 | G_full = sup\|∇U\|_op = sup(\|sym∇U\| + \|ω\|/2). This is **exact** in 2-D, because ∇U is traceless | **CLOSED** (§1) | singular values of [[a, b−w],[b+w, −a]] |
| G3 | Certified per-doc80-element (G_sym,e, G_full,e) on **pol_k16** (16,10,48,16, \|R\| = 4.8e-11) | **CLOSED for pol_k16** | §2 table; gs_sup_pol_k16_{pass1,far}.json |
| G4 | The 54 ASSUMED zone values against the orbit | wall 5.5 ✓ (4.13); (1.5,4] 2.5 ✓ (1.01); (4,30] 0.6 ✓ (0.53); **(30,100] 0.07 ✗**: the grid value alone is 0.0944 at r ≈ 29–34, and it stays > 0.07 out to r ≈ 55. **G_full = 2G_sym is also false** (ratio up to 2.47 at r ≈ 24–34) | **REFUTED as stated** |
| G5 | Q (89's formula, arb) with the measured per-element G_sym,e and G_full,e: **Q = 0.101747631377 ± 4e-13 ≤ 0.188** (margin 85%). The binder is still e28's angular term at b = 100 | **CLOSED for pol_k16** | gs_Q_k16.log |
| G6 | Transfer to the production x̄ (S2 / doc80). Q is linear in G, so Q ≤ 0.188 holds for any x̄ whose per-element sups are ≤ **1.847×** pol_k16's (arb check: 1.848× gives 0.18803) | **REDUCED**: one pod run (§4) | gs_Q.py safety argument |

The 89 claim that "+0.16% in r > 30 breaks it" came from the assumed flat 0.07 across r > 30. The real G_sym decays with r: 0.111 at r ≈ 29 and 0.042 at r ≈ 95–100. The binding angular term c·G·b²/(M+1)² needs G only at the outermost elements, and there the orbit is **0.60×** the assumed value. The margin moves from 0.16% to 85%. No lever (M, R, zone split) is needed.

## 1. The field (G1, G2)

54 §2.2 row 3 is Re⟨(U·∇)u, −Δu⟩ = Re Σ_i⟨(∂_iU·∇)u, ∂_iu⟩, taken in **space–time** L² over the harmonic set. Pointwise, Σ_i(∂_iU·∇)u·∂_iu = Σ_k g_kᵀ(∇U)g_k with g_k = ∇u_k. Only the symmetric part of ∇U survives in this quadratic form, and the integrand is bounded by |sym∇U(x,t)|_op|∇u|² **at each (x,t)**.

The linearisation point is the full orbit x̄(x,t), so the sup runs over x ∈ e and t ∈ [0, 2π/Ω). A time-mean field would be wrong here: the oscillating part is not small in the wake. The field is the TOTAL one. ψ_base = (r − 2 + 1/r) sinθ is added back, as gal_bc does. Its uniform part ψ = y has ∇U = 0, so "total" versus "perturbation + base" only matters through the base's non-uniform part, and that part is included.

In polar coordinates (u_r = ψ_θ/r, u_θ = −ψ_r):
- r²e_rr = rψ_rθ − ψ_θ
- r²e_rθ = ½(−r²ψ_rr + rψ_r + ψ_θθ)
- r²ω = −(r²ψ_rr + rψ_r + ψ_θθ)

sym∇U is traceless (div U = 0), so |sym∇U|_op = |e_rr + i e_rθ|.

For ∇U = S + W in 2-D, the singular values σ₁, σ₂ satisfy σ₁² + σ₂² = 2(|S|² + w²) and σ₁σ₂ = ||S|² − w²|, with w = ω/2. Hence **|∇U|_op = |S| + |ω|/2 exactly**, and G_full needs no extra assumption.

## 2. Certification method (`gs_sup.py`) and numbers

On each orbit element, P_km(r) := r²z_km(r) is a polynomial of degree ≤ p + 1, for z ∈ {e_rr + i e_rθ, ω/2}.
- It is interpolated exactly at p + 6 Chebyshev nodes. The degree check gives Chebyshev tail ≤ 7e-14, and the off-node interpolation defect is ≤ 2.4e-14.
- On a radial cell [r₀, r₁] and the full torus (θ, τ), the bound is

  sup|F| ≤ max_grid|F(r_mid)| + (π/N_θ)Σ|m||F_km(r_mid)| + (π/N_τ)Σ|k||F_km(r_mid)| + ((r₁−r₀)/2)·Σ_km‖P′_km‖_∞ + slack,

  divided by r₀².
- ‖P′‖_∞ is bounded by Σ|Chebyshev coefficients of P′|. Pass 1 used the looser Markov form j²Σ|a_j|·2/h, which is also valid.
- slack = 10 × (interpolation defect + tail) + 1e-12·Σ|P|. It is ≤ 3e-9 absolute.
- Every combination is done in arb.
- Two runs:
  - pass 1: all r, N_θ × N_τ = 1024 × 128, cell width 0.004r;
  - far pass: r > 23.78, 2048 × 256, cell width 0.001r.
- gs_Q takes the elementwise **min** of the two, since both are upper bounds. It accepts only elements fully covered by a run.

| doc80 e | [a, b] | G_sym,e cert (grid) | G_full,e cert | 54 ASSUMED G_sym / G_full |
|---|---|---|---|---|
| 1 | [1, 1.14] | 4.130 (4.017) | 8.263 | 5.5 / 11 |
| 3 | [1.31, 1.5] | 1.240 | 2.588 | 5.5 / 11 |
| 4 | [1.5, 1.83] | 1.012 | 2.046 | 2.5 / 5 |
| 9 | [4, 4.86] | 0.535 | 0.977 | 0.6 / 1.2 |
| 18 | [23.0, 28] | 0.228 (0.109; pass 1) | 0.516 | 0.6 / 1.2 |
| 19 | [28, 34.1] | **0.1109 (0.0944)** | 0.264 | **0.07 / 0.14** |
| 21 | [41.6, 49.6] | 0.0987 (0.0841) | 0.190 | 0.07 |
| 23 | [57.6, 65.6] | 0.0718 (0.0611) | 0.126 | 0.07 |
| 26 | [81.6, 89.6] | 0.0519 (0.0441) | 0.0895 | 0.07 |
| 28 | [94.8, 99.99] | **0.0416 (0.0356)** | 0.0722 | 0.07 / 0.14 |
| 29 | lift | 0.0386 | 0.0661 | 0.07 |

The full 29 rows are in gs_Q_k16.log and gs_sup_k16_far.log.

## 3. Q (`gs_Q.py`, 89 formula verbatim, Λ_r from p1_doc80.json)

**Q(M = 603) = 0.101747631377 ± 4.1e-13 ≤ 0.188.**
- Q_e is largest at e26–e28 (≈ 0.10), and the angular terms bind.
- M-lever table: Q = 0.535 (M = 263), 0.411 (300), 0.231 (400), 0.148 (500), 0.102 (603). **M = 603 is still necessary** (M = 500 would also pass).
- R and the zone split are unchanged.
- The previous 0.1877 was an artefact of using 0.07 at b = 100, where the true value is 0.042. The 0.07 value was simultaneously too **low** at r ∈ (28, 55), but those elements have small b², so they do not bind.

## 4. Pod command for the production x̄ (S2 / doc80)

A single core is enough; memory is ≤ 1 GB. N_θ must exceed 2M and N_τ must exceed 2K (asserted).

```
cd /root/cyl/prod/final_proof/scripts
GS_SUB=0.004 GS_NTH=4096 GS_NTAU=128 python3 gs_sup.py <S2_xbar.npz> <size, e.g. 16,14,160,16 or doc80,603,25,L0> gs_sup_S2_pass1.json > gs_sup_S2_pass1.log
GS_RMIN=23 GS_SUB=0.001 GS_NTH=4096 GS_NTAU=256 python3 gs_sup.py <S2_xbar.npz> <size> gs_sup_S2_far.json > gs_sup_S2_far.log
python3 gs_Q.py gs_sup_S2_pass1.json gs_sup_S2_far.json > gs_Q_S2.log
```

Acceptance is `Q<=0.188: True`. The a-priori tolerance is 1.847× pol_k16's per-element sups.

## 5. Self-referee

- **R1 (field choice).** Could the tail operator be linearised about something else, such as the time-mean? 54 §2.2 and 37 §4 define it as sup_{x,t}. Using the time-mean would understate the far wake, where the street's oscillating strain dominates. I used the conservative (total, t-dependent) field.
- **R2 (orbit resolution).** pol_k16 has M = 48, which at r = 100 is an angular spacing of ≈ 6.5 length units. The far-wake strain may be under-resolved, and the true x̄ could have sharper gradients. This is why G6 is REDUCED rather than CLOSED. The margin factor is 1.85, and pol_k8 versus pol_k16 was not compared (that run was killed because the box was contended; it is optional).
- **R3 (rigour).** Chebyshev interpolation of an exact polynomial from float basis evaluations is not interval-evaluated. Its error is bounded a posteriori by an off-node defect check and a ×10 slack, which is ~1e-9 against margins of ~1e-3. This is the same trust level as 89's float-Cholesky step. The combination, the Lipschitz bounds and Q are all in arb.
- **R4 (ledger impacts, not edited).**
  - (a) 54's zone value 0.07 on r > 30 and G_full = 2G_sym are false as stated. Every document that uses them (54 §2.4 Λ sizing, 62, 71, 81, 97, 143 R6) should switch to per-element measured values. The p1_doc80 "need" target Λ at e19–e22 rises to ≈ 7.6 (G = 0.111), but Q is computed directly, so this does not matter for Q.
  - (b) The q_π wall term uses G_full,w: 8.26 measured, below the assumed 11.
- **R5.** The pass 1 json was produced by the earlier Markov-bound revision of gs_sup.py, which gives looser but valid bounds, and its log was overwritten. To rerun it, use `GS_SUB=0.004 python3 gs_sup.py /root/cyl/dnsval/pol_k16.npz 16,10,48,16 gs_sup_pol_k16_pass1.json` (≈ 8 min on a busy box).
