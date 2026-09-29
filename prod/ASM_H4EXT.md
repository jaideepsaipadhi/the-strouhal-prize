# ASM_H4EXT — H4 (spatial Poincaré / κ<1) on the actual Route B domain (asm-h4-exterior)
Pure math. The only computation was a few seconds of formula evaluation. There are no MORNING_RUNS entries.

## Domain (cited)
The truncated operator T_R (D3_EXTERIOR.md §1) lives on 1<r<R, R=100, and is closed at r=R by the exact Oseen DtN. So the bounded radial extent is R=100, and r>R is handled by D3, not by H4.

## 1. The unweighted H4 holds but is useless (PROVED)
Take the φ-Fourier projection (m>M) at fixed r, with Θ_φ=1−a(ξ)cosφ ∈ [1−a, 1+a] ⊂ (0,2]. dθ=Θ_φ dφ, so
  ∫|∂_θq|²dθ = ∫|∂_φq|²Θ_φ⁻¹dφ ≥ (M+1)²/Θmax · ∫|q|²dφ ≥ (M+1)²/Θmax² · ∫|q|²dθ.
This gives ‖∇q‖ ≥ ‖r⁻¹∂_θq‖ ≥ (M+1)/(2R)‖q‖, so k_min = (M+1)/(2R) = 0.155 at M=30.
Then κ = G/(νk_min²) ≈ 2540 (INDICATIVE, with G=2.624). **Referee caveat (C1) is confirmed: the constant-G H4 FAILS on R=100.** The "k_min≈15" figure is the r≈1 value only.
Caveat: the φ-projection is orthogonal in dφ, not in the physical Θ_φ dφ. This is the same issue as (C2) and is inherited.

## 2. The weighted H4 (PROVED for the physical-angle projection)
Replace G/(νk_min²) by a mode-local ratio. Let q have physical angular modes |m|>M. Let u=BS(q), with ψ=0 at r=1 (the Laplace-DtN far closure has the same sign). Let w=|∇Ω̄| and A := sup_{1<r<R} r³ w(r,θ,τ).
(a) Kernel. ψ_m = −(1/2m)∫(r_</r_>)^m q_m(s) s ds + image term. At r=1 the image term (1/rs)^m ≤ (r_</r_>)^m, so it at most doubles the bound. This gives |u_m(r)| ≤ (2/r)∫(r_</r_>)^m|q_m(s)|s ds.
(b) Schur test. Set b=|q|r^{-1/2}, so that ∫b²dr = ‖q/r‖². Then |S(q)| ≤ 2∫∫K b b with K = w(r)r^{1/2}s^{3/2}(r_</r_>)^m. The row sums are ≤ A·2m/(m²−25/4) and the column sums are ≤ A·2m/(m²−9/4). These are exact integrals over (0,∞), valid for m>5/2.
(c) Diffusion gives ν‖∇q‖² ≥ νm²‖q/r‖². So
  |S(q)| ≤ κ_w ν‖∇q‖²,  κ_w(M) = 4A / (ν (M+1)((M+1)²−25/4)).
In ASM_TAILJOINT step (E), (νk_min²−G)y² is replaced by (1−κ_w)ν g_sp² ≥ 0. Cross terms with q_t still need G_c (see the refinement there). **H4 is now r-uniform on 1<r<R without any k_min.**

## Indicative thresholds (ν=0.043; A NOT certified)
| A = sup r³|∇Ω̄| | κ_w<1 needs M+1 ≥ | κ_w<0.136 needs M+1 ≥ |
|---|---|---|
| 45 (near-body only) | 17 | 32 |
| 1000 | 46 | 89 |
| 5000 (round-6 far wake: 5e-3·100³) | 78 | 151 |
The far wake dominates A, because r³·ν^{-1/2}r^{-3/2} grows like R^{3/2}. With the round-6 numbers, M=30 is not enough in physical modes. M≈80–150 is needed, or the weight needs refining. A sharper route is to replace sup r³w by a local sup over the kernel window |r−s|≲r/m; that is not done.

## What remains (MISSING)
1. The bound is proved for the PHYSICAL θ-Fourier projection. Q_sp in the plan is a MAPPED φ-projection with an r-dependent a(ξ). The Poincaré part transfers (factor Θmax⁻², §1), but the Biot–Savart kernel bound (a) needs physical-mode separation. Two options: define Q_sp by physical θ-modes, or prove an analogous kernel bound for the mapped modes. In the wake Θ_φ≪1 raises the physical wavenumber, which HELPS, but this is unproved.
2. A rigorous A = sup r³|∇Ω̄| on 1<r<100 from the certified base flow. I am not absolutely sure a small script closes this: its size decides whether the table's M is viable, and it may show the plan's M=30 fails. So no MORNING_RUNS entry has been made.
3. The DtN boundary term for ψ at r=R: the sign is favourable for the Laplace DtN. For the Oseen ψ-row it is unchecked.
