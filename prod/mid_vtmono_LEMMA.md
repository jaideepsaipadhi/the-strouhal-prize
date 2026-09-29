# mid-vtrace-mono (mid_vtmono_) — monotonicity of C_ω in |k| + interval values

Setting: mid_vtrace_TRACE.md §3/Thm V. Fix R, M, L>0. The quantities L0=‖ℓ‖, D=‖∇ℓ‖-bound (with G0, G1 per unit trace) do NOT depend on k.
τ=|k|Ω, γ=1+1/(2ντ), α=τL0+D, β=νD, S=α√(2γ/τ)+β/√ν, w=S√(2γ/τ)+L0, gw=S/√ν+D, C_ω(k,L)=(ν·gw+w)/τ, C_ω(k)=inf_{L>0} C_ω(k,L).

## Lemma M (PROVED). For each fixed L>0, τ ↦ C_ω(k,L) is strictly decreasing on τ>0. Hence C_ω(k)=inf_L C_ω(k,L) is nonincreasing in |k|, and
  sup_{k0−K≤|k|<k0} C_ω(k) = C_ω(k0−K)  (and ≤ C_ω(k0−K,L) for ANY L>0).
Proof. Put q(τ)=√(2γ/τ)=√(2/τ+1/(ντ²)): positive, strictly decreasing. Algebra:
  ν·gw+w = S(√ν+q) + νD + L0, since ν·S/√ν=√ν S and β/√ν=√ν D.
  S/τ = (L0 + D/τ)·q + √ν·D/τ : sums/products of positive nonincreasing functions, strictly decreasing.
  C_ω(k,L) = (S/τ)(√ν+q) + (νD+L0)/τ : product of two positive decreasing factors plus a positive decreasing term ⇒ strictly decreasing.
Inf over L of a family each nonincreasing in τ is nonincreasing (C(τ',L)≤C(τ,L) ∀L ⇒ inf ≤ inf). ∎
(This repairs referee caveat 1: the τ-growth of α=τL0+D is cancelled by 1/τ, as S/τ shows.)

## Interval values (VERIFIED, mpmath.iv, prec 80, directed rounding; mid_vtmono_interval.py, <2 s)
ν=0.04, Ω=0.3825 read as exact decimals. L fixed (from a float scan), so each value is a rigorous UPPER bound for C_ω(k)=inf_L.
| (R,M) | |k|=25 | 28 | **30** | 32 | 36 |
| (100,30) | ≤9.6404 | ≤7.9258 | **≤7.0517** (L=0.1799) | ≤6.3318 | ≤5.2228 |
| (25,24)  | ≤4.8676 | ≤3.9960 | **≤3.5526** (L=0.1718) | ≤3.1878 | ≤2.6268 |
Interval widths < 1e-20; the digits above are rounded UP. Use the column |k|=k0−K; the log gives k0−K≈30 but it is not pinned in ASM_THEOREM — if it is smaller, re-run the script (the bound is monotone, so any value ≤ k0−K is also safe).
Caveats inherited (not addressed here): G1 constant from mid_ntx §2(d); (H_ω); ψ/ω norm combination factor (vtrace caveat 2).
