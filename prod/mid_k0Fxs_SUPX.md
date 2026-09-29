# mid_k0Fxs_SUPX — rigorous sup over x for T_A, T_B (item mid-k0Fx-supx)
This item closes caveat C1 of mid-k0F-exterior (ACCEPTED_WITH_CAVEATS): there, the sup over |x| ≥ R was only sampled.
Notation is as in mid_k0Fx_EXTERIOR. R = 200, R_b = 199, ν = 0.04, a = 12.5, Ω = 0.38249.
δ = b − a: 0.005850 for k = ±1, 0.02330 for k = ±2.
The integrand H is the explicit elementary MAJORANT of the kernels (FNORM (i)/(ii) with E = √(π/2bρ)e^{−ad−δρ}):
  H(ρ,d) = C0 (1+ρ/R)(1+d) e^{−ad−δρ} ρ^{−1/2} ΣT_i,  C0 = √(π/2b)/(2πν),
where the terms T_i (q = 1/(2bρ), s = √(2d/ρ) = |e1−ẑ|) are:
- T1 = a q
- T2 = a d/ρ
- T3 = κ'(1+q)
- T4 = |β|s(1+q)
- T5 = cν(κ'+as)²
- T6 = cν·2a|β|q
- T7 = cν(2|β|/ρ)(1+q)
Set c = 1 for T_A and c = 0 for T_B. Then T(x) = ∫_{|y|=R_b} H(x−y) ds_y.

## 0. Reductions [PROVED]
- (a) k ↔ −k. The quantities b, |β|, κ' = |β−a| and δ are invariant under β → β̄, so T(k) = T(−k). Only k = 1 and k = 2 need to be done.
- (b) Reflection. H depends on z only through ρ and z1, and the circle is invariant under y2 → −y2. So T(r,−θ) = T(r,θ), and θ ∈ [0,π] suffices.

## 1. Far field r ≥ R+L [PROVED, closed form]
Let m_j := sup_{d≥0} (1+d)d^j e^{−ad}. Then:
- m_0 = 1.
- m_{1/2} = 0.1263547 (attained at d* = 0.0433218).
- m_1 = 0.0318761 (attained at d* = 0.0863596).
The maximisers are roots of a d² + (a−j−1)d − j = 0, so these are exact closed forms. Use the rounded-up values 0.12636 and 0.03188.

For ρ ≥ 1 we have q ≤ 1/(2b), d/ρ ≤ d, s ≤ √(2d), s² ≤ 2d and 1/ρ ≤ 1. Hence
  H ≤ C0 (1+ρ/R) ρ^{−1/2} e^{−δρ} Q,
where
  Q = a m0/(2b) + a m1 + κ'(1+1/2b) m0 + √2|β|(1+1/2b) m_{1/2} + cν[κ'² m0 + 2√2 κ' a m_{1/2} + 2a² m1 + a|β| m0/b + 2|β|(1+1/2b) m0].

If r ≥ R+L, then every y on the circle has ρ ≥ r − R_b ≥ L+1 > R. The function Φ(ρ) = (1+ρ/R)ρ^{−1/2}e^{−δρ} is decreasing for ρ ≥ R, because its log-derivative is 1/(R+ρ) − 1/(2ρ) − δ < 0. Therefore
  **T(x) ≤ 2πR_b · C0 Q Φ(L+1) for all r ≥ R+L.**

| k | L | bound on T_A | bound on νT_B |
|---|---|---|---|
| ±1 | 1000 | 5.43 | 0.139 |
| ±1 | 1500 | 0.34 | 0.0087 |
| ±2 | 500 | 0.0144 | 3.8e−4 |

All of these are below 20.5 and 0.70, so **for r ≥ R+L the targets hold (proved)**. The evaluation takes seconds; the formula is closed-form.

## 2. Monotone enclosure of H [PROVED]
Every factor of H is a nonnegative monotone function of one of ρ, d, s:
- (1+ρ/R), (1+d), d, s and (κ'+as) are increasing.
- e^{−ad}, e^{−δρ}ρ^{−1/2}, q and 1/ρ are decreasing.
So over any set with ρ ∈ [ρl,ρu], d ∈ [dl,du] and s ≤ min(√(2du/ρl), 2), H is at most the value obtained by putting each factor at its worst end.

## 3. Lipschitz (gradient) enclosure and the cell lemma [PROVED]
Facts about the geometry:
- |∇ρ| = 1.
- |∇d| = |ẑ−e1| = s.
- s·∂_d s = 1/ρ.
- |∇√d| = 1/√(2ρ), so √d is Lipschitz with constant 1/√(2ρ_min) on any segment where ρ ≥ ρ_min.

H is Lipschitz and piecewise C¹; its only kink is s = |e1−ẑ| on the ray d = 0. Almost everywhere,
  |∇H| ≤ C0(1+ρ/R)(1+d)e^{−ad−δρ}ρ^{−1/2} · [ (δ + 1/(2ρ) + 1/(R+ρ)) ΣT + Σ|∂_ρT_i| + a·s·ΣT + Σ s|∂_dT_i| ].
This uses |−a + 1/(1+d)| ≤ a.

The ρ-derivatives are:
- |∂_ρT1| = T1/ρ, |∂_ρT2| = T2/ρ, |∂_ρT3| = κ'q/ρ
- |∂_ρT4| ≤ |β|(s(1+q)/2 + sq)/ρ
- |∂_ρT5| ≤ cν(κ'as + a²s²)/ρ
- |∂_ρT6| = T6/ρ
- |∂_ρT7| ≤ cν(2|β|/ρ)(1+2q)/ρ

The d-derivatives, multiplied by s, are:
- s∂_dT2 = as/ρ
- s∂_dT4 = |β|(1+q)/ρ
- s∂_dT5 = cν(2κ'a + 2a²s)/ρ

Every piece is again a product of monotone factors. So §2 gives an enclosure Gt(zc, ε) ≥ sup_{|z−zc|≤ε} |∇H|, with the following ranges:
- ρ ∈ [max(ρc−ε, ρ_min), ρc+ε]
- √d ∈ [√dc − w, √dc + w], where w = ε/√(2ρl)

**Cell lemma.** Let the cell be the disc |x−xc| ≤ ex with |xc| ≥ R and every point of the cell satisfying |x| ≥ r0. Split the circle into arcs A_j with midpoints y_j and half-length e_j (so |y−y_j| ≤ e_j for y ∈ A_j). Then
  sup_cell T ≤ Σ_j |A_j| [ H(xc−y_j) + (ex+e_j)·Gt(xc−y_j, ex+e_j) ],
with ρ_min = √(r0²−ex²) − R_b.

Proof. Take x' in the cell and y in A_j. The segment from xc−y_j to x'−y has the form x_s−y_s, with x_s on the chord [xc,x'] and y_s on the chord [y_j,y].
- |y_s| ≤ R_b, and |x_s| ≥ √(r0²−ex²). So ρ ≥ ρ_min along the whole segment.
- The segment has length ≤ ex+e_j.
Integrate the a.e. gradient bound along the segment, then sum over j. ∎

A sector [r0,r1]×[θ0,θ1] lies in the disc about its centre with ex = √(((r1−r0)/2)² + (r1(θ1−θ0)/2)²). This holds because |x−xc|² = (r−rc)² + 2r·rc(1−cos Δθ).

## 4. Certified grid (script mid_k0Fxs_cert.py) [BUILT; partially run]
The script performs adaptive bisection of [0,π] × [R, R+L] into sectors and applies the cell lemma to each one.
- Arcs: 4096 uniform arcs. An arc whose Lipschitz term is non-negligible is refined into 64 sub-arcs, which gives e_j = 0.0024.
- A cell is accepted when its bound is ≤ 20.5 for T_A, or ≤ 17.5 (= 0.70/ν) for T_B.
- A cell that has not passed by depth 14 is reported as a FAILURE; nothing is silently accepted.

Runs done tonight (small checks only):
- k=1, T_A on [1.3,1.5]×[200,201], the patch containing the float argmax (T = 19.886 at θ = 1.395, r = R). It was CERTIFIED: 12196 cells, depth 9, max accepted 20.49997, 0 failures, 79 s. This run was longer than the few-seconds rule; noted.
- k=1, T_A on [2,π]×[200,201]: certified, max 0.173 (2 s).
- k=1, T_A on [0,π]×[600,1200]: certified, max 20.27 (8 s). The max is not the value of T there; it only shows that cells were accepted up to the target.
- Single-cell checks near the argmax (h = 0.008): νT_B ≤ 0.6934 for k=1, and T_A ≤ 18.90 for k=2 (h = 0.016).

The float integrand points reproduce mid_k0Fx_refine: 19.8864 and 0.68039.

## 5. Status: verified vs estimated
- PROVED (math): §0, §1 (far field for all r ≥ R+L, closed form), §2, §3 (cell lemma).
- CERTIFIED BY COMPUTATION (float, non-directed rounding with a 1e−9 relative safety factor; sums of ≤ 3e5 positive terms): only the three sub-boxes listed in §4.
- REMAINING: the full box [0,π]×[R,R+L] for (k,c) ∈ {1,2}×{A,B}. This is PROPOSED in MORNING_RUNS as mid_k0Fxs_cert. Once it passes, T_A ≤ 20.5 and νT_B ≤ 0.70 hold for all |x| ≥ R at k = ±1, ±2.
- INHERITED caveats, not addressed here:
  - The float runs use round-to-nearest, not directed rounding. Upgrading to interval arithmetic is mechanical: the same monotone formulas evaluated at interval endpoints.
  - Ω is treated as exact (0.38249). δ increases with Ω, but T does not simply scale; an Ω-enclosure needs b, κ', |β|, δ at worst ends. The monotone structure permits this: take b, δ at the lower Ω and κ', |β| at the upper Ω. That is not implemented.
  - FNORM C2: the validity of the Bessel majorants for complex argument.
  - |k| ≥ 3 is not covered.
