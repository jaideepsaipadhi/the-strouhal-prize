# mid-k0-cylcorr (prefix mid_cylcorr_): exterior/cylinder correction for the whole-plane k=0 e-row bounds

Pure math. The only evaluation was a <5 s closed-form mpmath evaluation of the constants in §4 (it also checked the two classical integrals ∫K₀ = ∫u²K₀ = π/2 and the K₀ lower bound). No MORNING_RUNS entry.
Notation (ASM_N57/K0N/K0F/EBLOCK): ν = 0.04, a = 1/(2ν) = 12.5, L = ∂₁ − νΔ, Φ = (2πν)⁻¹e^{a x₁}K₀(a|x|), d(x) = |x| − x₁, W² = (1+|x|)(1+d), e(ω) = sup_{r≥R} W|ω|, Ω_R = {r > R}, R = DtN radius (R ≥ 1). The cylinder r = 1 lies inside the interior disc.

## 0. Set-up (what "cylinder correction" means)
Exterior k=0 problem: Lω = ∇·g + D·m in Ω_R, ω → 0 at ∞, ω = h on r = R. Here g is supported in r ≥ R, and h is the trace supplied by the interior/DtN coupling.
Decomposition: ω = ω₀ + ω_c, where ω₀ = −∇Φ*g + DΦ*m is the accepted whole-plane potential (ASM_K0O/K0F, EBLOCK E2). The correction ω_c solves Lω_c = 0 in Ω_R, ω_c → 0, with trace τ = h − ω₀|_{r=R}.
- E_m overlap (EBLOCK caveat 1) RESOLVED: m sits in |y| ≤ ρ₀ ≤ 1 < R. So Φ*m is an exact homogeneous solution in Ω_R, and the whole-plane bound E_m ≤ 8.06 holds verbatim on r ≥ R. Its mismatch with the true exterior field is only through its trace, which is part of τ.
- Why at R and not r = 1: the wall condition is no-slip on u. For ω it is nonlocal (via ψ), not Dirichlet. The wall is carried by the interior spectral block, and the exterior sees only the trace at R. This is the architecture of ROUTE_B and MID_EXTERIOR.

## 1. Lemma S₀ (explicit supersolution) [PROVED]
S₀ := (1+d(x))^{-1/2} satisfies
  L S₀ = (1+d)^{-5/2}(2r)^{-1}[d² + (1−2ν)d + ν] > 0 in ℝ²∖{0}.
Derivation: ∂₁d = −d/r, |∇d|² = 2d/r, Δd = 1/r. Equivalently, in parabolic coordinates d = λ², Lf(λ) ∝ −λf' − νf''.
Moreover, min(S₀, const) is also a supersolution, so the lemma survives the Ŵ-cap d̂ = min(d,h).

## 2. Lemma B (weighted Dirichlet-trace bound for the homogeneous exterior Oseen problem) [PROVED]
Let v ∈ C²(Ω_R) ∩ C(Ω̄_R), Lv = 0, v → 0 at ∞, and T := sup_θ W(R,θ)|v(R,θ)|. Then
  sup_{Ω_R} W|v| ≤ C_B(R)·T.
Proof. The weak maximum principle for L (no zeroth-order term) on the bounded sets {TS ∓ v < −ε} gives |v| ≤ T·S for any S with LS ≥ 0 in Ω_R, S ≥ 1/W on r = R, and S ≥ 0. Two barriers are used.
(i) S = (1+R)^{-1/2}S₀. On r = R it equals 1/W exactly. This gives W|v| ≤ T·f₀(ρ), with f₀ = √((1+ρ)/(1+R)).
(ii) Single layer on r = R: S = ∫Φ(x−y)c(φ)R dφ, with c(φ) = κ⁻¹ sup_{|ψ−φ|≤ℓ/R} W(Re(ψ))⁻¹ and ℓ = 2.
- LS = 0 in Ω_R, S is continuous up to r = R, and S > 0.
- Lower bound at x_b = Re(θ). Pair ψ with −ψ: e^{az₁(ψ)} + e^{az₁(−ψ)} ≥ 2e^{−aRψ²/2}. Together with |z| ≤ R|ψ| and K₀ decreasing, this gives ∫_{|ψ|≤ℓ/R}Φ R dψ ≥ (2/π)∫₀^{aℓ}e^{−u²/2aR}K₀(u)du ≥ κ := 1 − 1/(2aR) − (2/π)√(π/2aℓ)e^{−aℓ}. This uses ∫₀^∞K₀ = ∫₀^∞u²K₀ = π/2. Hence S(x_b) ≥ 1/W(x_b).
- Upper bound. Use Φ(z) ≤ (4πν|z|)^{-1/2}e^{−ad(z)} (√x e^x K₀ < √(π/2)) and the new far-field inequality, valid for |y| = R:
    1 + d(x) ≤ (1 + 2d(z))(1 + R²/|z|).
  Proof: |x| ≤ |z| + ẑ·y + R²/(2|z|), |ẑ−e₁|² = 2d(z)/|z|, then AM-GM.
  Then √(1+d(x))e^{−ad(z)} ≤ √(1+R²/|z|), and with |z| ≥ ρ−R:
    W S ≤ K₀ f₀(ρ) Q √(1+R²/(ρ−R))/√(ρ−R),
  where K₀ = (4πν)^{-1/2}/κ and Q = ∫R(1+D)^{-1/2}dφ ≤ 2ℓ + π√(2R)·asinh√(2R). Here D(φ) = R(1−cos(|φ|−ℓ/R)₊).
f₀ is increasing and bound (ii) is decreasing in ρ, so sup min is attained at the crossing t* = ρ−R:
  t*² = (K₀Q)²(t* + R²),  C_B = √((1+R+t*)/(1+R)).  ∎

## 3. Lemma H (α-coordinate homogeneous part, k=0) [PROVED, termwise, no maximum principle]
For ω_α = e^{ax₁}Σ_m a_m K_m(ar)e^{imθ} with α_m = e^{aR}K_m(aR)a_m (the mid_extdebyenorm I1 coordinates at k=0) and Σ|α_m| < ∞:
  |ω_α(x)| ≤ ‖α‖_{ℓ¹} Φ(x)/Φ(R,0),  and  sup_{r≥R} W|ω_α| ≤ C_H‖α‖_{ℓ¹},  where C_H = √(1+R)/(1 − 1/(8aR)).
Proof: K_m/K₀ is decreasing on (0,∞), since it is a product of the decreasing ratios K_{j+1}/K_j (Ismail 1977; Baricz 2010) [CITED]. So K_m(ar)/K_m(aR) ≤ K₀(ar)/K₀(aR). Then W Φ ≤ (4πν)^{-1/2}√(1+1/ρ), and Φ(R,0) ≥ (4πνR)^{-1/2}(1 − 1/(8aR)) by DLMF 10.40(ii) (real argument, ν = 0; the remainder has the sign of the first neglected term) [CITED].
Note: this lemma does not cover k ≠ 0 (complex β); that is the OPEN |K_m(ζ)| item of mid_extdebyenorm.

## 4. Theorem C (cylinder-corrected k=0 e-row) [PROVED given the accepted whole-plane bounds]
  e(ω) ≤ (1 + C_B)·[C_Φ C_tot·G + E_m|D|] + C_B·sup_θ W(R,θ)|h(θ)|.
If h is the interior trace and d = sup_{r≤R} W³|ω₀|, then sup W|h| ≤ d/(1+R).
So **c_cyl = C_B**, and the factor (1+c_cyl) multiplies C_ΦC_tot and E_m.
Alternative (Keep/α convention, mid_extdebyenorm I1–I4): if the exterior homogeneous part is carried by α unknowns, the multiplicative factor disappears. Then e(ω) ≤ C_ΦC_tot G + E_m|D| + C_H‖α‖_{ℓ¹}, and the correction becomes a coupling to the α-row of A. **This is the recommended route**: C_H ≪ C_B·C_ΦC_tot.

| R | κ | K₀ | Q bound | t* | **C_B = c_cyl** | barrier floor K₀Q/√(1+R) | C_H |
|---|---|---|---|---|---|---|---|
| 25 | 0.9984 | 1.4127 | 62.96 | 8.49e3 | **18.10** | 17.44 | 5.10 |
| 50 | 0.9992 | 1.4116 | 98.19 | 2.15e4 | **20.53** | 19.41 | 7.14 |
| 100 | 0.9996 | 1.4110 | 152.6 | 5.48e4 | **23.31** | 21.42 | 10.05 |
| 200 | 0.9998 | 1.4108 | 235.8 | 1.42e5 | **26.59** | 23.47 | 14.18 |
At R = 200 the Dirichlet route gives (1+C_B)·C_ΦC_tot = 27.59·1234.4 = 3.41e4. This is PROVED but large.

## 5. Status and honesty
- PROVED: Lemmas S₀, B and H, and Theorem C. The numbers are closed forms evaluated in floating point, with a tiny margin. The Q bound is an analytic upper bound; quadrature gives 179 against 235.8 at R = 200.
- CITED: the monotonicity of K_{j+1}/K_j; DLMF 10.40(ii) for K₀; the weak maximum principle.
- ESTIMATED (not proved): this barrier cannot go below the floor K₀Q/√(1+R), which is its total single-layer mass times 1.41. The true worst-case trace→exterior constant is plausibly about 1.41·∫ds/W(R,·) ≈ 17–23, which is the same order. The real loss is in using the sup of the trace, not the barrier.
- OPEN: (1) Ŵ-cap redo. S₀ survives; Q must be recomputed with d̂. (2) W²|∇ω| and W|∇ψ| outputs are not covered. (3) k ≠ 0 analogue of Lemma H, which needs a |K_m(ζ)| ratio bound for complex ζ. (4) The existence/regularity of ω_c (continuity up to r = R) is assumed, as is standard for the Dirichlet Oseen exterior problem.
