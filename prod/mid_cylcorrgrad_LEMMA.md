# mid-cylcorr-grad (prefix mid_cylcorrgrad_): gradient rows for the α-route homogeneous part, k = 0
Pure math. The only computation was mid_cylcorrgrad_check.py (float mpmath, about 10 s): it evaluates the constants, spot-checks the cited Segura ratio bound, and grid-checks the lemma. No MORNING_RUNS entry.
Notation as in mid_cylcorr_LEMMA / mid_cylcorr25_R25: ν = 0.04, a = 1/(2ν) = 12.5, z_R = aR, W² = (1+r)(1+d), d = r − x₁, c₈ = 1 − 1/(8aR), Φ̃(x) = e^{ax₁}K₀(ar)/(e^{aR}K₀(aR)).
α-convention (unchanged): ω_c = Σ_m α_m g_m with g_m := e^{ax₁}K_m(ar)e^{imθ}/(e^{aR}K_m(aR)).

## 1. Tools
(T1) Ladder identities. With D± = ∂₁ ± i∂₂ and K_{−n} = K_n, we have D±(K_m(ar)e^{imθ}) = −aK_{m±1}(ar)e^{i(m±1)θ} and D±e^{ax₁} = a e^{ax₁}. Hence
  D±g_m = a e^{ax₁}e^{imθ}[K_m(ar) − K_{m±1}(ar)e^{±iθ}]/(e^{aR}K_m(aR)).
For complex f, |∇f|² = ½(|D₊f|² + |D₋f|²) (parallelogram law), so |∇f| ≤ max_±|D±f|. [PROVED]
(T2) m ≥ 0 is enough: g_{−m} = conj(g_m), so |∇g_{−m}| = |∇g_m|.
(T3) ν ↦ K_ν(x) = ∫₀^∞e^{−x cosh t}cosh(νt)dt is even, convex and increasing on ν ≥ 0. So K_{m−1} ≤ K_m ≤ K_{m+1} and K_m − K_{m−1} ≤ K_{m+1} − K_m. [PROVED]
(T4) |1 − e^{±iθ}| = 2|sin(θ/2)| = √(2d/r) =: s. [exact]
(T5) q_m(x) := K_{m+1}(x)/K_m(x) < (m+½+√((m+½)²+x²))/x [CITED: Segura, JMAA 374 (2011), upper bound for K_{ν+1}/K_ν; spot-checked for m ≤ 60 and seven values of x, with no violation]. Hence q_m(x) − 1 < δ_m(x) := (m+½)/x + (m+½)²/(2x²), which decreases in x.
(T6) K_n(ar)/K_n(aR) ≤ K₀(ar)/K₀(aR) for r ≥ R (Lemma H, [CITED] monotone ratio). Also √x e^xK₀(x) < √(π/2), and e^{aR}K₀(aR) ≥ √(π/2aR)·c₈ (DLMF 10.40(ii)). So Φ̃ ≤ √(R/r)e^{−ad}/c₈.

## 2. Lemma HG (W²|∇ω| row, α route, k = 0) [PROVED given the citations]
For m ≥ 0, r ≥ R:
  |∇g_m| ≤ a[δ_m(ar) + s·q_m(aR)]·Φ̃,
and therefore
  sup_{r≥R} W²|∇ω_c| ≤ Σ_m |α_m|·(A_{|m|} + B·q_{|m|}(aR)) ≤ Σ_m |α_m|·(A_{|m|} + B(1+δ_{|m|}(aR))),
with
  A_m = (1+R)·a·δ_m(aR)/c₈ = (1+1/R)[(m+½) + (m+½)²/(2aR)]/c₈,
  B = a√(2R)(1+1/R)·M_a/c₈,   M_a = sup_{d≥0}√d(1+d)e^{−ad}.
Proof. Using T1, T3 and T4, both brackets satisfy |K_m − K_{m±1}e^{±iθ}| ≤ (K_{m+1} − K_m)(ar) + s·K_{m+1}(ar). For the minus sign, use |K_m − K_{m−1}| + K_{m−1}s together with T3; the case m = 0 is the plus case. Next, (K_{m+1} − K_m)(ar)/K_m(aR) ≤ δ_m(ar)·K_m(ar)/K_m(aR) by T5, and this is ≤ δ_m(ar)K₀(ar)/K₀(aR) by T6. Also K_{m+1}(ar)/K_m(aR) = q_m(aR)·K_{m+1}(ar)/K_{m+1}(aR) ≤ q_m(aR)K₀(ar)/K₀(aR). This gives the pointwise bound. Multiply by W² and use T6:
- The δ term: a δ_m(ar)(1+r)(1+d)√(R/r)e^{−ad}/c₈. The r-part (1+r)r^{−3/2} and (1+r)r^{−5/2} is decreasing, so its maximum is at r = R. Also sup_d (1+d)e^{−ad} = 1, since a > 1. This gives A_m.
- The s term: q a(1+r)(1+d)√(2d/r)√(R/r)e^{−ad}/c₈ = q a√(2R)((1+r)/r)√d(1+d)e^{−ad}/c₈ ≤ q·B. ∎
M_a: log M is concave in d (½log d + log(1+d) − ad), so the maximum is unique; it is at d* ≈ 0.0414, giving M_{12.5} = 0.12636 (float, fine grid). Use M ≤ 0.1264.

Numbers [float, not interval]:
| R | B | A₀ | A₁ | A₅ | A₂₄ | A₀+Bq₀ | A₂₄+Bq₂₄ | grid sup (check) |
|---|---|---|---|---|---|---|---|---|
| 25 | 11.620 | 0.521 | 1.564 | 5.773 | 26.49 | **12.16** | **39.06** | m=0: 11.54, m=24: 25.00 |
| 50 | 16.113 | 0.510 | 1.532 | 5.636 | 25.48 | **16.64** | **42.24** | — |
- The grid check (R = 25, r ∈ [25, 1000], θ grid, m = 0, 1, 24) confirms the bound is not violated and is tight within about 5% at m = 0.
- **The constant is not uniform in m.** It grows like (1+1/R)|m|/c₈ + O(m²/aR). This growth is real: near r = R, a mode-m field has |∇| ≈ m/R and W² ≈ 1+R. Consequence for the X/Y design: the gradient row needs the weighted norm ‖α‖_{ℓ¹,w} with w_m = A_{|m|} + B q_{|m|}(aR) ≈ 12.2 + 1.08|m| at R = 25. Plain ℓ¹ is not enough. For the unknown block |m| ≤ 24 this is just a column scaling (worst entry 39.06). For the tail |m| > 24, the tail estimate must control Σ|m||α_m|, not only Σ|α_m|.

## 3. W|∇ψ| row [PROVED for the part carried by coordinates; see the caveat]
The α coordinates (of ω) do not determine ∇ψ locally. The obstruction: inverting ∂₁ in m-space has the symbol a(1 − cos φ), which is not invertible in ℓ¹. The harmonic (potential) part of the exterior velocity also has no vorticity at all. So the α-route cannot give W|∇ψ| ≤ C‖α‖. This is a fact, not a gap in the estimates. Recommended coordinates, via the classical Lamb–Oseen decomposition of homogeneous exterior Oseen fields:
  u = ∇^⊥ψ = ∇φ + w,  w = ν∇χ − χe₁,  Δφ = 0,  Lχ = 0,  ω = ∂₂χ.
Verified: ∂₁w − νΔw = (ν∇ − e₁)Lχ = 0, div w = νΔχ − ∂₁χ = 0, and curl w = ∂₂χ.
(i) χ = Σ β_m g_m (β = χ-coordinates, normalized like α). Termwise, w_m = ν e^{ax₁}(∇F − aFe₁)/(e^{aR}K_m(aR)) with F = K_m e^{imθ}. By T1, |∂₁F − aF| ≤ a(K_m + K_{m+1}) and |∂₂F| ≤ (a/2)(K_{m+1} + K_{m−1}), and νa = ½. So
  |w_m| ≤ ½√((1+q_m)² + q_m²)·Φ̃,  sup W|w| ≤ Σ|β_m|·C_H·½√((1+q_{|m|})² + q_{|m|}²),
with values 5.709 (m=0), 5.983 (m=24), 6.30 (m=50) at R = 25, and 7.99–8.18 at R = 50. The growth in m is only through q, so it is nearly uniform.
The vorticity and its gradient follow from β: ω = ∂₂χ, with |∂₂g_m| ≤ (a/2)(q + 1)Φ̃·(normalized). So Lemma H applied in β gives W|ω| ≤ ½a(1+q)C_H‖β‖, but that constant is about 64. The α-route for W|ω| stays better, so carry both α and β only if the ψ row is needed. Alternatively, use β alone and accept the constant.
(ii) Harmonic part, φ = (Γ/2π)θ + Σ_{m≠0} c_m r^{−|m|}e^{imθ}. The log term has zero net flux (div u = 0, impermeable body). With γ_m := sup_{r=R}|∇φ_m| = |m||c_m|R^{−|m|−1}, and (1+r)(1+2r)/r^{2|m|+2} decreasing, using W² ≤ (1+r)(1+2r):
  sup W|∇φ| ≤ √((1+R)(1+2R))/R · Σ_{m≠0}|γ_m|·R + √((1+R)(1+2R))/(2πR)·|Γ|
         = 36.41·Σ|γ_m| + 0.2318|Γ|  at R = 25.
(iii) So sup_{r≥R} W|∇ψ_hom| ≤ Σ|β_m|·5.71–6.0 + 36.41Σ|γ_m| + 0.2318|Γ| (R = 25, |m| ≤ 24).
Caveat: this covers only the homogeneous exterior field. The particular part ω_P (whole-plane potential of g) has W|∇ψ| FALSE from sup W²|g| (mid_k0grad §1). That obstruction is not touched here.

## 4. Status
- PROVED (given the citations): Lemma HG, with explicit A_m and B; the Lamb–Oseen termwise W|w| bound; the harmonic W|∇φ| bound.
- CITED: Segura 2011 ratio bound (T5; numerically spot-checked, not proved here); the K_m/K₀ monotone ratio and DLMF 10.40(ii) (as in Lemma H); completeness of the Lamb–Oseen representation for exterior homogeneous Oseen fields (Oseen 1927 / Galdi Ch. VII). This last one must be checked against the ASM exterior ansatz.
- VERIFIED numerically (float): the constants in the table, and a grid check of Lemma HG at R = 25 (bound ≥ grid sup; tight within about 5% at m = 0).
- ESTIMATED/not rigorous: M_a from a fine grid plus unimodality (a rigorous bracket is easy). All values are float, not interval.
- OPEN: (1) the tail needs Σ|m||α_m| control (weight ≈ 1.08|m|); (2) the design decision to add β (χ-coordinates) and γ, Γ unknowns if the W|∇ψ| row is kept, since the α-route cannot provide it; (3) the k ≠ 0 version (complex argument); (4) the particular-part obstruction (mid_k0grad) for both rows remains.
