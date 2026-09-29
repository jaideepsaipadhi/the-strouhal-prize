# mid-cylcorr-grad-fix — corrected §3 of mid_cylcorrgrad_LEMMA.md (+ M_a bracket)
Notation as mid_cylcorrgrad_LEMMA.md: ν=0.04, a=12.5, x:=aR=312.5 (R=25), W²=(1+r)(1+d) ≤ (1+r)(1+2r),
c₈=1−1/(8x), g_m = e^{ax₁}K_m(ar)e^{imθ}/(e^{x}K_m(x)) (so g_m = e^{−x(1−cosθ)}e^{imθ} on r=R), χ=Σβ_m g_m, w=ν∇χ−χe₁.

## E1 fix: flux term. Lemma Q [PROVED, exact identity]
Flux of w_m := ν∇g_m − g_m e₁ outward through r=R:
  F_m := ∮ w_m·e_r R dθ = −π/(a e^{x}K_m(x))   (all m ∈ Z; F_{−m}=F_m).
Proof. On r=R: ∂_r g_m = [a cosθ + aK_m'(x)/K_m(x)]g_m, and νa=½, so
 F_m = R e^{−x}∫₀^{2π} e^{x cosθ}e^{imθ}[−½cosθ + ½K_m'/K_m]dθ.
Use ∫e^{x cosθ}e^{imθ}dθ = 2πI_m(x), ∫cosθ e^{x cosθ}e^{imθ}dθ = π(I_{m+1}+I_{m−1}), K_m' = −½(K_{m+1}+K_{m−1}):
 F_m = −(πR e^{−x}/2K_m)[(I_{m+1}+I_{m−1})K_m + I_m(K_{m+1}+K_{m−1})] = −(πRe^{−x}/2K_m)(2/x)
by the Wronskian I_mK_{m+1}+I_{m+1}K_m = 1/x applied at m and m−1 (DLMF 10.28.2). ∎
(Cross-check: the same value is the large-circle limit of the wake integral −∮χρdθ → −π/(a e^xK_m).)
Hence, since div w = 0 and u·n = 0 on the body, the harmonic part must carry
  φ ⊃ (Q/2π) log r,   Q := −Σ_m β_m F_m = (π/a) Σ_m β_m /(e^{x}K_{|m|}(x)).
Termwise bound: K_{|m|} ≥ K₀ (T3) and e^xK₀(x) ≥ √(π/2x)·c₈ (DLMF 10.40(ii), ν=0 remainder bound), so
  |Q| ≤ κ Σ_m|β_m|,  κ := √(2πR/a)/c₈ = √(4π)/0.9996 ≤ 3.5464.
(mpmath: π/(a e^xK_m(x)) = 3.54632 (m=0), 3.54066 (m=±1), 1.41373 (m=24); every mode contributes, m=0,±1 are the largest; the uniform κ covers all m, incl. tail.)
∇((Q/2π)log r) = Q e_r/(2πr); with (1+r)(1+2r)/r² = 2+3/r+1/r² decreasing:
  sup_{r≥R} W|Q|/(2πr) ≤ 0.23183|Q| ≤ 0.8222·Σ|β_m|.
The Γ and Q terms are orthogonal (e_θ vs e_r) so together ≤ 0.23183(|Γ|+|Q|).

## E2 fix: γ_m definition
DEFINE γ_m := sup_{r=R}|∇φ_m| for φ_m = c_m r^{−|m|}e^{imθ}; this equals √2|m||c_m|R^{−|m|−1} (|∂_rφ_m|=|r^{−1}∂_θφ_m|, θ-independent).
The formula "γ_m = |m||c_m|R^{−|m|−1}" is DELETED. Since |∇φ_m|(r) = γ_m(R/r)^{|m|+1} and (1+r)(1+2r)r^{−2|m|−2} decreases for |m|≥1:
  sup_{r≥R} W|∇φ_m| ≤ √1326·γ_m = 36.414·γ_m.  (If one insists on γ'_m=|m||c_m|R^{−|m|−1}, the constant is √2·36.414 = 51.50.)

## Corrected (iii) [R=25, homogeneous part only]
 sup_{r≥R} W|∇ψ_hom| ≤ Σ_m|β_m|·(C_w(m) + 0.8222) + 36.414·Σ_{m≠0}γ_m + 0.23183|Γ|,
 C_w(m) = C_H·½√((1+q)²+q²) = 5.709 (m=0) … 5.983 (m=24) [float, from parent lemma].
 So per-β constant: 6.532 (m=0) … 6.806 (m=24).
Caveat E3 unchanged: particular part ω_P not covered; Lamb–Oseen completeness cited, not checked vs ASM ansatz.

## M_a bracket, a=12.5 [PROVED by hand, exact decimals]
f(d)=½ln d+ln(1+d)−ad is strictly concave on d>0, f→−∞ at 0 and ∞; f'(d)=0 ⇔ p(d):=25d²+22d−1=0,
d* = (√584−22)/50 = 0.0433218… (the parent's "d*≈0.0414" is a typo).
p(0.04332) = −4.44e−5 < 0 < p(0.04333) = +1.97e−4 (exact decimal arithmetic), so d*∈[0.04332,0.04333].
Upper: √d(1+d) increasing, e^{−ad} decreasing ⇒ M ≤ √0.04333·1.04333·e^{−0.5415};
 √0.04333 ≤ 0.20816, e^{0.5415} ≥ Σ_{k≤6}0.5415^k/k! = 1.718579 ⇒ M ≤ 0.2171796/1.718579 ≤ 0.12638.
Lower: M ≥ f-value at d=0.0433: √0.0433 ≥ 0.20808, e^{0.54125} ≤ 1.718154 (Taylor to k=5 + geometric tail) ⇒ M ≥ 0.12635.
  M_{12.5} ∈ [0.12635, 0.12638]  (mpmath: 0.1263547). The parent's "M ≤ 0.1264" is VALID; B=11.620 stands.
