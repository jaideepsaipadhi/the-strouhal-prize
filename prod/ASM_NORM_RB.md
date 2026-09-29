# ASM_NORM_RB — repair R-b adopted formally (assembly item asm_norm_rb, prefix asm_norm_)
Pure mathematics. The only computation was a one-line arithmetic evaluation of L_q (below), which took under 1 s. No MORNING_RUNS entry: nothing here needs a computation to close it.
Inputs: ASM_N57 §3 (b₀ is not a valid target), ASM_THEOREM §9.2 and §10, ASM_YNORM, ASM_WNORM (one smoothed weight Ŵ = Ŵ_h with h = 1), ASM_WA_REBOUND (cone lemma), ASM_THM_OMEGA, ASM_THM_EBLOCK, ASM_THM_RHO (ρ = 1), ASM_R7_PARITY.
Domain: r ≥ 1 (cylinder radius 1). Ŵ = Ŵ_h throughout. Define V := (1+r)^σ with 0 < σ < 1; the recommended value is σ = 1/4.
C^α_w notation: |F|_{C^α_w} := sup|wF| + θ_H·[wF]_α, where [·]_α is the Hölder seminorm over pairs |x−y| ≤ 1 and the weight sits INSIDE the difference. Take 0 < α < 1 and a bookkeeping factor 0 < θ_H ≤ 1.

## 1. The adopted X (sum of seminorms; weight multiplies the field before the Hölder difference)
  a₀ = |∇ψ₀|_{C^α_Ŵ}                           (Oseen wake rate r^{-1/2})
  a₁ = Σ_{j≠0} ρ^{|j|} |∇ψ_j|_{C^α_{Ŵ²V}}       (NEW: stronger velocity weight at j≠0)
  b  = Σ_{k≠0} ρ^{|k|} |∇ω_k|_{C^α_{Ŵ²V}}       (k≠0 only: b₀ = sup Ŵ²|∇ω₀| is DROPPED)
  c  = |Ω|,  d = Σ_{k≠0} ρ^{|k|}|k| |ω_k|_{C^α_{Ŵ³V}},  e = |ω₀|_{C^α_Ŵ}  (PRIMARY)
  plus |D| and the affine graph/wall terms of ASM_THEOREM §8.2.
ω₀ carries no gradient seminorm. Consequently ω₀ → 0 at infinity is automatic (Ŵ → ∞; ASM_THM_OMEGA).

## 2. The adopted Y
  (Y0) k = 0 vorticity row: inf{ sup Ŵ²|G| : g₀ = ∇·G } (+|μ|, see §5(iii)). This row has NO Hölder part: ω₀ = ∇Φ*G with an L^∞ flux is log-Lipschitz, so the C^α part of e is delivered for every α < 1.
  (Y1) k ≠ 0 vorticity rows, in FLUX FORM with a local Hölder part:
       Σ_{k≠0} ρ^{|k|} inf{ |f_k|_{C^α_{Ŵ³V}} + |G_k|_{C^α_{Ŵ³V}} : g_k = f_k + ∇·G_k }.
  (Y3) ψ/wall rows: affine, as in §8.2.
  (Y4) DtN ω-rows at r = R: weight Ŵ³V for k ≠ 0; weight Ŵ¹ for k = 0. The k = 0 weight of 1 fixes referee item 1 on ASM_YNORM, whose rule is "a row carries the X-weight of its field", and e has weight Ŵ.
  (Y5) DtN ψ-rows: weight Ŵ for k = 0 and Ŵ²V for k ≠ 0.
  (Y6) the phase row and the F_D row.
  On the circle r = R, V = (1+R)^σ is a constant, so the ASM_YNORM operator norms ℓ₁, ℓ₂, m₁, m₂ are unchanged in form.

## 3. Lemma P under R-b [PROVED]
(i) Lemma P is NOT used. e is primary, and ASM_THM_EBLOCK bounds the e-row of A directly from Y0.
(ii) Under Ŵ, Lemma P is FALSE: its constant is ∞, not "≈30" as ASM_WRES §3b estimated.
   Proof: Ŵ² ≤ (1+r)(1+h) everywhere, so every path to ∞ has ∫ds/Ŵ² ≥ ∫ds/((1+s)(1+h)) = ∞.
   Counterexample: ω₀ = (x₂/r)(1+r)^{-1/4}χ(r), odd in x₂ as Fix(S) requires. It has sup Ŵ²|∇ω₀| < ∞ and ω₀ → 0, but Ŵ|ω₀| ~ √(2)r^{1/4} → ∞.
(iii) Under the uncapped W, Lemma P still holds (C_ω ≤ 7.5, §10.1), but it is moot, because b₀ cannot be delivered (ASM_N57 §3). §10.1 is therefore retired from the proof path. It stays in the file as a remark only.

## 4. Lip(DF) in the R-b norms [PROVED]
Let B(h,k) = J(ψ^h, ω^k) + Ω^h ∂_s ω^k. Every bound below is pointwise with the weight inside, and the C^α_w algebra satisfies |FG|_{C^α} ≤ |F|_{C^α}|G|_{C^α} with constant 1: expand sup·sup + θ_H(sup·[ ]+[ ]·sup) ≤ (s+θ_H h)(s+θ_H h). Wiener sums with ρ ≥ 1 (ρ = 1 adopted) are handled as in §10.3.
Row k = 0 (flux G = Σ_j ω_{−j}∇^⊥ψ_j, sup part only):
  j = 0:  Ŵ²|ω₀||∇ψ₀| = (Ŵ|ω₀|)(Ŵ|∇ψ₀|) ≤ e·a₀.
  j ≠ 0:  Ŵ²|ω_{−j}||∇ψ_j| ≤ (Ŵ³V|ω_{−j}|)(Ŵ²V|∇ψ_j|)/(Ŵ³V²) ≤ d·a₁, using |j| ≥ 1, Ŵ ≥ 1 and V ≥ 1.
  (Ω∂_s)₀ = 0 exactly.
Row m ≠ 0:
  l = 0 (the ω₀ coupling, FLUX FORM): ∇^⊥ψ_m·∇ω₀ = ∇·(ω₀∇^⊥ψ_m). Put it in G_m: Ŵ³V ω₀∇^⊥ψ_m = (Ŵω₀)(Ŵ²V∇^⊥ψ_m), exact weight match, so the bound is ≤ e·a₁. No ∇ω₀ is needed. This is the whole point of R-b.
  j = 0 (pointwise f_m): Ŵ³V ∇^⊥ψ₀·∇ω_m = (Ŵ∇ψ₀)·(Ŵ²V∇ω_m), exact, so ≤ a₀·b.
  j, l ≠ 0 (pointwise f_m): Ŵ³V ∇^⊥ψ_j·∇ω_l = q·(Ŵ²V∇ψ_j)·(Ŵ²V∇ω_l) with q = 1/(ŴV) ≤ 1. Using [qF]_α ≤ [F]_α + L_q sup|F|, this is ≤ (1 + θ_H L_q)·a₁·b.
  Ω term: Ŵ³V·mΩω_m = Ω·(m Ŵ³V ω_m), exact, so ≤ c·d.
The six unordered pairs (e,a₀), (d,a₁), (e,a₁), (a₀,b), (a₁,b), (c,d) are distinct. So
  ‖B(h,k)+B(k,h)‖_Y ≤ (1 + θ_H L_q)·‖h‖_X‖k‖_X,  where L_q := sup_{|x−y|≤1} |q(x)−q(y)|/|x−y|^α.
Bound on L_q: with |∇ log Ŵ_h| ≤ ½(1/(1+r)+2) (ASM_WNORM) and |∇ log V| = σ/(1+r), at r ≥ 1 we have q|∇log(ŴV)| ≤ 2^{-1/2}(1.25 + σ/2). A path around the cylinder costs at most a factor π/2. So
  L_q ≤ 1.527 at σ = 1/4, 1.444 at σ = 0.1, and 1.666 at σ = 1/2. (Hand formula; the <1 s arithmetic was checked.)
Interior Lip = 1 + θ_H L_q. It → 1 as θ_H → 0, and θ_H = 0.1 gives 1.153. The cost of a small θ_H: a Schauder factor ≤ 1/θ_H in the Hölder-to-sup part of ‖A‖ (see §5). θ_H is a free parameter to be tuned against ‖A‖ in the certificate.
Combined with ASM_YNORM (DtN part unchanged in form):
  **Lip = max(1+ℓ₁+m₁, 1+θ_H L_q, ℓ₂+m₂) + L_ext + L_mix**, with 1+θ_H L_q ≤ 2.53 (σ = 1/4, θ_H = 1).
This supersedes §10.3's "Lip ≤ 1", which relied on b₀.

## 5. Consequences for A / N5 (requirements passed on; NOT proved here)
(i) The k≠0 inverse must map Y1 (Ŵ³V, flux + pointwise, C^α) into d, b and a₁.
   - PROVED (structural): Ŵ(x) ≤ √(1+h)·Ŵ(y)·Ŵ(x−y) and V(x) ≤ V(y)V(x−y). Every k≠0 Oseen-resolvent kernel decays exponentially in all directions: the downstream rate is Re√(1/4ν² + ikΩ/ν) − 1/2ν > 0. Hence ∫|∇^iΦ_k|Ŵ³V < ∞, and the pointwise and flux parts give d. Local Schauder (divergence form for G) gives b.
   - Constants: MISSING.
(ii) a₁ needs V (σ > 0). With σ = 0, Ŵ^{-3} is not L¹ in the wake (∫x^{-1}dx), and Biot–Savart gives |∇ψ_j| ~ log r/r. That breaks a₁ by a log.
   With σ > 0 AND zero circulation Γ_j = ∫ω_j = 0, we get |∇ψ_j| ≲ r^{-1-σ}.
   - Even j: ω_j is odd in x₂ (ASM_R7_PARITY), so Γ_j = 0 automatically.
   - Odd j: Γ_j = −∮_{r=1}∂_rψ_j + lim_{ρ→∞}∮_{r=ρ}∂_rψ_j. The wall term is 0 by no-slip, and the far term is 0 once a₁ < ∞. So Γ_j = 0 holds on X. The k≠0 inverse must deliver it; it does, by the same identity.
   - The cost of V: the k≠0 residual weight at r = R rises by (1+R)^σ = 3.17 at σ = 1/4 and 1.59 at σ = 0.1. This multiplies the ASM_WA_REBOUND margin budget for the k≠0 rows. Recommendation: σ = 0.1–0.25. Final choice is left to the ‖A‖ certificate.
(iii) Y0 mass under Ŵ: CAVEAT (new). Take a compact unit mass m. It equals ∇·G with G ≈ x/(2π|x|²), and sup Ŵ²|G| ≤ (1+h)/π < ∞, because Ŵ² ≤ (1+r)(1+h). So under Ŵ the mass direction is NOT a direct summand of Y0 (under W it was, off the wake axis). Also, flux at infinity need not vanish upstream for |G| ≤ Ŵ^{-2}.
   - Consequences: (a) Lip is unaffected, since the bilinear term uses the representation (G, μ = 0). (b) A is well defined on f, independent of the representation: boundary terms ∮Φ(x−y)G r dθ = O(ρ^{-1/2}) → 0. (c) N5.7-Ŵ must bound e ≤ E·sup Ŵ²|G| INCLUDING mass-carrying G. The D-border then remains as a conditioning device and is no longer structurally forced.
   - Status: MISSING (the ASM_WA_REBOUND cone lemma is the tool).
(iv) The e-row C^α part: ∇Φ*G with G ∈ L^∞ is log-Lipschitz, so the local C^α holds for α < 1. The constant is MISSING.
(v) The mean-flow loop μ ≈ 1.97 (ASM_THM_EBLOCK/ASM_BOUT) is untouched by R-b. F1/F2 are still required.

## 6. Status
PROVED: the R-b X/Y (§1–2); Lemma P is off the path and FALSE under Ŵ (§3); interior Lip = 1 + θ_H L_q, with L_q ≤ 1.53 (σ = 1/4) (§4); the Γ_j = 0 identity; the weight submultiplicativity; A is well defined on Y0 representations.
ESTIMATED/INDICATIVE: none of the new numbers are estimates. L_q is a hand bound; the arithmetic was checked in under 1 s.
MISSING: k≠0 inverse constants into (d, b, a₁); N5.7-Ŵ on mass-carrying flux (§5(iii)); the e-row Hölder constant; m₁, m₂, L_ext, L_mix, F1/F2 (unchanged).
No MORNING_RUNS entry. Directive (user): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.

## 7. k = 0 lines SUPERSEDED by R1 (asm-k0-r1-adopt, awaiting referee; ASM_R1ADOPT.md)
Replacements: Y0 → sup W²|G| (uncapped), with the mass direction a direct summand again, so §5(iii) lapses. e → |ω₀|_{C^α_W}. a₀ → |∇ψ₀|_{C^α} with weight 1. Y4₀ → W, Y5₀ → 1. §4 row m ≠ 0, j = 0 becomes the flux form ≤ d·a₀. §4 row k = 0, j = 0 is OPEN. Interior Lip ≤ 1 + θ_H·max(L_q, π). All k ≠ 0 content is unchanged.
