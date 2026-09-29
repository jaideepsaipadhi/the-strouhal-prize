# mid_coernx_CROSS — cross terms on the mixed tail W = Ran Q_{n0} ⊕ {pencil λ>Λ} (item mid-coern-crossterms)
Pure mathematics. No computation run. No MORNING_RUNS entry (no small run closes a gap here).
Answers referee caveat 2 on mid_coern_N54.md (mid-coer-asm-norm).

## 0. Setting
Tail form (per period, time-periodic v, clamped ψ, v = ∇^⊥ψ; annulus: v=0 at r=1,R):
  Re⟨−𝓛v,v⟩ = ν‖∇v‖² + Re⟨∂_t v,v⟩ + Re⟨(Ū·∇)v,v⟩ + Re⟨(v·∇)Ū,v⟩.
Split v = v_lo + v_hi, v_hi ∈ Ran Q_{n0} (physical angle |n| ≥ n0), v_lo ∈ Ran P_{n0} (|n| < n0).
Pencil (low modes): ν a(e,e') = λ b_σ(e,e'), a(u,w)=⟨∇u,∇w⟩, b_σ(u,w)=∫σ̃ u·w̄ dx, σ̃ ≥ max(s,ε_floor) > 0.

## 1. Which terms can couple n<n0 with n≥n0   [PROVED]
(i) ∂_t: Re∫_0^T⟨∂_t v,v⟩dt = ½[‖v‖²]_0^T = 0 for the WHOLE v (periodicity). No cross term.
(ii) Ū·∇: Re⟨(Ū·∇)v,v⟩ = ½∫Ū·∇|v|² = −½∫(div Ū)|v|² + boundary = 0 for the whole v (div Ū=0, v=0 on wall/ring; exterior: decay of v∈Ḣ¹ with Ū bounded, density). Skew on all of W: its cross terms cancel identically, they are never "absorbed".
(iii) ν‖∇v‖²: ‖∇v‖² = ‖ζ‖² = Σ_n‖ζ_n‖² (Parseval in physical θ; null Lagrangian zero for clamped ψ, MID_COERCIVE 2.2, per mode). So a(v_lo,v_hi) = 0 and ‖∇v‖² = ‖∇v_lo‖²+‖∇v_hi‖². No cross term.
(iv) Strain: for complex v and real ∇Ū = S̄ + Ω̄: Re v̄ᵀΩ̄v = 0, and |v̄ᵀS̄v| ≤ s|v|² (S̄ symmetric traceless, eigenvalues ±s). Hence, on the WHOLE v,
     |Re⟨(v·∇)Ū,v⟩| ≤ ∫∫ s|v|² dx dt ≤ ∫∫ σ̃|v|² = b_σ(v,v).
  This is the ONLY place a cross term lives: b_σ(v,v) = b_σ(v_lo)+b_σ(v_hi)+2Re b_σ(v_lo,v_hi).
So the referee's "advection couples n<n0 and n≥n0" reduces exactly to the cross term of the positive form b_σ.

## 2. Variant A (radial majorant): cross terms vanish   [PROVED]
Take σ̃(r) := max(sup_{t,θ} s(r,θ,t), ε_floor) (time- and angle-independent). Then b_σ is diagonal in (k,n) by Parseval in t and θ (|v|² = |ψ_r|²+|ψ_θ/r|², each diagonal), so b_σ(v_lo,v_hi)=0. The pencil splits per mode n: eigenvectors e_{n,j} are pure angular modes, a- and b_σ-orthogonal. For v ∈ W, v_lo = Σ c_{nj}e_{nj} (λ_{nj}>Λ):
  b_σ(v_lo) = Σ|c|² b_σ(e) = Σ|c|² ν‖∇e‖²/λ ≤ (ν/Λ)‖∇v_lo‖²,
  b_σ(v_hi) ≤ sup(r²σ̃)‖v_hi/r‖² ≤ βν‖∇v_hi‖²/(n0²−4)  (MID_COERCIVE 2.1–2.4 per mode; β = sup r²σ̃/ν, the same β as N5.4 when s ≥ ε_floor).
Hence Re⟨−𝓛v,v⟩ ≥ ν(1 − max(β/(n0²−4), 1/Λ))‖∇v‖²: N5.4(a) EXACTLY as stated, μ unchanged, provided the pencil uses the radial σ̃.
Cost: radial σ̃ is larger than θ-dependent σ̃ in the wake, so fewer eigenvalues exceed Λ (bigger finite block). Honest tradeoff, not a gap.

## 3. Variant B (general σ̃(r,θ), pencil on Ran P_{n0} only): cross terms absorbed   [PROVED]
Let a:=1/Λ, b:=β/(n0²−4), x:=‖∇v_lo‖, y:=‖∇v_hi‖. Pencil defined on Ran P_{n0} (b_σ-orthogonal there) gives b_σ(v_lo) ≤ νa x²; Hardy gives b_σ(v_hi) ≤ νb y². Cauchy–Schwarz for the positive form b_σ:
  |2Re b_σ(v_lo,v_hi)| ≤ 2 b_σ(v_lo)^{1/2} b_σ(v_hi)^{1/2} ≤ 2ν√(ab) xy.
So b_σ(v) ≤ ν(√a x + √b y)² ≤ ν(a+b)(x²+y²)   (Cauchy–Schwarz in R², sharp).
  Re⟨−𝓛v,v⟩ ≥ μ_B‖∇v‖²,  μ_B = ν(1 − 1/Λ − β/(n0²−4)).
Needs 1/Λ + β/(n0²−4) < 1 (vs max(...)<1 in Variant A). E.g. Λ=4, n0²−4 ≥ 4β gives μ_B = ν/2 — the same μ=ν/2 used in mid_coern_N54 §5 (there Λ=2, n0²−4≥2β; now Λ=4, n0²−4≥4β: n0 ≈ 2√β, i.e. n0 ≈ 73/103/146 at R=25/50/100 with β≈53R INDICATIVE).
(b),(c) of N5.4 follow with μ → μ_B (Lax–Milgram on W; the form restricted to W is coercive, no invariance of W needed).

## 4. Restated N5.4 line (replacement for ASM tree)
N5.4 [PROVED as math on the annulus; β MISSING]: W = Ran Q_{n0} ⊕ span{pencil e with λ>Λ, pencil posed on Ran P_{n0}}. Coercivity μ = ν(1−max(b,1/Λ)) if σ̃ radial (Variant A), else μ = ν(1−b−1/Λ) (Variant B). Both hold per time harmonic and over the period (σ̃ time-independent sup; ∂_t skew).
The fallback "W = Ran Q_{n0}, low modes into the finite block" is also valid (μ = ν(1−b)), but on the EXTERIOR the low-mode part is infinite-dimensional in r, so it cannot go into a finite block; the mixed W is needed and is now justified.

## 5. Hypotheses to watch / what remains
- The pencil must live on Ran P_{n0} (or be radial). A pencil whose eigenvectors carry |n|≥n0 components double-counts; Variant B's CS argument then still works only if W's two pieces are a-orthogonal — ensure P_{n0}-posing.
- σ̃ ≥ s pointwise for ALL t (sup over period). ε_floor>0 needed for the pencil; D3's 1/ε_floor caveat unchanged.
- Exterior: unchanged referee caveat 1 (β=∞ for Oseen wake); this item does not fix it. Everything here is PROVED on the annulus r≤R; on the exterior it is vacuous until a weighted σ̃ with finite β is found.
- Numbers (β, n0) INDICATIVE only.
