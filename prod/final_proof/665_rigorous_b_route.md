# 665 — Route to a rigorous b for the disc block (527 item 2), and what the 0.93 tail is

## Decomposition (598's Schur lemma)
State = disc only (660). V = 19-dim slow block (phase + 18 block-Krylov vectors, 612), complement V⊥.
(I − Ψ)⁻¹ is bounded via the Schur complement: ‖(I−Ψ)⁻¹‖ ≤ f(σ_min on V, ‖(I − Ψ_c)⁻¹‖, couplings),
with Ψ_c = P⊥ΨP⊥ (the complement period map).
**Complement series from the measured powers (612):** ‖Ψ_c^k‖ = 0.144, 0.102, 0.093, 0.087 for k = 1..4, then
ratio ≤ 0.93 per period: ‖(I − Ψ_c)⁻¹‖ ≤ 1 + 0.144 + 0.102 + 0.093 + 0.087/(1 − 0.93) ≈ **2.6**.
So the complement is harmless numerically. The issue is only that "≤ 0.93 for all k > 4" is extrapolated.

## The 0.93 tail is the free-Oseen long wave (now explained)
Per period the k=1 long wave travels UT = 16.4 and decays by e^{−ε₁UT} = e^{−0.00587·16.4} = **0.908**
(ε₁ from 621). The measured 0.91–0.93 is this number. The disc (r ≤ 48) is finite, so a long-wave packet
leaves it in ≈ (2·48)/U ≈ 6 periods. A persistent 0.93 over many periods would need re-injection, which can come
only through (a) the near-wake recirculation, which is the slow pair, deflated into V, or (b) feedback from outside
the disc, which is ≤ 0.04 (662).
**Lemma (transit exit, to write):** for k ≥ k_exit ≈ 7, ‖Ψ_c^k‖ ≤ C_exit·(0.04 + e^{−ν-diffusive rate}) + (leak
into V), with every factor from already-bounded quantities. This replaces the extrapolated tail by a finite
computation: ‖Ψ_c^k‖ for k ≤ 7 plus an exit lemma.

## What a rigorous b needs (ordered by cost)
1. Exit lemma above (mathematics; uses Lemma O / transit domination on the disc–strip transport, as for the exterior).
2. ‖Ψ_c^k‖ for k ≤ 7 with a posteriori error bars: power iteration gives lower bounds only. Upper bounds need
   either a dense validated Ψ_c (state dim nb·NM = 22,425 complex; dense ≈ 8 GB) or an energy-type bound per
   period. The energy route: Ψ_c's one-period growth is bounded by the time-integrated production term in the G norm
   (the transient bump was ≤ 1.16, 609). That gives a crude but rigorous ‖Ψ_c^k‖ ≤ 1.16·0.93^{k−1}-type envelope only
   if the production is uniformly dominated, which is the same transit-domination mechanism.
3. σ_min on V: a 19×19 projected problem; rigorous via residuals of the Krylov basis (‖ΨV − VH‖ measured) plus
   the complement coupling ‖P⊥ΨV‖, all computable with error bars from stored vectors.
4. Time-stepping error of Ψ itself (stepper vs exact flow): validated-ODE level — the hardest piece, and the one
   the whole computer-assisted proof eventually needs for Y₀ and Z₁ too (the shared item in 527).
Item 4 is not specific to b. Items 1–3 are bounded effort; item 1 is the only new mathematics.
