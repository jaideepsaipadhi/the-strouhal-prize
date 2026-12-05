# 766 — With ẏ in the right coordinates, the coupled map keeps the time shift to 3.6 %; E's phase multiplier sits at 0.957

1. The construction error. 760–764 fitted ẏ through the pivot fill y_p = s·y. But row A is affine,
   y_p = s·y + q_m(t) (574), and for the shift its data is large: ‖q‖/‖y_pivot‖ = **12.5**. An unconstrained
   least-squares fit (all nb columns per m, as in phaseall.py) represents ẏ correctly. 760–764's shift numbers
   (cos 0.17–0.18, the per-step m = 1 errors) were artefacts of that.

2. Phase-mode test of Ψ (`scripts/a412/psishift2.py`; Ψ = Picard-closed coupled map, 16 periods, WSMOOTH=1;
   ẏ(0) → compare with ẏ(T)):

   | region | vorticity defect | Rayleigh μ |
   |---|---|---|
   | r < 10 | 4.3 % | 1.036 |
   | r < 20 | 3.3 % | 1.024 |
   | r < 30 | 3.2 % | 1.021 |
   | r < 47 | 3.6 % | 1.019 |

   Per m at r < 47: m=0 3.0 %, m=1 5.2 %, m=2 4.6 %, m=3 3.2 %, m=4 2.9 %, m=5 2.7 %. The coupled model has the
   shift as an approximate neutral mode, between 574's coupled result (10 %, μ 1.0014) and 580's exact-m=0-data
   result (0.57 %). So 755's "no μ = 1 mode" and 756's "fixed clock" diagnosis are withdrawn. The phase mode exists,
   displaced.

3. Which E eigenvector is the phase mode? Cosine of each Floquet vector's disc vorticity (r < 47) with ẏ's:
   - Kelvin feedback on (744): 0.957 real → **0.334**; every other mode ≤ 0.01–0.1.
   - Kelvin cut (765, NOGK): 0.987 real → **0.339**; others ≤ 0.11.

   So E's phase multiplier is the real mode at 0.957, pulled 4.3 % off 1. Cutting Kelvin moves it to 0.987. That
   says the Kelvin m = 0 circulation closure, hypersensitive per 581–584, contributes most of the displacement.
   The cosine is only 0.34 because the eigenvector carries the m = 0 / record parts differently from ẏ.

4. The unstable 1.67 pair is unrelated to the phase mode (cos ≤ 0.07). It lives in the m = 0 edge channel
   (Y_{m=0} ↔ carried forcing F) and survives the Kelvin cut. The Re = 50 cycle is stable, so the pair is a model
   artefact of the m0lib edge solver with its carried forcing record.

Consequences for the NK.
- The bordered (θ, Ω) formulation of 756–757 is still the right architecture (154/530). With the phase
  multiplier at 0.957 instead of 1, I − E is invertible but has a 1/0.043 ≈ 23 direction. With Ω bordered, the
  extended Jacobian's conditioning in the phase direction is set by this 4 % model defect, and a better m = 0
  closure shrinks it.
- Two concrete model defects to fix, both in the m = 0 edge closure: (a) the Kelvin circulation (displaces the
  phase multiplier 4 %); (b) the edge solver's carried-forcing loop (spurious 1.67 pair).

Next: measure the m = 0 edge value A0(t) the closure produces on ẏ against the orbit's exact ∂_t ψ_0(R, t)
(580's test, current closure). Then try the edge solver with forcing taken from the current period (no carried F)
and check whether the 1.67 pair disappears.
