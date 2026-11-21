# 446 — size of the certified core from tail lemmas (converged orbit Lg6 sups)

Orbit sups (total field, 16 phases, r <= 30): sup|U| = 1.188, sup|grad U| = 6.53 (wall), sup|S| (strain) = 4.61 (wall),
sup|grad U| on r >= 1.5: 1.55.  nu = 0.04, Omega = 0.3832.

Lemma K (time tail).  L v = dt v + U.grad v + v.grad U - nu Lap v + grad p on the time modes |k| >= k0, v = 0 on the wall.
Pair with (H + lambda) v, H the time Hilbert transform (isometry; Re<-nu Lap v, Hv> = 0, Re<dt v, Hv> >= k0 Om ||v||^2,
skew advection vanishes in the lambda part).  Young in ||grad v|| and optimising lambda = U/(2 sqrt(S nu)):
   ||L^{-1}|| finite on the tail iff  k0 Om > G + U sqrt(S/nu),
   with the bound ||v|| <= ||f|| (1 + lambda) / (k0 Om - G - U sqrt(S/nu)).
Global sups: 6.53 + 1.188 sqrt(4.61/0.04) = 19.3  =>  k0 = 51.
Localised (IMS split at the wall layer; U <= G d there, off-wall G, S ~ 1.55): 1.55 + 1.188 sqrt(1.55/0.04) = 8.95
=> k0 ~ 24 (+ localisation commutator ~ nu |grad chi|^2, small).  Realistic k0 ~ 25.

Lemma M (angular tail, fixed k).  Pure energy/diffusion dominance needs nu (m/r)^2 > U m/r + G, i.e. m > 31 r:
FAILS far out (m ~ 3000 at r = 100) — advection by the free stream is not diffusion-dominated.  Needs the Oseen split
U = e1 + w (e1 part exact symbol), then threshold uses sup|w|, sup|grad w| (far wake): ledger estimate M* ~ 50-110.

Core estimate: |k| <= 25 (51 time modes, ~half in Fix(S)) x |m| <= 50-110 x radial ~200
  = 5e5 - 1.1e6 unknowns.  Coupling in k is banded (orbit harmonics decay ~0.2/order; bandwidth ~6-8).
  Block-banded LU with dense m x N blocks (1e4 - 2.2e4): ~1e14 - 1e15 flops — hours to days on 256 cores, 3-15 GB per block.
=> Not feasible here; borderline-feasible on the 256-core machine.  The two biggest levers: k0 (enters linearly) and the
   per-block size m x N (enters cubically) — i.e. a sharp Oseen-split M-lemma and a radial tail lemma.
