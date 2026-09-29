# ijy_JOINT: joint real/imaginary optimisation of Lemma 1' (item imag-joint-young, math only)

Starts from dim_IMAG.md Section 3. Constants: d_R=0.197 [E, not enclosed], nu=0.04, U0=1.18, G0=2.62, Om=0.38249. Model substitutions sigma0 = G0 and W0/2 -> G0 are as in nul_ETA/dim_IMAG [E].

## 1. The two inequalities, kept separate [P, given Lemma 1' structure]
Notation: a=||v||_A, b=||grad v||_A, c=||w||_E, e=||grad w||_E, X^2=a^2+c^2, F=||f||, S(eta)=G0+Delta(eta), Delta=d/2+d^2/(4 eta nu).
- Real part (the exterior gradient is kept separately; it carries no mass loss, and the trace/Young cost falls on v only):
    (R)  (1-eta) nu b^2 + nu e^2 <= S a^2 + F X.
- Imaginary part (the exterior mass term is kept explicitly on the left; there is no Cauchy-Schwarz merge of A and E):
    (I)  kOm (a^2 + c^2) <= F X + G0 a^2 + U0 a b + c e     (|J_k| <= |U_inf| c e, with |U_inf| = 1).

## 2. The sharp constant for (R)+(I) [P]
Put F=0. The best Y0 that any Young/Cauchy-Schwarz split can extract from (R),(I) is
    Y0*(eta) = sup { (G0 a^2 + U0 a b + c e)/(a^2+c^2) : (1-eta) nu b^2 + nu e^2 <= S a^2 }.
Fix a and c. Maximising over (b,e) on the ellipse is Cauchy-Schwarz, with an exact closed form:
    max = sqrt(S) a sqrt( U0^2 a^2/((1-eta)nu) + c^2/nu ).
With a = cos t and c = sin t:
    Y0*(eta) = max_t  G0 cos^2 t + sqrt(S) cos t sqrt( U0^2 cos^2 t/((1-eta)nu) + sin^2 t/nu ).
Second-order expansion at t=0, with A = U0^2/((1-eta)nu):
    f(t) = f(0) + t^2 [ -G0 - sqrt(S A) + sqrt(S)/(2 nu sqrt A) ] + O(t^4).
At eta*, the bracket is -2.62 - 13.06 + 3.65 < 0.
So t=0 (that is, c=0) is a local maximum. A grid over t in [0, pi/2] (20001 points) confirms that it is the global maximum [E: grid, <1 s].
Hence
    Y0*(eta) = G0 + U0 sqrt(S(eta)/((1-eta) nu)),
which is EXACTLY the dim_IMAG formula. [P for the local analysis; global max over t by grid, E]

Interpretation: the worst case has no exterior mass. On the exterior, the mass term kOm c^2 always dominates the skew term c e, because e is budget-limited by (R). The interior advection U0 a b is the binding term, and the old merge max(U0,1) X Gd was already tight there.

## 3. Numbers [E: model constants, d_R not enclosed, closed form minimised on an eta grid]
- eta* = 0.2225, Delta = 1.1886, Y0 = 15.678 (unchanged).
- The k0 shift versus baseline 12.170 is 3.508/Om = **9.17 (unchanged)**. The joint gain is 0.000 (to grid precision).
- The "a few tenths of a harmonic" gain anticipated in dim_IMAG Section 5 does NOT exist.

## 4. Status
- [P] Given the two inequalities (R),(I), Y0*(eta) is the optimal constant for all Young/C-S splits: it is the exact constrained supremum. So 9.17 cannot be improved within this Lemma 1' structure.
- Any improvement must change the inputs:
  - a sharper interior advection bound (U0 a b, e.g. a weighted/local U0);
  - a smaller sigma0 than G0 (the model substitution);
  - a smaller trace cost Delta (enclosed d_R);
  - keeping F-terms: these are lower order, as before.
- The inherited caveats are the same as dim_IMAG Section 5, including the open question of the exact DtN versus the omann.py rows.
- No MORNING_RUNS entry.
