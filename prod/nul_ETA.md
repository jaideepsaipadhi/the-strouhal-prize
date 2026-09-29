# nul_ETA: where the (1-eta)nu loss is charged (item nu-loss-placement, math only)

Inputs: cuom_CONST.md section 5; NIGHT_LOG dtn-accretivity-H1 and tail-lemma entries (lines 80 and 235).
U0 = 1.18, G0 = 2.62, nu = 0.04, Omega = 0.38249, d_R = 0.197 [E: wake-deficit model, C_d assumed].

## 1. Verdict: the loss is charged to Y0. It has no slack. [P, given the tail-lemma structure as refereed]
The tail lemma (NIGHT_LOG l.235 / l.80) uses viscosity in exactly one place.
- Real part: nu||grad v||^2 <= sigma0||v||^2 + ||f|| ||v||.
- Imaginary part: kOm||v|| <= ||f|| + (1/2)W0||v|| + U0||grad v||.
- The ||grad v|| from the real part is fed into the imaginary part, giving U0 sqrt(sigma0/nu) in Y0 (and c_alpha = 1 + U0/(2 sqrt(sigma0 nu))).
No other term consumes nu||grad v||^2, so no term has viscous slack. With the exact-DtN outflow boundary, dtn-accretivity-H1 replaces the real part by
  (1-eta)nu||grad v||^2 <= (sigma0 + Delta_H1(eta))||v||^2 + ||f|| ||v||.
The loss nu -> (1-eta)nu therefore enters the square root of Y0 directly. Delta_H1 also enters the same square root, not only additively. The "free, eta -> 1" regime in cuom_CONST section 5 does not hold for this lemma. [P]
The one way to escape is to rewrite the tail lemma so that the gradient bound is not needed. For example, U0||grad v|| could be replaced by a bound on the skew part of the convection that does not use a gradient. No such argument exists in the directory. [open]

## 2. Resulting Y0 and the choice of eta [E: model constants]
Model B (correct bookkeeping from section 1, with sigma0 = G0 as in l.80):
  Y0(eta) = G0 + Delta + U0 sqrt((G0 + Delta)/((1-eta)nu)),   Delta = d/2 + d^2/(4 eta nu).
Whether the additive "+Delta" appears depends on whether the imaginary-part identity picks up the boundary term's imaginary part. Keeping it is conservative.
Model A (cuom_CONST section 5, where Delta is purely additive and not under the sqrt) is shown for comparison. It understates the cost.

| model | eta* | Delta_H1(eta*) | Y0 shift | k0 shift = shift/Omega |
|---|---|---|---|---|
| A (cuom §5) | 0.192 | 1.36 | 2.44 | 6.4 |
| **B (adopted)** | **0.275** | **0.98** | **4.58** | **~12** |

Baseline: Y0 = 12.17 (G0 + U0 sqrt(G0/nu)).
Sensitivity of model B to d_R: d = 0.10 gives eta* = 0.16 and a k0 shift of 5.6. d = 0.30 gives eta* = 0.36 and a k0 shift of 19.6. [E]
Choice: **eta = 0.275** (within 1% of the minimum over eta in (0,1); f is flat near the minimum, so eta = 1/4 or 0.3 costs less than 0.1 harmonics). **k0 shifts by +12 harmonics** at d_R = 0.197. [E]
These are tiny floating-point evaluations (grid minimisation of a closed-form f(eta), under 1 s). They are not enclosures.

## 3. Status
- [P] The placement is Y0, under the sqrt, with (1-eta)nu. This depends on the refereed tail-lemma structure. The wall-term gap (NIGHT_LOG l.82a) is inherited.
- [E] eta* = 0.275, Delta_H1 ~ 0.98, and the k0 shift ~ +12 depend on d_R (unenclosed), U0, G0 (model) and C_d.
- Open: rigorous d_R <= d_R^app + r*/sqrt(1+R); a gradient-free tail lemma (the only route to the eta -> 1 regime, where the shift is ~0.9); whether the boundary term contributes to the imaginary part.
- No MORNING_RUNS entry: nothing computational closes this gap.
