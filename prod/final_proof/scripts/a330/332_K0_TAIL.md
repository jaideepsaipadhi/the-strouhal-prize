# 332: k0 Gaussian-tail lemma (Lemma K0) for the band route, answering the OPEN item in 331

Files: `a327/k0tail332.py` (lemma constants + arb tail share) and `a327/ext327.py --tail k0lemma` (the default is still `lemmaT`). Env: `K0_M0`, `K0_S0`.

## Lemma K0
**Setting.** f_τ = L₀f + S with L₀ = ∂² + (η/2)∂ + ½. This is the same L₀ as in 330 §1. The brief said "+1", but G = e^{−η²/4} lies in the kernel only with the constant ½.

**Exact reduction.** Write f = G·g. Then g_τ = g'' − (η/2)g' + S/G. This is the pure OU generator with no zeroth-order term, and the identity is checked symbolically in the script.

**Bound.** The OU operator has a maximum principle, valid for g in the Phragmén–Lindelöf class. That gives, for all τ ≥ 0 and all η:

  |f(τ,η)| ≤ A·[M0 + Φ]·e^{−η²/4},  where M0 = sup_η |f(0,η)|/(A G(η)) and Φ = ∫₀^∞ sup_η |S/G| dτ / A.

So (TL) holds with λ = 1/4, p = 0 and K = M0 + Φ. The Mehler kernel is not needed, because the supersolution is a constant in g.

**Forcing (hypothesis S).** Assume |S| ≤ s0·A₁(x)²·e^{−η²/2}, with A₁(x) = 0.2228·e^{−γ₁(x−300)}, γ₁ = 3.96e-3, and dτ = dx/x. Then Φ ≤ s0·A₁²/(2γ₁R₀A) = 0.00916·s0 (at A = A_eff 2.28).

## Tail share (arb, weight e^{η²/8}, relative to ‖AG‖_w)
| η_c | share per unit K | K allowed for share ≤ 0.02 | share at K = 1.009 (M0 = 1, s0 = 1) |
|---|---|---|---|
| 5 | 3.86e-3 | 5.18 | 3.90e-3 |
| 6 | 4.51e-4 | 44.3 | 4.55e-4 |
| 7 | 3.67e-5 | 546 | 3.70e-5 |

For comparison, Lemma T (λ 0.2, K 2.03e4) gives a share of 64 at η_c = 6. Moving the rate from 0.2 to 1/4 together with an O(1) K gives about 5 orders of magnitude.

## Honest status: CONDITIONAL. The algebra and the arb numbers are rigorous. Three things are not:
1. **(D) data envelope at τ₀ is not established, and it is the crux.** M0 is the global sup of |f₀|e^{η²/4}/A. On the pod trace, the tail noise found in 330 (≈ 0.5·A·e^{−η²/8} for |η| > 8) makes M0 = ∞ when measured. So the lemma does **not** remove the need for a data statement. It moves the issue from "the tail of f for all τ" to "the tail of f at x = R0". The rows take a sup over τ ≥ 0, including τ = 0, so smoothing cannot help there. The Mehler L¹ route gives Gaussian decay only for τ ≥ τ₁ > 0, at variance 2(1 − e^{−τ}) < 2. Ways to close (D):
   - (a) a physical/DNS statement that the x = 300 mean deficit is Gaussian-bounded, so the noise is numerical; or
   - (b) start the exterior at a τ₁ > 0, take the data as a core band plus an L¹ bound, and pay a Mehler factor ‖f₀‖₁/√(4π(1−e^{−τ₁})).
2. **(S) forcing envelope.** The rate e^{−η²/2} follows from the 321 harmonics being Gaussian at width νx, because the stress is quadratic. The constant s0, the Jacobian normalisation, and the n_η > 1 corrections from 319 were **not** derived. They are taken as s0 = 1. Φ is about 1% of K, so even s0 ~ 100 leaves K ≲ 2.
3. **Mean-flow nonlinearity.** The lemma treats only the linear Oseen mean-deficit equation. The f·f self-advection term would have to be absorbed into S (it is quadratic in A and Gaussian²). This was not done.

**Bottom line.** If M0 = O(1), the band route closes with a large margin: the budget is K ≤ 44 at η_c 6. The proof obligation is now (D). That is a statement about the x = 300 data and must be measured or argued on the pod. Whether it holds is open.

## Wiring
`ext327.py TRACE --band 6 --tail k0lemma` recomputes rel_tail_f with Lemma K0 using A = A_eff and env M0/s0, and keeps the model tail. The 331 line shows "[Lemma K0, K=…]". This path is syntax-checked only. It has not been run, because the only local trace still trips the γ₁ ≤ 0 assert.
