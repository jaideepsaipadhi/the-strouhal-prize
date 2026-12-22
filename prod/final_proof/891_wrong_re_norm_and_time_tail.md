# 891 — Corrections: Z₀ was measured at the wrong Reynolds number, the residual norm was mispaired, and K = 10 has no time tail

> **Update (892):** the localised tail lemma asked for at the end is done (unrefereed): the tail starts at k₀ ≈ 11–14, not 51, and the harmonics decouple exponentially. Core size N ≈ 20–25.

Three findings from starting step 1 of 890. The first invalidates the Z₀ numbers of 882–889.

## 1. Wrong viscosity (a bug of ours)
`gal_core` defaults to GAL_RE = 65. None of the a378 measurement or probe scripts set GAL_RE, so J, P and all probed blocks used ν = 2/65. The orbit was solved at Re = 50.

Evidence:
| check | Re = 50 | Re = 65 |
|---|---|---|
| residual of the orbit, away from the closure row (check_re.py) | 3.6e-6 | 10.4 |
| orbit metadata | Re 50 | – |
| uᵀJu / uᵀSu, S = Stokes Gram, value should be ν/4 (k = 1, 2, 4) | 0.01000 | 0.00769 = (2/65)/4 |

(At Re 50 the closure row, radial dof 64, shows 1.17 because GAL_BC_G is not loaded. That g is a constant and does not enter J.)

Scope:
- **882–889: affected.** The server and launch lines are recorded without GAL_RE, and the Ritz values of M (1.66, 1.62, 1.41, …) agree from 882 to 889.
- **858–881: presumed affected.** Same scripts, no GAL_RE in any of them; the command environment was not recorded.
- The orbit itself, and docs whose scripts set GAL_RE = 50 (the a412 coupling scripts), are not touched by this.

What survives is method, not numbers: exact per-k blocks, the bordering, deflation, and the damping idea all worked on *an* operator of the same type. ρ, ‖E^d‖ and ω must be re-measured. The reduced basis depends on Re (N = 203,297 at Re 50, 203,330 at Re 65), so every probe has to be redone.

Fix: GAL_RE='50' in all a378 scripts; galred.py refuses to start if GAL_RE is unset; server5.py asserts that ν matches the orbit metadata.

## 2. The norm pair
gal tests with A y (A = Stokes operator), so R[y] = ⟨F, A y⟩ and the viscous block is ν⟨Ax, Ay⟩.
- The dual of the H¹ Gram matrix is therefore not H⁻¹ of F. A ‖𝒜‖ computed that way is meaningless; the run started for 890 step 1 did that, and was stopped before giving a number.
- The C² radial basis gives A y jumps, so A y is not in H¹ and a V′ pairing is not available on this test space.
- The natural pair is **X = H² (H¹ Gram + S), Y = L² (dual to S)**, S_ij = ⟨A y_i, A y_j⟩.
- All earlier Z₀ values are H¹-operator norms. They are not the Z₀ of this pair. cmd889/60_gram2.py builds S; 70_A2.py measures ‖𝒜‖_{L²→H²} and Z₀ in H². Neither has been run at Re 50.
- 01's Lip(DF) ≤ 1 and 510's Z₂ ≤ 4 are for other pairs. Z₂ for H²/L² must be derived.

## 3. The time tail (missed by 890)
890 listed the tail as "partly R, check β at k₀ = 11". Docs 446, 530 and 684 had already answered it at Re 50:
- Lemma T needs k₀Ω > G + C_U√(s/ν). With 446's sampled sups (6.53, 1.188, 4.61) the right side is 19.3, against 11·0.383 = 4.2 at k₀ = 11. So **β < 0 at K = 10**. The lemma starts at k₀ = 51, or ≈ 24 if a wall localisation is proved.
- 530 estimates the tail coupling as ε_t = 2.0 at K = 10, 0.35 at K = 24 and 0.16 at K = 36. It and 684 rule out harmonic NK at K = 10 as a certificate.

840 returned to the harmonic form because of the Kelvin interface problem of the period-map route, and did not address this. So a Z₀ < 1 on k ≤ 10 would not have led to a proof. The orbit can stay at K = 10; the operator core cannot.

This is a limit of the available estimates, not a proof that harmonic NK is impossible.

## Also corrected
- 890 and the 889 summary suggested the parity-extrapolated k ≥ 5 blocks were probably good enough. That is unsupported: 1e-2 there is an error on *random* vectors, and 871 found random vectors giving 0.03–0.05 where the operator norm was 149.

## Where this leaves the route
| route | size | what blocks it |
|---|---|---|
| A. harmonic NK, larger core | K ≈ 24 needs a localisation lemma; K ≈ 51 follows from 446's sups once they are certified. PC ≈ 0.9 GB per harmonic → 22–46 GB | pod; core–tail coupling; far field |
| B. period map (530/535) | ~6e4 dofs, buffer ~2e5 | validated integrator; the interface datum (840) |

Cheapest decisive step: the wall-localised Lemma T. It is paper work, it needs no rebuild, and it decides whether A means K ≈ 24 or K ≈ 51. Re-probing at Re 50 (~a day) should wait for that.
