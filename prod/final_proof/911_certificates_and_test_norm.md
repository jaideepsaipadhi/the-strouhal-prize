# 911 — Certificates for the new multiplier, and a stronger test norm

**Status.** Lemma 1 is proved. All numbers are floating point.
**The certificates now have R² = 0.0011, and the closing inequality holds with a margin of 3 to 4**, up to one constant that is still a guess (§6). This is not yet a proof. §7 lists what is missing.

> **Later (30 Dec, see 915 and 917).** This was the first version of two steps of the proof. Both have been done again with upper bounds, and nothing is quoted from here any more.
>
> **Later (27 Dec, see 912).** The constant g₄ is settled; the inequality allows 1.1·10⁻⁶. The orbit has been computed again. Two numbers below are too optimistic, because the test fields for the oscillating harmonics ended too early: the certificates end at r ≈ 650 and 1,750, which adds about 0.015 to R, and the residuals of the old orbit say nothing about harmonics k ≥ 1 beyond r = 1,200.

## 1. Why again
909 changed the multiplier J and the functionals e_i. So the certificates x_i, which solve L x_i = e_i up to an error ρ_i, had to be computed again, and with them the constants that depend on J. On the way two mistakes in the old checks came to light.

## 2. Two mistakes in the old checks
**The test fields were too coarse for r > 120.** The errors ρ_i and F(ū) are measured against test fields in a spline space. Beyond r = 120 its radial step was 2 to 4. The certificates live on a mesh with step 1.8. A node-to-node oscillation of the solution is almost invisible to such test fields. With step 1 the error of one of today's first certificates grew from 0.68 to 3.6.

*So the value R² = 0.043 in 908 should not be used any more.* It belongs to certificates that are now replaced.

**A hard end.** The oscillating harmonics of the certificates were set to zero at r = 700. The flow leaves the domain there, so this makes a layer of thickness ν/U = 0.04, which no mesh resolves. The error travels back upstream as a node-to-node oscillation and is hardly damped.

**A mesh that is not nested.** A correction computed on a second mesh does not remove the fine-scale error of the first one. It only adds its own. So each harmonic must be computed once, from scratch, on one fine mesh.

The solver (`gsolve.py`) now works as follows:
- harmonics 0–2 coupled, on one mesh with step 0.5 near the cylinder, 0.7 up to r = 150, 1.1 up to 450, 1.5 up to 700; the steady part goes on to r = 10⁷;
- a smooth end: a damping term σ(r)z for the harmonics k ≥ 1, switched on between r = 560 and 690; the tails of harmonics 1 and 2 are then added by a second pass on 440 < r < 1,900;
- the steady part once more on a nested mesh with step 1.5 up to r = 1,500;
- then harmonics 3–5, then 6–8, and at the end one coupled pass over harmonics 0–5, because the groups disturb each other;
- a small damping of grid oscillations, γh⁷|∂_r⁵ψ|² with γ = 3·10⁻⁵, in the matrix only and not in the error. It changes a wave with 8 points per wavelength by 10⁻⁵ and kills one with 2 points.

## 3. A stronger test norm
Condition (A) holds with the full reserve

‖z‖_+² = ην‖∇z‖² + C₀Σ_{k≠0}‖z_k‖² + δ∫ε|𝓛z_T|² + δ∫ε₀|𝓛z₀|².

Theorem D″ allows any test norm ‖·‖_Z ≤ ‖·‖_+. So far only the first two terms were used. The third and fourth are much larger for test fields that vary along the stream, and forgive much more error.

They couple all harmonics. The next lemma decouples them. Let U₀ be the mean flow, 𝓛⁰z_k = ∇^⊥(ikΩψ_k + U₀·∇ψ_k), and let A(r), B(r) bound the oscillating part of the velocity and of its gradient.

**Lemma 1.** Let 0 ≤ s(r) < 1 and 0 ≤ q(r) with 2δεq A² ≤ ½sην and 2δεq B² ≤ ½sC₀. Then for fields without steady part

‖z‖_+² ≥ Σ_k∫{(1−s)(ην|∇z_k|² + C₀|z_k|²) + δ q/(1+q) ετ_k²|𝓛⁰z_k|²}.

The steady part contributes ∫{(1−s)ην|∇z₀|² + δ(q/(1+q)ε + ε₀)|𝓛⁰z₀|²}. If z₀ and the oscillating part are both present one loses in addition 2δεq₁B²|z₀|², where q₁ is the value of q used for k ≠ 0.

*Proof.* (𝓛z)_k = 𝓛⁰z_k + b_k, where b = Ũ·∇z − z·∇Ũ and |b| ≤ A|∇z| + B|z| (norms in time at each point). By Young's inequality |a + b|² ≥ q/(1+q)|a|² − q|b|². Sum over k and use the two conditions. For the ε₀-term the harmonics of 𝓛z₀ are orthogonal in time, so dropping those with k ≠ 0 costs nothing. ∎

I use s = 0.15 for r > 170, s = 0 for r < 130, and q for k ≠ 0 only for r > 400. The last loss is then below 5 % of the viscous part of z₀ (it uses ∫_{r<800}|z₀|² ≤ 4.9·10⁵‖z‖_+²). `strongnorm.py` assembles the norm; its transport term was checked against finite differences (11 digits).

## 4. The certificates
Test fields: 1 < r < 900, radial step at most 1, 48 angular intervals, net swirl included, norm of §3.

| certificates | R² |
|---|---|
| first version, corrections on several meshes | 1.2 |
| harmonics 2–5 on a finer mesh | 0.18 |
| **every harmonic from scratch on one mesh, one coupled pass at the end** | **0.0011** |

So R = 0.033. (Harmonics 0–3 in the last check. In harmonics 4–7 each certificate had an error below 0.002 before.)

E = 6.9, where E² is the largest value of |Σc_iβ_i^{1/2}e_i|²_{Z′}.

## 5. Constants of the abstract part
Largest ratios to ‖z‖_+² in a spline space (`const9.py`; harmonics ≤ 2, r < 3·10⁴):

| quantity | largest ratio | old value |
|---|---|---|
| ‖(Jz)~‖₂² | 264 | 380 |
| −∫Jz·S Jz | **6.7** | 18, with ∣S∣ and without the steady part |
| ∫M∣Jz∣², M = max_{∣c∣=1}sup_t∣Σc_iβ_i^{1/2}x_i∣² | 2.8·10⁶ | |
| ∫_{r<800}∣(Jz)₀∣² | 4.9·10⁵ | |

The second line is new in kind. It bounds the exact term in the energy identity, not its absolute value, and it includes the steady part on the whole region. So Lemma V.2 of 908 now controls the full gradient of v = Jz₀, steady part included: ν‖∇v‖² ≤ 6.7y² + ‖g‖‖v‖_Z.

The third line replaces the Hölder estimate ‖v‖₄ζ₄ for the mixed term: ‖|v||Xc|‖₂ ≤ 1,664·y|c|, compared with 29.5·181 = 5,300 before.

## 6. Does the inequality close?
**The quadratic term on the explicit part.** b_XX = max_{|c|=1}‖N(Xc,Xc)‖_{Z′} = 1.49·10⁵ (`nl35.py`, 14 leading directions, norm of §3). It comes from a single direction, the slowly decaying amplitude of the vortex street. This direction alone gives 1.49·10⁵, the second 1.3·10⁴, all others less than 10.

**The two norms.** The strong norm is used for (C), for F(ū) and for b_XX. Lemma V of 908 pairs the equation with v itself, so there the force is needed in the weaker dual norm. It enters under a square root only. In the numbers below it may be twice the strong one.

**The inequality.** With |c|² ≤ y(1−y),

b(1−R)² = max_y [4b_XX y(1−y) + 18.3·1,664·y√(y(1−y)) + 4.56(‖ṽ‖₄ + g₄y)²].

‖ṽ‖₄ = 23 at y = 1 by Lemma V with the constants of §5. g₄ stands for the steady part of v, which is still to be bounded (`budget11.py`).

| g₄ | b | allowed ‖F(ū)‖_{Z′} |
|---|---|---|
| 0 | 1.7·10⁵ | 1.5·10⁻⁶ |
| 60 | 1.9·10⁵ | 1.35·10⁻⁶ |
| 120 | 2.1·10⁵ | 1.2·10⁻⁶ |
| 200 | 2.9·10⁵ | 8.6·10⁻⁷ |

A first estimate of g₄ on r < 800: ‖v₀‖₂ ≤ 700y by §5 and ‖∇v‖₂ ≤ 16y give ‖v₀‖₄ ≤ (0.171·700²·16²)^{1/4}y = 68y.

**The computed orbit**, with fine test fields:

| test fields | norm of §3 | old norm |
|---|---|---|
| r < 850, harmonics 0–3, step 1.4 | 1.9·10⁻⁷ | 5.1·10⁻⁷ |
| r < 450, harmonics 0–3, step 1 | 2.8·10⁻⁷ | |
| r < 110, harmonics 0–7, step 0.6 | 1.8·10⁻⁷ | |
| r < 10⁶, steady, step 1.6 up to 1,000 | 1.4·10⁻⁷ | |

So ‖F(ū)‖_{Z′} is about 3·10⁻⁷. It still grows a little with a finer test space, because the orbit is a sum of nine corrections on different meshes (§2).

**The margin is about 4 for g₄ = 60–120 and 3 for g₄ = 200.** In 908 it was 2.2 for g₄ = 60, with a residual that did not hold beyond r = 800.

## 7. What is missing
1. **The steady part of v in the far wake** (the constant g₄, and Proposition S of 908 for the new multiplier). With ε₀ ~ r^{0.8} instead of r the term u₁v₁ is no longer in L², only in L³, where u₁ ∈ L⁶ is the wake deficit. That is enough, because ‖u₁‖_{L⁶(r>ρ)} ≤ 1.6ρ^{−1/4} is small. The cut at r = ρ must not be charged as an L² force, which loses a factor of 100. Treat x as time instead: a force in L¹_xL²_y moves v₁(x,·) in L²_y by at most its norm. This is the next step by hand.
2. **The orbit from scratch on one mesh**, as for the certificates. There this lowered the error by more than ten.
3. **The certificates beyond r = 900** and the orbit beyond r = 10⁶: the tails of the residual.
4. **Rounding.** Enclosures for (A), for the certificates and the orbit, for their residuals, for b_XX and the constants of §5.
5. **An independent check** of the lemmas and the code.

Possible further gain: b_XX comes from one direction. Treating its coefficient by itself, and not through the norm of the whole force, should raise the allowed error again.

## Files
`scripts/a908/`: `gsolve.py` (solver: `SPG` smooth end, `FIL` damping of grid oscillations), `strongnorm.py` (test norm), `certres4.py`, `baseres.py`, `nl35.py` (option `STRONG=1`). `scripts/a909/`: `const9.py`, `mx9.py`, `budget11.py`.
