# 772 — An implicit Kelvin row through an m=0 slope pivot is unstable in the c48U export

What the current m = 0 pivot is. In cv48Ud1.bin (cvec2 mode `dtn1`) the m = 0 pivot is the ψ(R) **value** dof
(index 337, B0 = 1 at R, s = 0), not the slope dof as in 566. So the table A0 prescribes ψ_0(R) = −∫_1^R u_θ dr, an
integral of the whole swirl profile. That explains why m0lib integrates a full 1-D u_θ profile and fits it into
the pivot (769), and why a "match the edge velocity" overwrite through that pivot (771) divided by B1[p] = 5.6e-4
and blew up.

Variant built. A cvec file with mode `dtn` (/tmp/cv48U_dtn.bin; m = 0 pivot = slope dof 338, v1 = 2/3) makes the
GBC row ψ_r(R) = a(t) implicit in the disc solve. a = −u_R/v1, with u_R = Kelvin GK/(2πR), and no 1-D solver (NOF).
cplstep now reads the cvec path from env CVF; floqc.Efwd_inline has KELV=1.

Results:
- Arnoldi (KELV, Kelvin on, 60 matvecs): eight multipliers between 1.14 and 1.28, spread around the circle
  (1.280 pair, 1.278 pair, −1.246, 1.240 pair, 1.135).
- Power growth with Kelvin cut (a ≡ 0: homogeneous u_θ(R) = 0): ≈ 2.2 per period over 6 periods.

So even the homogeneous slope condition is unstable with this export. 566 validated the slope pivot only in
integ9c with the export's boundary term m·v0·LapRᵀ removed and A symmetrised, so that the natural condition is
ω(R) = 0. libdisc's assembly of c48U for the value pivot evidently doesn't carry that change for m = 0. Swapping
the pivot alone is not a valid closure.

Where the m = 0 closure stands:

| closure | outcome |
|---|---|
| value pivot + forced 1-D profile | phase 0.9956, spurious pair 1.22 |
| value pivot + unforced profile | stable, no phase mode |
| value pivot overwritten by edge velocity | blows up |
| slope pivot (implicit Kelvin) | unstable (≥ 1.24, or 2.2 homogeneous) |

Next: before any new closure, check what libdisc's m = 0 natural boundary term is with the dtn file. That is the
566 A-symmetrisation for m = 0: does libdisc apply it, or only CVEC's elimination? If it doesn't, port 566's fix
into libdisc for m = 0 and re-run the slope-pivot variant.

## 772b — With libdisc's M0S mode (Oseen row B on the m=0 vertex test) still unstable; this matches 580
M0S=1 + dtn cvec + Kelvin cut: power growth ≈ 2.2 per period over 6 periods (first step ×13). 580 had already
found that the slope-pivot m = 0 form is worse than the vertex-Dirichlet form even with exact data (2.5 % vs 0.5 %),
and that the weak-form bookkeeping for the slope pivot "is off somewhere": adding the missing Mass boundary term
destroyed it. So the slope route is closed until that weak-form error is found. The vertex-Dirichlet form, ψ₀(R) as
the pivot, is the accurate one (580: 0.57 % with exact data), and m0lib is its model. 769 shows that the model's
separately forced 1-D profile creates the 1.22 pair.

Proposed next closure (580's own plan, made dynamic). Keep ψ₀(R) as the vertex pivot, but drive it from the
**disc's own** swirl instead of a second, separately forced profile:
  A0(t_{n+1}) = −∫₁^R u_θ^{disc}(r, t_n) dr + κ·H·(u_R^{Kelvin} − u_θ^{disc}(R)),
i.e. the disc's identity plus a relaxation of its edge swirl toward the Kelvin value. There is a single m = 0
dynamics, so there is no double-counted forcing. Test on the same two diagnostics, phase multiplier and largest
other modulus, scanning κ.
