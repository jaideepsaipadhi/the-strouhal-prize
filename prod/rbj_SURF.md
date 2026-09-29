# rbj_SURF.md: the jump surface term at r=R in the harmonic-ladder tail bound (item rb-jump-surface-term, prefix rbj)
Mathematics only. The only computation was a <1 s evaluation of the closed forms in sec. 5. No MORNING_RUNS entry.
Tags: [P] proved (under the listed hypotheses), [E] estimate or float input, [O] open.
Notation: tD0_TAIL.md sec. 0-2, ccn_NORMS.md (1.1)-(1.5), dre_DR.md 9b, dim_IMAG.md secs. 2-3.

## 0. Setting
D = {r>1} = A ∪ Γ ∪ E with A = {1<r<R}, Γ = {r=R}, E = {r>R}. u = v on A and u = w (exact Oseen DtN extension, harmonic by
harmonic) on E. Ut = vbar on A and Ut = e1 on E. Norms: X = ||u||_{Z(D)}, Gd = ||grad u||_{Z(D)}, Z = L2(T; L2), harmonics orthogonal.
Jump weight: j(t,θ) := vbar_r(R,θ,t) - cos θ = j_0(θ) + Σ_{m≠0} j_m(θ) e^{imΩt}, real, with j_m = u_m·e_r at r=R (m≠0).
Surface term: Σ(u, u') := (1/2) ∫_T ∫_Γ j u·conj(u') ds dt. Its diagonal value is Σ(u,u) = (1/2)∫∫ j|u|^2 (real).
d_R := sup_{t,θ} (-j)_+ (dre_DR (1)). ρ(Kt) := max(Σ_{m≥2Kt} sup_Γ|j_m|, Σ_{m≤-2Kt} sup_Γ|j_m|) <= σ(Kt).  [P: |j_m| <= U_m]

Integration by parts of the convective terms over A and E (div Ut = 0 on each side, u=0 at r=1, exterior decay) gives [P, dim_IMAG (*)]:
  ∫_D (Ut·grad u)·conj(u') = skew part + Σ(u,u'),  skew part := (1/2)[∫ Ut·grad u·conj u' - ∫ u·(Ut·grad conj u')].   (0.1)

## 1. Trace inequality, explicit constant [P] (dre_DR 9b, extended to Z and to D)
For each t and u(t) in H^1 with u(1)=0: ||u(t)||^2_{L2(Γ)} <= ||u(t)||^2_A + 2||u(t)||_A ||grad u(t)||_A (constant 1, uses r >= 1).
Integrating in t and applying Cauchy-Schwarz in t: ||u||^2_{Γ,Z} <= X^2 + 2 X Gd.  (1.1)   (A-norms <= D-norms.)
The same holds for each one-sided part u± = Q± u (Q± commute with the trace, since it acts pointwise in t).  (1.2)

## 2. Diagonal (Re) contribution, Step 1 of tD0 [P]
Test with u. Re⟨L u,u⟩ = ν Gd^2 + Re⟨u·grad vbar,u⟩_A + Σ(u,u) (Re of the skew part = 0; Re⟨d_t u,u⟩ = 0; E adds νGd_E^2 and no reaction).
Pointwise in (t,θ): j >= -d_R. Therefore, for ALL harmonics of j at once (off-diagonal couplings j_m, m≠0, included, since the sup is over t):
  Σ(u,u) >= -(d_R/2)||u||^2_{Γ,Z} >= -(d_R/2)X^2 - d_R X Gd >= -Δ(η) X^2 - ην Gd^2,  Δ(η) := d_R/2 + d_R^2/(4ην).   (2.1)
Hence  (1-η)ν Gd^2 - (G_s + Δ)X^2 <= Re⟨f,u⟩ <= s := ||f|| X.   (2.2)
  => Gd <= sqrt(s/((1-η)ν)) + sqrt((G_s+Δ)/((1-η)ν)) X.   (2.2')
Remark [P]: the harmonic-by-harmonic alternative, bounding each j_m separately, gives d_R^lad = sup(-j_0)_+ + Σ_{m≠0} sup|j_m| >= d_R.
The pointwise-in-time sup is never worse, so the ladder coupling of the surface term costs nothing beyond d_R.
Remark [P]: the jump is one-sided in its effect. Only (-j)_+ enters, so outflow where j>0 helps and is discarded.

## 3. Imaginary part with the sign test, Step 2(a)/(b) of tD0 [P]
Test with Su = u+ - u-. Two equivalent bookkeepings:
 (i) No integration by parts (the tD0 route). The convective terms are bounded as whole integrals over D:
   |⟨Ut·grad u±,u±⟩_D| <= max(a,1) X± Gd±, and cross |⟨vbar·grad u∓,u±⟩_A| <= Σ_{m≥2Kt} U_m ||grad u∓|| ||u±||.
   The surface term is contained in these integrals, so it adds NOTHING to Step 2. The exterior gives +KtΩ||w±||^2 (mass,
   helpful: dim_IMAG sec. 3) and the term e1·grad w, which is covered by max(a,1) with a = 1.381 >= 1.
 (ii) With (0.1). Diagonal: Σ(u±,u±) is real, so Im Σ = 0 exactly (the jump contributes nothing to Im, as in dim_IMAG).
   Off-diagonal: Σ(u,Su) = Σ(u+,u+) - Σ(u-,u-) + Σ(u-,u+) - Σ(u+,u-), and for real j the last pair equals i·Im[∫∫ j u-·conj u+].
   Only harmonics j_m with |m| >= 2Kt connect k <= -Kt with k >= Kt (j_0 preserves k), so
   |Im Σ(u,Su)| <= ρ(Kt) ||u-||_{Γ,Z} ||u+||_{Γ,Z} <= (ρ/2)(X^2 + 2X Gd)  by (1.2) and C-S in R^2.   (3.1)
   Route (ii) is strictly worse than (i), because the skew part must still be bounded by a X Gd. Use (i).
So Step 2 is unchanged:  s >= KtΩ X^2 - a' X Gd - G' X^2,  with a' := max(a,1) + σ, G' := G + τ (tD0 sec. 1).   (3.2)
If route (ii) is used anyway: a' -> a' + ρ and G' -> G' + ρ/2, with ρ <= σ ~ 1e-140 [E], so this is invisible.

## 4. Result (tD0 Theorem T with the jump) [P given the hypotheses in sec. 6]
Fix η in (0,1). Set
  Y0'(η) := G' + a' sqrt((G_s + Δ(η))/((1-η)ν)),   b'(η) := a'^2/(4(1-η)ν),   μ' := KtΩ - Y0'(η).
If μ' > 0, then D0 = Q0 L Q0 (glued, exact DtN) is invertible on Ran Q0 with the norm X, and
  (4.1) ||D0^{-1}|| <= δ0'(η) := min_{0<ε<μ'} (ε + b')/(ε(μ' - ε)),   ε* = -b' + sqrt(b'^2 + b'μ'),
  (4.2) ||grad D0^{-1}|| <= δ1'(η) := sqrt((δ0' + (G_s+Δ)δ0'^2)/((1-η)ν)).
Proof: insert (2.2') into (3.2), apply Young a' X sqrt(s/((1-η)ν)) <= εX^2 + b's/ε, and close as in tD0 Step 3. (4.2) follows from (2.2)
with s <= δ0'||f||^2. The adjoint (for surjectivity) has boundary weight -j + (flux of -Ut) and the same d_R (dim_IMAG / tD0 Step 4;
H_DtN* inherited [O]). One may take inf over η; η is a free parameter of the proof. [P]
Changes against ccn/tD0: G_s -> G_s + Δ inside the square root and in δ1'; ν -> (1-η)ν in b', δ1', and inside the square root.
Nothing is added to G'. The jump never enters additively. This replaces the unproved H_DtN of ccn sec. 0 for the
surface part (the exact DtN form itself is handled by dim_IMAG). [P]

## 5. Reconciliation with dim_IMAG and numbers [E]
dim_IMAG's Y0(η) = G0 + U0 sqrt((G0+Δ)/((1-η)ν)) is (4) with G' = G_s = G0 = 2.62, a' = U0 = 1.18, σ = τ = 0. The formulas agree exactly. [P]
Δ check (d_R=0.197, ν=0.04, η=0.2225): 0.0985 + 0.038809/0.0356 = 1.1886. This matches Δ = 1.1885 (rounding). Y0' = 15.678, Y0'/Ω = 40.99.
b' = 1.3924/(4·0.7775·0.04) = 11.19. Model constants [E]; η = 0.2225 minimises Y0', not δ0':
| Kt | μ' | δ0' | δ1' |
|---|---|---|---|
| 45 | 1.53 | 20.3 | 226 |
| 50 | 3.45 | 4.33 | 49.4 |
| 60 | 7.27 | 1.10 | 13.6 |
| 70 | 11.10 | 0.529 | 7.16 |
| 90 | 18.75 | 0.221 | 3.62 |
FLAGS: (1) ccn's table uses ν = 0.02 and Y0 = 19.57 (grid sups of the old FD orbit). dim_IMAG/nul_ETA use ν = 0.04 (= 2/Re, diameter 2)
and model G0 = 2.62. The two tables are NOT comparable. ν = 0.04 is the correct value for diameter 2. [E, bookkeeping]
(2) The true wall G >= 6.82 (ccn 2.2) is not in G0 = 2.62. With G' = G_s = 6.82, Y0' rises by about
4.2 + 1.18·(sqrt((6.82+Δ)/0.0311) - sqrt((2.62+Δ)/0.0311)) ≈ 4.2 + 5.4 ≈ 9.6, which is about +25 harmonics [E, rough].
(3) a' must be max(a,1), because the exterior convects with e1. a = 1.381 > 1 already.

## 6. Status
[P] Trace inequality with constant 1 in Z (1.1)-(1.2); the diagonal lower bound (2.1) that covers ALL time-harmonic couplings of j
through d_R; Im-contribution of the jump = 0 on the diagonal; the off-diagonal jump coupling needs |m| >= 2Kt and is ≤ ρ ≤ σ, or it is
exactly absorbed (route (i)); Theorem (4.1)-(4.2) with explicit Y0', δ0', δ1'; exact agreement with dim_IMAG.
[P|c] Hypotheses: exact exterior Oseen DtN (not the omann.py rows [O]); H_DtN* for the adjoint [O]; closedness of D0 (ccn) [O-minor];
d_R enclosed only under (H-X) of dre_DR [O].
[E] d_R = 0.197 (band 0.15-0.30); G0, U0 model constants; the table in sec. 5; ρ ≈ 0.
OPEN: the certified d_R^app (needs a converged spectral orbit); the weighted-trace idea of dre_DR sec. 7 (effective d ~ F/(2πR)) would shrink Δ
but needs an H^{1/2+} trace on Γ that H^1 does not give.
