# 08 — Leaf EXT-BDRY: the exterior k = 0 boundary/interface term (x̄-free)

2026-09-27. Parameters: Re = 65, ν = 2/65, a = 1/(2ν) = 16.25, R₁ = 100, W(x)² = (1+|x|)(1+s(x)), s(x) = |x| − x₁.
Scripts (new, in `final_proof/scripts/`): `extbd_cert.py` (certificate, 57 s), `extbd_tail.py` (arb tail, <1 s), `extbd_repcheck.py` (sanity check of the representation, 100 s), `extbd_float.py` and `extbd_majchk.py` (float exploration). Log: `scripts/extbd_cert.log`.

## 0. Result

**The pure trace-norm version of EXT-BDRY (solve the exterior Dirichlet problem with data g on r = 100 and bound it by a norm of g) is NOT closed here.** §1 explains why each available route either needs the DtN map (the open DtN-k0 leaf) or has no explicit constant.

**Replacement (PROVED + COMPUTED-RIGOROUS).** The exterior field needs no Dirichlet solve at all. It is given exactly by a whole-plane Oseen convolution of
- the flux χF, and
- a source supported in the overlap annulus A = {98 ≤ r ≤ 99}, which lies inside the spectral interior (r ≤ 100).

With a radial ramp χ (0 for r ≤ 98, linear on [98, 99], 1 for r ≥ 99):

  **sup_{r ≥ 100} W|v| ≤ 25·n_v + 19.5·n_q + 2.49e3·sup_{r ≥ 98} W²|F|,**

where
- n_v := sup_{98 ≤ r ≤ 99} W|v|;
- n_q := sup_{98 ≤ r ≤ 99} W|pI − F|_F (p may be normalised by any additive constant).

The last term is the existing whole-plane bound of 07 §9. The first two terms replace "EXT-BDRY". The same formula evaluated on r = 100 is the interior's Dirichlet datum, so it also bounds the trace g.

Status:
- Representation and coupled-system equivalence: PROVED (§2–3).
- 25 and 19.5: COMPUTED-RIGOROUS. Float64 interval branch and bound with outward padding, plus an arb tail (§4). This is not arb end to end; see A5.
- Float "true-kernel" values: C_q ≈ 18.2 and C_v ≈ 20. The rigorous bounds are within 7–25% of these.

## 1. The trace route: why it is not taken (honest GAP)

1. **Separable (Lamb) basis.** The general decaying exterior solution is v = ∇φ + ∇χ − 2aχe₁, where φ is harmonic (r^{−|m|}e^{imθ}, log r, θ) and χ = e^{ax₁}Σc_mK_m(ar)e^{imθ}. On r = R₁, e^{ax₁} = Σ I_n(aR₁)e^{inθ} with aR₁ = 1625, so the angular modes of χ couple through factors spanning e^{±1625}. The Fourier-mode system for (φ_m, c_m) given g_m is therefore ill-conditioned by e^{3250}. No usable a-uniform trace estimate comes out of it.
2. **Green / layer potentials.** The exterior Green formula needs the Cauchy pair (g, traction). The traction of the decaying solution is Λg, the exterior DtN map, and bounding Λ is exactly the open DtN-k0 leaf. A pure single- or double-layer ansatz needs a certified inverse of a boundary integral operator at aR₁ = 1625, with an upstream boundary layer of width ~1/a = 0.06. That is not script-sized.
3. **Maximum-modulus bound sup W|v| ≤ C sup|g|.** Agmon–Miranda-type estimates exist for Stokes/Oseen in smooth domains, but I know of no explicit constant, least of all one uniform in the thin upstream layer.

So a clean bound in a trace norm of g alone is not available to me. That form of the leaf remains a GAP. The overlap route below avoids the Dirichlet solve and uses only quantities the interior already has on 98 ≤ r ≤ 99.

## 2. Overlap representation (Theorem 1, PROVED)

**Setting.**
- 𝔈 is the 2-D Oseen tensor of 07 §6, and N = (2π)^{-1}log|z|.
- χ(r) = 0 for r ≤ ρ₁ = 98, χ = (r − 98)/(δ/2) on [98, 99] (so δ = 2), and χ = 1 for r ≥ ρ₂ = 99.
- Then ∇χ = e_r on (98, 99), and Δχ = [δ_{r=98} − δ_{r=99}] + 1/r on (98, 99), as a measure.

**Hypothesis (H).** (v, p) is smooth in r > 97 with
- ∂₁v − νΔv + ∇p = ∇·F and div v = 0 there;
- sup_{r ≥ 98} W|v| < ∞, p tempered, and sup_{r ≥ 98} W²|F| < ∞.

**Theorem 1.** Under (H), for every |x| ≥ 99,

  v(x) = [∇𝔈 ∗ G](x) + [𝔈 ∗ f](x) + [∇N ∗ h](x),

where
- G = χF − 2ν v⊗∇χ,
- f = v∂₁χ + νvΔχ + (pI − F)∇χ,
- h = ∇χ·v,
- (∇𝔈 ∗ G)_i = ∫∂_{x_j}𝔈_{ik}(x−y)G_{kj}(y)dy.

**Proof.**
1. **u = χv satisfies a whole-plane system.** Let u = χv and π = χp. Using χ∇·F = ∇·(χF) − F∇χ and −νΔ(χv) = −ν(χΔv + 2(∇χ·∇)v + vΔχ) = −νχΔv − 2ν∇·(v⊗∇χ) + νvΔχ,

  ∂₁u − νΔu + ∇π = ∇·G + f,  div u = h   on ℝ²

  (distributionally; χ is Lipschitz and Δχ is a measure).
2. **U solves the same system.** Let U be the right-hand side of the theorem.
   - 𝔈 solves (∂₁ − νΔ)𝔈 + ∇P = δI with div 𝔈 = 0.
   - ∇N∗h solves the system with pressure −∂₁N∗h + νh, since (∂₁ − νΔ)∇N∗h = ∇(∂₁N∗h − νh).

   Hence U solves the same system with some pressure.
   - The integrals converge: f and h are compactly supported, and they sit at distance ≥ 1 from every |x| ≥ 100 (for 99 ≤ |x| < 100 the kernels are locally integrable).
   - G is covered by 07 §9.
3. **Liouville.** w = U − u solves the homogeneous Oseen system on ℝ² and is bounded. It tends to 0: |u| ≤ C/W ≤ C(1+|x|)^{-1/2}, and U → 0 by §4.
   - Take the curl: (∂₁ − νΔ)curl w = 0. The symbol iξ₁ + ν|ξ|² vanishes only at ξ = 0, so curl w has Fourier support {0}.
   - Then Δw = ∇^⊥curl w has Fourier support {0}, so ŵ does too. Hence w is a polynomial.
   - A bounded polynomial that tends to 0 is 0.

**The pressure constant is irrelevant.** ∫𝔈(x−y)c∇χ(y)dy = c∮_{|y|=L}𝔈(x−y)n ds for every L > |x|. This is the flux of the divergence-free columns of 𝔈, and it equals 0 because div 𝔈 = 0 distributionally on the disc. So n_q may use any normalisation of p. ∎

**Numerical check** (`extbd_repcheck.py`). The formula was evaluated by quadrature for the exact Oseenlets (force e₁ or e₂ at 0, with p = y_k/(2π|y|²), F = 0). At x = (150, 3), (−120, 40), (100.5, 0), (30, 99.9) and (400, −7), it reproduces 𝔈(x)e_k to all 8 printed digits. This confirms the signs and every term (including the χ″ circle terms).

**Remarks.**
- The m = 0/1 content is explicit. ∫f = the total momentum flux through the annulus (drag and lift). It gives the Oseenlet part 𝔈(x)∫f, which decays like W^{-1} and is included in the constants.
- ∫h = Q (the net flux) = 0 for the true flow. It is not used, because the ∇N kernel is bounded against W anyway: W(x)/|x| ≤ √2.

## 3. The coupled problem (Theorem 2, PROVED)

**Replacement BC.** Replace the interior's k = 0 exterior boundary condition at r = 100 by the nonlocal Dirichlet condition

  v_int|_{r=100} = T[v_int, p_int, F]|_{r=100},  where T is the right-hand side of Theorem 1,

- with (v_int, p_int, F) used on 98 ≤ r ≤ 100,
- and with F_ext used for r > 100;
- and set v_ext := T on r > 100.

**Theorem 2.** The glued field solves the full problem, smoothly across r = 100.

**Proof.**
- Let Y = T − χv_int on the disc B₁₀₀, with χv_int := 0 for r < 98.
- In r < 98, T is a homogeneous Oseen field: no sources, and the cylinder is irrelevant to T.
- In 98 ≤ r < 100, the sources of T are exactly L(χv_int) + ∇(χp_int), because v_int solves the PDE there.
- So Y solves the homogeneous Oseen system on all of B₁₀₀, with Y = 0 on r = 100.
- Energy: ν∫|∇Y|² = −½∫∂₁|Y|² = 0, so Y ≡ 0.
- Hence T = v_int on 99 ≤ r ≤ 100. T solves ∂₁T − νΔT + ∇Π = ∇·F on r > 99, so the glued field is a smooth solution.
- Conversely, by Theorem 1 every true solution satisfies the coupled system. ∎

**Uniqueness in the class.** For the exterior homogeneous problem with F = 0, Theorem 1 gives v, ∇v = O(W^{-1}), O(W^{-2}) and p = O(|x|^{-1}), because only compact sources remain. The energy flux through |x| = L then tends to 0:
- ∮|v|² ≲ ∮W^{-2} ds = O(L^{-1/2}),
- ∮|p||v| → 0,
- ∮|∇v||v| → 0.

So the standard energy argument applies: with no-slip at r = 1 and v → 0, the solution is v ≡ 0. The decaying solution in {sup W|v| < ∞} is therefore unique. (This is the exterior-uniqueness input T2 needs; it is x̄-free.)

## 4. Constants (COMPUTED-RIGOROUS)

### 4.1 Kernel majorants for |z| ≥ 1 (all pairs here have |x−y| ≥ 100 − 99 = 1)

- **Φ₀ (for 𝔈), Lemma K0, PROVED from DLMF 10.40(ii).** Write x = a|z|, E_n = e^xK_n(x), and use e^{az₁}K_n(a|z|) = e^{−as}E_n.
  - Frobenius split: |𝔈|_F ≤ (a/π)e^{−as}E₀ + √2|∇h|, with |∇h| ≤ (1/|z| + |∇g|)/(2π).
  - Exact identity: |∇g|² = a²e^{−2as}[(E₁−E₀)² + (2s/|z|)E₀E₁].
  - Bessel bounds: E₀ ≤ √(π/2x); 0 ≤ E₁ − E₀ ≤ √(π/2x)/(2x); E₁ ≤ √(π/2x)(1 + 3/(8x)).
  - Result: Φ₀ = e^{−as}√(π/2x)[a/π + √2/(4π|z|)] + (√2a/2π)√(π/2x)√(2/|z|)√(1+3/(8x))·√s e^{−as} + √2/(2π|z|).
  - Float check (`extbd_majchk.py`, 2e6 points): true/majorant ≤ 1 + 4e-16. Equality holds in the pure-potential sector.
- **Φ₁ = 8.40·W(z)^{-2}** for |∇𝔈|_F. This is the 07 §7 certificate (full Frobenius, with weights 1, 2, 1 on the E₁₂ components).
- **Φ_N = 1/(2π|z|)** = |∇N|.

### 4.2 Reduction

Use |v(y)| ≤ n_v/W(y) and |pI − F| ≤ n_q/W(y) on A, and |∂₁χ| ≤ |∇χ| = 1 on (98, 99). Define

  I_K(x) = ∫_{98}^{99}∮_ρ Φ_K(x−y)W(y)^{-1} ds dρ,  I_K^ρ(x) = ∮_ρ Φ_K W^{-1} ds.

Then

  W|v − ∇𝔈∗(χF)| ≤ Q_v(x)·n_v + Q_q(x)·n_q,

with
- Q_v = W(x)[(1 + ν/98)I₀ + ν(I₀^{98} + I₀^{99}) + 2νI₁ + I_N];
- Q_q = W(x)I₀.

### 4.3 Certificates

**Region 100 ≤ |x| ≤ 10⁶** (`extbd_cert.py 25 19.5`). Branch and bound over polar x-boxes, using the x₂ → −x₂ symmetry to restrict to θ ∈ [0, π].
- For each box, the y-integrals are bounded cell by cell over a covering partition: φ ∈ [−π, π] is split adaptively, ρ into 4 cells, plus the two circles.
- On each cell:
  - |z| and s are enclosed from below; s uses max(|z|_lo − z₁^hi, (z₂²)_lo/(|z|+z₁)^hi) and |z| ≥ 1.
  - √s·e^{−as} is bounded by its maximum over [s_lo, s_hi].
  - W(x) is taken at the box's upper corner, and 1/W(y) from below.
- Padding: 1e-15 on trigonometric enclosures, 1e-12(1+|z|) on s, 1e-13 relative on |z|, and ×(1 + 1e-9) at the end.
- Result: 17,414 box evaluations, 9,443 leaves, 0 unresolved, 57 s. **sup Q_v ≤ 25.0 and sup Q_q ≤ 19.5.**
- Where the maxima sit:
  - Q_v: at the ring, R ∈ [100.25, 100.5], θ ≈ 1.32 (just behind the top, where the ring's own wakes graze x).
  - Q_q: far wake, R ≈ 4.8e5, θ ≈ 0.

**Tail |x| ≥ 10⁶** (`extbd_tail.py`, arb). Write t = |x₂| = 99 + u√R.
- **Case x₁ ≥ 0.**
  - Weight: W ≤ √((1+R)(1+t²/R)).
  - Kernel: s(z) ≥ u²/(2(1 + 99/R_T)) and |z| ≥ R − 99.
  - This gives an R-uniform 1D bound G(u). It is enclosed on 3000 u-cells over [0, 3], and it is decreasing for u ≥ 3.
- **Case x₁ < 0.** By subadditivity s(z) ≥ s(x) − s(y) ≥ R − 198, so the wake part is below 1e-100.
- **Potential parts.** These come from W ≤ √((1+R)(1+2R)).
- **Φ₁ term.** Here s(z) ≥ s(x) − 198 gives ≤ 8.4√(199(1+R))/(R − 98).
- **Circle integral.** ∮_ρ ds/W(y) is increasing in ρ (the log-derivative is ≥ 0), with closed form (ρ/√(1+ρ))·4K(2ρ/(1+2ρ))/√(1+2ρ). At ρ = 99 it is 11.3319.
- **Result: Q_v ≤ 19.50 and Q_q ≤ 18.34.** Both are below the finite-region values.

**⇒ C_v := sup_{|x|≥100} Q_v ≤ 25 and C_q ≤ 19.5, COMPUTED-RIGOROUS.**

### 4.4 Float comparison (INDICATIVE, true kernel)

- The far-wake limit of W·I₀ is (a/2π)^{1/2}·11.33 = 18.2, so C_q is essentially attained at infinity.
- Near the ring the true W·I₀ is ≈ 14.5, W·I₁ ≈ 31 (for the c_E majorant) and W·I_N ≈ 2.9.

The rigorous constants are therefore tight to about 7% (C_q) and about 25% (C_v, where the loss is the ρ-cell width 0.25 near the ring and the c_E majorant).

For contrast, with the unweighted data norm sup_A|v| the float constants are ≈ 1.5e3 (Q₀) and ≈ 3e3 (Q₁). That is simply the factor W ≈ 10–142 on the ring. Use the W-weighted norms.

## 5. What the interior must deliver, and compatibility

1. **n_v = sup_{98≤r≤99} W|v|.** This is the X_ext norm continued 2 units inward. The spectral ring interior gives v = ∇^⊥ψ, and W is an explicit smooth weight between ≈ 10 and 142 on A. So this is deliverable (for example coefficient ℓ¹ × max W on each θ-sector, or a direct sup enclosure).
2. **n_q = sup_{98≤r≤99} W|pI − F|_F.**
   - F on A is the interior's momentum flux (v⊗v, cross-harmonic and base coupling), which is available.
   - **p is new.** The interior is in vorticity form, so p must be reconstructed on A from ∇p = ∇·F − ∂₁v − ν∇^⊥ω. That is a line integral in θ and r, and the additive constant is free (§2). This is a new interior functional and it needs its own enclosure: a **small new item, P-REC**.
3. **sup_{98≤r≤100} W²|F|** feeds the whole-plane term. This is the interior part of χF.
4. **Structural change.** The DtN-k0 row is replaced by the nonlocal Dirichlet row of Theorem 2. Note what this does and does not give:
   - Its x̄-free operator bound is exactly C_v and C_q above.
   - It is **not** a contraction by itself: T restricted to r = 100 equals v_int exactly on true solutions, so there is no Neumann series.
   - The interior linear operator with this boundary row must still be inverted with a certificate. That is part of ANNULUS / B2, which need x̄.
   - Injectivity is provided by Theorem 2 together with the uniqueness argument of §3.
5. **Compatibility.** The overlap needs the interior domain to contain 98 ≤ r ≤ 100, and the spectral ring does (r ≤ 100). Nothing uses a trace norm stronger than a weighted sup, and no Hölder or Fourier-decay condition on g is needed.

## 6. Self-referee (every assumption)

- **A1 (H).** v and p are smooth on r > 97; sup_{r≥98} W|v| < ∞; p is tempered; sup_{r≥98} W²|F| < ∞; the PDE holds on r > 97, with the interior F inside r ≤ 100. For the production solution this is the X-norm plus interior smoothness.
- **A2.** c_E ≤ 8.40 (07 §7, accepted by referees) is used as Φ₁ at |z| ≥ 1, with the full Frobenius norm.
- **A3.** The whole-plane bound 2.49e3 (07 §9: Lemma C, c_E, c₀) is used unchanged for the χF term. Its data now start at r = 98, not 100.
- **A4.** The DLMF 10.40(ii) sign and size of the remainder, for K₀ at ℓ = 1 and K₁ at ℓ = 1, real x > 0. These are the same inputs as 07 and xk0 Lemma W.
- **A5.** The branch and bound is float64 interval arithmetic with explicit outward padding, not arb. It assumes glibc exp, sqrt and cos have error ≤ 1 ulp; the padding is ≥ 1e3 times the worst accumulated rounding. The tail uses arb. Upgrade path: rerun the ~200 near-critical boxes in arb.
- **A6.** The ramp χ is only Lipschitz. The distributional identities hold because Δχ is a finite measure and v is smooth; the circle terms are verified in §2.
- **A7.** Liouville (Fourier support at 0) and the interior-disc energy uniqueness are both proved in-line. The exterior energy uniqueness uses decay derived from Theorem 1 itself, with F = 0.
- **A8.** This is the k = 0 mode only, about e₁. The C3 coupling (v̄⊗v) remains inside F and is unchanged. The k ≠ 0 exterior is not addressed.
- **A9.** n_q requires the pressure reconstruction P-REC (new, x̄-free, small).
- **A10.** The trace-only form of EXT-BDRY (bound by a norm of g alone) is **not proved**: see §1, which remains a GAP. The leaf is instead closed in the overlap form, and this changes the interior BC row (§5.4). That change should be reflected in 02 by the ledger owner. This file does not edit 02.

**Verdict.** EXT-BDRY is CLOSED in overlap form: C_v ≤ 25 and C_q ≤ 19.5, COMPUTED-RIGOROUS (modulo A5), with the representation PROVED. The trace form is a GAP. New small item: P-REC. The interior with the new nonlocal Dirichlet row is folded into ANNULUS / B2, which need x̄.
