# 207 — E_int trace part computed exactly (free OU propagator); Fix(S) restriction of the Newton ball
Inputs: 200 §3 and Referee 200, A_ROUND4 rounds 16–24, 26_FIXS, 17 §6, 189 §2, gal_fourier.S_apply. Scripts (scratchpad a207/):
`cfree.py N` (free-part BS functional, circle scan), `cfree_ref.py` (grid ×2), `tail.py` (n ≤ 241 + decay fit), `fixs_check.py`.
Constants: ν = 2/65, R₀ = 200, ε₀ = 0.155052 (199), ‖T̃‖ = 1.6754, Γ_g = 4.0086, Γ_int = 1.4330 (195/200).

## 1. E_int back-reaction, trace part. Status: **REDUCED** (constant CLOSED (IND); split of b0 and (R-b) still named inputs)

**Split (exact, linear).** Per Referee 200, the loop input splits as φ = φ0 + k1, where
- φ0 = e^{τL}h is the free part, with h = φ(τ₀,·) the interface trace (interior output) and L = ∂²_η + (η/2)∂_η + 1. This is the
  parabolic-Oseen model in φ = xν^{½}ω, η = y/√(νx), τ = ln(x/R₀), derived from ω_x = νω_yy;
- k1 has zero data at τ₀ and source S + (−ε₀T̃φ0) + (ellipticity/deficit defects). All the model errors are pushed into k1's source.
The time weight of 200 Step 2 applies to all of k1, including the part that the trace itself drives through ε₀T̃φ0. It does not apply to φ0.

**φ0 is explicit.** In H (weight e^{η²/4}) L is self-adjoint with eigenpairs e_n = e^{−η²/4}He_n(η/√2)/‖·‖ and λ_n = (1−n)/2.
I checked n = 0 and n = 1 by hand. On the odd class (n = 1, 3, …) we have λ ≤ 0, so ‖φ0(τ)‖_H ≤ ‖h‖_H: the n = 1 dipole is constant in
τ and the other modes decay. Hence u_ind[φ0](z) = Σ_{n odd} a_n b_n(z), with h = Σ a_n e_n and

  b_n(z) = (2π)^{-1} ∫_{R₀}^∞ dx′ x′^{-½} (x′/R₀)^{(1−n)/2} ∫ K(z − (x′, √(νx′)η)) e_n(η) dη,

so ‖h ↦ u(z)‖_{H→ℝ²} = σ_max[b_n(z)]_{2×n}. This is the exact functional: no Cauchy–Schwarz per slice, and the coherent integral over
slices replaces Σ_x‖K_x‖. u_ind is harmonic in |z| < R₀ and |u| is subharmonic, so the sup over the disc is taken on |z| = R₀.

| θ (z = R₀e^{iθ}) | 0 | 1e-3 | 1e-2 | 3e-2 | 0.1 | 0.3 |
|---|---|---|---|---|---|---|
| C_free(θ), n ≤ 41 | 3.159e-2 | 3.150e-2 | 2.750e-2 | 1.677e-2 | 3.85e-3 | 1.25e-3 |
| of which s < 0.13 | 2.0e-3 | 2.0e-3 | 1.3e-3 | 6.9e-4 | 2.7e-5 | 2.8e-6 |

The maximum is at the contact point θ = 0. **Convergence at θ = 0:**
- n ≤ 41 / 121 / 241 gives 0.031586 / 0.032078 / 0.032263.
- |b_n| ≈ 3.44e-4 (n/239)^{-0.8}, from the fit at n = 81…239. The tail estimate for n > 241 is ≤ 2.8e-5 in squared norm (exponent 0.75,
  the worse case), giving **C_free = 0.0327**.
- Doubling the grid (s: 1400 points; y: 3000 per side) changes the value by −3e-4 relative. |b_1| = 0.02638: the dipole mode alone
  carries 65% of the norm².

**The contact region is no longer dominant.** The part s < 0.13 is 2.6e-3, about 8% of the total. Under Cauchy–Schwarz it was ≈ 50% of
0.176. The per-slice density ~s^{-1/2} was a Cauchy–Schwarz artefact: the coherent kernel ∫K ds near the contact point is only
log-singular.

**k1 driven by the trace:** 7.87e-4 · Γ_g · ε₀‖T̃‖ = 7.87e-4 · 4.0086 · 0.2598 = **8.2e-4** per unit ‖h‖_H. This is conditional on (R-b),
the same as 200.

**New constants (per unit sup‖·‖_H):**
| part | old (200 / Ref.) | new |
|---|---|---|
| trace/free φ0 (non-vanishing at τ₀) | 0.176 (C_odd) | **0.0327** (exact functional, IND) |
| k1 from trace (−ε₀T̃φ0) | in 0.176 | 8.2e-4 (R-b) |
| k1 from S | 7.9e-4·Γ_g sup‖S‖ (R-b) | unchanged |
| **C_tr := total per unit ‖h‖** | 0.176 | **0.034** |

**Coefficient of E_int in Lip_int units.**
- (i) Neumann form, b0 not split. This takes ‖h‖_H ≤ b0·Lip_int and Γ_g sup‖S‖ ≤ b0·Lip_int; each holds because both are pieces of the
  b0 chain. The result is E_int^BS ≤ (0.0327 + 8.2e-4 + 7.9e-4)·89 = **3.05·Lip_int**, compared with 15.7 (0.176·89) and 24.1 (0.2706·89).
  Round-24 rescale: 430·0.0343/0.265 = **56** against the target 0.15. **Still binding**, by ×370. Before this doc it was 2.9e2 (×1.9e3).
- (ii) Trace part moved into the interior operator. B_tr := C_adv·BS∘e^{τL}∘γ_{R₀} maps the interior to itself: the trace h is the
  interior's own output, and e^{τL} is explicit. The interior certificate can invert L_int + B_tr directly; B_tr has norm
  ≤ 0.0327·‖γ‖_{X̂→H}·‖C_adv‖ and is a smooth rank-structured boundary term. The Neumann smallness then carries only k1:
  7.9e-4·Γ_g sup‖S‖ + 8.2e-4‖h‖ → about **0.07·Lip_int + 8.2e-4·‖γ‖**. The round-24 rescale is ≈ 1.3, still > 0.15.
- **Verdict:** E_int stays binding for the three-region Neumann coupling on every route. The round-24 decision (the DtN-coupled
  certificate) stands. In the DtN architecture E_int disappears as an item. The Biot–Savart model-error piece of η₀ drops by the same
  factor 0.176 → 0.034 (×5.2) on the trace part.

**Remaining inputs (named):**
- (T-a) h ∈ H. The trace needs Gaussian η-decay: interior traces on |y| ≤ 22.6 plus Lemma T off-wake. This is an interior output.
- (T-b) The 2×241 truncation plus tail fit is float. For arb, bound the tail |b_n| ≲ C n^{-3/4}, e.g. by integrating by parts in s on
  the log-kernel. **POD not needed**: the arb version is one enclosure per n with a rigorous tail.
- (R-b) from 200 is unchanged.
- The split b0 = b0_tr + b0_S is not needed for (i), but it is needed to use the smaller coefficient in (ii).

## 2. Fix(S) restriction of the Newton ball. Status: **CLOSED** (structure, continuum and Galerkin); orbit check **CLOSED (IND)**

**Convention (pseudoscalar).** Take S(x₁,x₂,t) = (x₁,−x₂,t+T/2) with u ↦ (u₁,−u₂)∘S and ψ, ω ↦ −ψ∘S, −ω∘S. Then
ω_k(x,y) = (−1)^{k+1}ω_k(x,−y):
- k = 0 and even k: ω_k is odd in y;
- odd k: ω_k is even in y.
This agrees with 17 §6 and with gal_fourier's (Sc)[k,m] = −(−1)^k c[k,−m]. The ASM §2.1 text had the parities swapped (a typo, CONFIRMED in 17);
ASM_LEDGER C10 is CLOSED. Nothing in this doc used the swapped wording.

**(a) F maps Fix(S) to Fix(S).**
- Continuum: NS is invariant under reflection and time shift. The cylinder and the inflow e₁ are reflection-symmetric, and the
  equation is autonomous. The ring/DtN rows commute with θ ↦ −θ because the symbols depend on |m|. The phase and drag rows are
  S-invariant for every x (26 §3). Hence F∘S = S∘F. [PROVED]
- Galerkin (fixs_check.py): on a random non-symmetric state (‖Sc − c‖/‖c‖ = 1.42, size 8,6,6,3, Re 65, bc rows on),
  ‖R(Sc) − S R(c)‖/‖R‖ = **4.9e-16**, and S² = I exactly. The gal products are alias-free, so the spec_core aliasing defect (26 §2) is
  absent in this pipeline. [MEASURED]

**(b) Legitimacy.**
- A := A_S = ½(A + SAS) keeps every bound (26 §4), and T = I − AF maps Fix(S) into itself.
- Fix(S) is closed, so B(x̄,r) ∩ Fix(S) is complete and Banach applies. A zero there is a zero of the full F, i.e. a genuine
  time-periodic solution.
- ∂_τx̄ ∈ Fix(S) because S commutes with ∂_τ, so the phase row is still needed inside Fix(S).
- **Uniqueness holds only in B(x̄,r) ∩ Fix(S).** Symmetry-broken zeros are neither excluded nor claimed; 00_THEOREM must say this (26 §5).
- Side benefit: S-odd Floquet/kernel directions are excluded from DF|_{Fix(S)}.

**(c) Orbit data.** Check ‖A − σA(−θ)‖/‖A‖, with σ = −1 for OM0/PS0 and +1 for OM1/PS1. θ ↦ −θ is the exact index map j ↦ −j.

| file | OM0 | PS0 | OM1 | PS1 |
|---|---|---|---|---|
| R100 h0.0299 N192 | 7.4e-16 | 4.1e-16 | 2.8e-15 | 1.9e-15 |
| R100 h0.01495 N384 / h0.0598 N96 | 7.4e-16 / 7.2e-16 | 4.1e-16 | 2.9e-15 / 2.6e-15 | ≤2.0e-15 |
| R40 (3 files) | ≤7.4e-16 | ≤4.2e-16 | ≤2.8e-15 | ≤1.8e-15 |

The opposite parity gives 2.00 in every case, so the sign convention is confirmed: OM0 is odd and OM1 is even. Caveat: the data were
written through P_S. This confirms the convention and the storage, not dynamical symmetry.

**(d) What "∫φ₁dη = 0 on every slice" needs, exactly:**
1. x̄ ∈ Fix(S). Then DF(x̄) and the k = 0 exterior linearisation commute with the reflection: the mean flow has ū₁ even and v̄ odd.
2. NK is posed on Fix(S), so every element of the ball has an odd **k = 0** (and even-k) vorticity at every x. Slices x = const are
   reflection-invariant, so ∫ω₀dy = 0 exactly on each slice.
3. Each group-A piece is separately odd: the free part e^{τL}h (L preserves parity), k1 (source S and ε₀T̃φ0, with T̃ built from the
   even deficit), and the repair εT₀k1. This is needed because the cancellation and the functional of §1 are applied per piece.
4. **The statement is false for odd k.** ω_k is even there and ∫ω_k dy = C_k ≠ 0 (the round-21 circulation flux). So the odd-class
   cancellation (0.176) and the §1 functional (odd e_n only) are k = 0 / even-k results. The odd-k back-reaction needs the even
   class, with the n = 0 mode (λ = +½, growing) and the C_k flux rows.

## Summary
| item | status | key numbers |
|---|---|---|
| 1 trace part of E_int | REDUCED; constant CLOSED (IND) | exact free functional C_free = 0.0327 (contact s<0.13 only 8%); + k1-from-trace 8.2e-4 ⇒ C_tr 0.034 (was 0.176) |
| 1 E_int in Lip_int | still BINDING | 3.05·Lip_int (was 15.7/24.1); round-24 rescale 56 vs 0.15 (was 2.9e2); interior-absorbed route ≈ 0.07·Lip_int → 1.3, still > 0.15; DtN architecture stands |
| 2 F: Fix(S)→Fix(S) | CLOSED | continuum proof; gal residual equivariance 4.9e-16 on non-symmetric state |
| 2 NK on Fix(S) | CLOSED | A_S, complete subspace; uniqueness only in B∩Fix(S); phase row still needed |
| 2 orbit parity | CLOSED (IND) | OM0/PS0 odd, OM1/PS1 even to ≤3e-15 (all 6 files) |
| 2 slice cancellation | CLOSED for k=0/even k | needs x̄∈Fix(S), NK on Fix(S), parity-preserving pieces; FALSE for odd k |

## Referee 205/206/207 — doc 207
Reran `cfree.py 41` (θ = 0.01…0.3 row reproduces: 2.750e-2, 1.677e-2, 3.85e-3, 1.25e-3) and `fixs_check.py` (4.9e-16, parity ≤ 2.6e-15). Did not rerun n ≤ 241 (tail.py).

| item | verdict | notes |
|---|---|---|
| 1 split φ = φ0 + k1, free propagator explicit | ACCEPTED | eigenpairs λ_n = (1−n)/2 correct; odd class nonexpansive (n = 1 neutral). Model errors correctly pushed to k1. |
| 1 C_free = 0.0327 | ACCEPTED_WITH_NOTES — CLOSED (IND) only | Max principle valid: source supported in x ≥ R₀, which meets the closed disc only at z = R₀, so u_ind is harmonic in the open disc and \|u\| subharmonic ✓ (sup over h and z commute). Notes: (a) θ scan is 6 points on one side (symmetry OK); monotone decay from θ = 0 is plausible but not proved between grid points; (b) the tail is a float fit \|b_n\| ~ n^{-0.8} — with squared terms ~ n^{-1.6} the tail converges slowly and an exponent error of 0.1 moves C_free in the 3rd digit; arb requires a proved n^{-3/4}-type bound (T-b). (c) dipole carries 65%: needs h ∈ H (T-a). |
| 1 trace into interior operator (route ii) | ACCEPTED_WITH_NOTES | Legitimate as a linear change of the interior operator (h is the interior's own trace, B_tr is explicit), but then the interior inverse bound / Z1 must be recertified for L_int + B_tr, and the parabolic-model defect of e^{τL} vs exact Oseen lands in k1 (must be counted there). No conclusion of 207 depends on it (still > 0.15). |
| 1 E_int conclusions (3.05·Lip_int; rescale 56 vs 0.15; binding on every Neumann route; DtN stands) | ACCEPTED | Arithmetic checks: (0.0327+8.2e-4+7.9e-4)·89 = 3.05; 430·0.0343/0.265 ≈ 56. Honest verdict. Note 8.2e-4 is conditional on (R-b). |
| 2 Fix(S) convention ω_k(x,y) = (−1)^{k+1}ω_k(x,−y) | ACCEPTED | Direct check: (u₁,−u₂)∘reflection sends ω ↦ −ω(x,−y); the T/2 shift gives (−1)^k on mode k ⇒ (−1)^{k+1}. Matches gal S and the orbit data. |
| 2 (a),(b) equivariance, NK on Fix(S), uniqueness only in B∩Fix(S) | ACCEPTED | (c) orbit parity is storage-level (written through P_S), as stated. |
| 2 (d) scope of the slice cancellation | ACCEPTED_WITH_NOTES | Correct: ∫ω_k dy = 0 on slices only for k = 0 and even k; odd k have ω_k even with circulation flux C_k ≠ 0. **Consequence to state explicitly:** the 0.176 (200) and the 0.0327 (odd e_n) cover the group-A k = 0 unknown (and even-k if ever routed through this functional); they do **not** cover any odd-k — in particular the dominant k = 1 shedding mode — back-reaction. If any odd-k exterior piece enters E_int through a Biot–Savart functional, its constant (even class, growing n = 0 mode λ = +½, C_k flux rows) is uncomputed and E_int's coefficient is incomplete. 207 §1 must say it is the k = 0 part. |

**Final statuses:** 1 REDUCED; C_free 0.0327 CLOSED (IND); E_int binding on Neumann routes (k = 0 part), DtN decision stands. 2 CLOSED (structure/Galerkin), orbit parity CLOSED (IND); slice cancellation CLOSED for k = 0/even k only.
