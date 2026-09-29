# OVERNIGHT_REPORT: Route B (NK proof, periodic orbit, cylinder at Re=50)

Sources: NIGHT_LOG.md (all ~115 refereed entries), MORNING_RUNS.md, MIDDLE_REPORT.md, ASSEMBLY_REPORT.md. Nothing was run to write this report. It supersedes the 06:56 version, which is kept as overnight_report_prev_0656.bak.md.

Tags:
- **[P]**: proved, with rigorous constants (by hand or interval arithmetic).
- **[P/f]**: the proof is refereed, but the constant is a float evaluation.
- **[E]**: estimated or indicative.
- **[O]**: open.

**Bottom line.**
- **No NK certificate exists.** No refereed item closes the proof.
- **No valid NK centre exists.** The old FD orbit is a zero of the stale (pre-fix) operator. Its residual is 52.2 in the corrected operator. No spectral orbit was produced.
- **No run has been executed.** Four morning runs are APPROVED: mid_k0Fi_cert, mid_k0Fo_cert, mid_kge2_blocks and b50_k0. Together they close only narrow constants.

## 1. Verified achievements

**Diagnosis of the orbit and the system**
- The FD orbit's residual of 52.2 comes entirely from the Λ (DtN) fix of 03:18. It sits wholly in the k=0 outer ψ row. That row accounts for all but 5e-10 of ‖F‖₂².
- The orbit is an exact fp zero of the pre-fix operator: its residual there is 3e-12.
- The new Λ is correct on the modes tested, to within 1e-12 to 1e-10.
- The system is square: N = 28674, with the phase row and the ε fix. Bordering is nonsingular only if Re⟨φ,ω₁⟩ = 1.1005 ≠ 0; that condition is necessary, not sufficient.
- Items: orbit-resid-audit, sqsys-resid-diagnose, square-system, square-border, ccert-eps-fix.

**Spectral code**
- Interior residual, wall and outer rows, and dealiasing all pass MMS. Convergence is spectral, to 1e-11 or 1e-12.
- Spec.Lam at a = 0.975 is inaccurate. That was diagnosed as φ under-resolution, not a formula bug.
- The metric Fourier tail bounds are closed-form [P]. The M=48 bandwidth gap is dissolved logically, because x̄ is a finite trig polynomial.
- Items: spec-*, metric-tail-bound, orbit-phi-bandwidth-bound, ring-map-phi, theta3.

**Time tail (N5.3)**
- Lemma 1′ with wall term and imaginary joint Young gives Y₀* = G₀ + U₀√(S/((1−η)ν)) as an exact supremum [P], given its inputs.
- With the orbit inputs, Y₀ = 15.68 [E] and the k₀ shift is +9.2.
- C_ω* ≤ 7.93 and C_E ≤ 20.0 at Ω_lo = 0.3825 [P, iv].
- The block-Neumann route about the mean flow is dominated by Lemma 1 [P, negative].

**Exterior, k ≠ 0**
- Energy and imaginary-part identities for the exact Oseen DtN hold [P]. The glued-base-flow surface term is handled in rbj_SURF [P, conditional on the exact DtN].
- Debye remainder: 1.59e-5 for |k| ≤ 5 [P, Arb].
- HK∞ = 1, HE = 5.1164 and HKG ≤ 1.106 [P/f].
- DtN symbol order p = 3 [P].
- DtN Lipschitz with rs frozen: ℓ₁ ≤ 3.34 [P/f, discrete Nt=32].

**Kernel and weight lemmas**
- Oseen kernel constants: C_3 = 2√2 [P] and Ŵ|E e_j| ≤ 2.353 [P]; the true value is 1.79.
- B(R) closed form [P].
- The anisotropic arc lemma gives B1 ≤ 96.0 [P*, float quadrature].
- Watson envelopes, and ‖Ψ_D‖_X ≤ 92.5 per unit drag [P].
- Lemma A ≤ 4.01 and K(2,25) ≤ 0.9068 [P].
- E_g ≤ 3.21e3 and E_Q = 1.515 [P].
- Norm convention: Lip_int = 2 [P], and ψ₀ is confirmed to be the total stream function.

**Wake theory (model level)**
- The c_k formula and the Volterra/Doppler lemma [P].
- κ₄ ∈ [0.9677, 0.9746] [E-num, strong].
- Wake-decay remainder: Form A plus the annulus maximum principle [P, linear Oseen].
- Phase-row scaling invariance of Y₀, Z₀ and Z₂ [P].

**Structural closure forms [P]**
- The radii-polynomial condition is (1−Z₀)² > 2Z₂Y₀.
- The Schur θ is invariant under rescaling.
- The bordering bound is δ_B ≤ β*/(1−β*p).
- The near-orbit bordering theorem holds.

## 2. Rejected, failed and negative results

**Rejected**

| Item | Why |
|---|---|
| coupled-cert | No LU, defect or ‖DF⁻¹‖ bound; the comparison-matrix route blows up because cell Pe ≫ 1 [E]. |
| ccert k1/k2 run | Diagnostic only. |
| spec_orbit 60-min run | Hopf threshold risk, bad seed, and K=7 LU memory above 5 GB. |
| spec_residual C1a | Its input file is never produced, and its δ does not match. |
| C3 φ-tail | Its PASS rule overestimates by about 4e5, and Np does not match. |
| C2 spec_newton | Inconsistent δ between components, Np mismatch, a GMRES gate likely to fail, and unverified runtime. |
| mid_k0Fxs_cert | Unbounded runtime, and no rounding lemma. |
| asm_thm_1 | Withdrawn. |

**Negative results (proved or accepted)**
- **Far field about e₁ is dead.** Linearising about e₁ needs R ≈ 4e5. The far field must be linearised about e₁ plus the wake. The bwi lemma q_k ≤ C_om/(c_k X) is FALSE: the rate is x^{-1/2}.
- **k=0 exterior.**
  - It is not perturbative: q₁ ≈ 920.
  - Row rescaling cannot fix the 0↔±1 loop (Lemma P).
  - The whole-plane Oseen k0x pair has b₀ = ∞, with a √X loss, and a rank-1 Lyapunov–Schmidt step cannot repair it.
  - Lemma O0 is withdrawn.
  - The Stokes-paradox homogeneous step is false for |m| = 1, 2.
- **Wake-weight obstructions.**
  - L_quad = ∞ at σ = 1/4, so σ = 1/2 is needed.
  - W²|u₂| = O(1) is false off the wake unless the flux is projected out.
  - The ψ-row floor R^{-1/2} stands.
- **Wall term.** The Stokes-layer route (a) is dead.
- **Cylinder factor.** The proved value is 27.6 against ≤ 4.7 needed. The α route loses a factor e^{2aρ}.
- **Implemented rows ≠ proved rows.**
  - The DtN rows are strong Robin collocation, not weak conormal.
  - The wall rows use a Woods O(h²) scheme.
- **Low-k FD figures cannot enter a certificate.** The per-k FD gradient "resolvent" figures of 18–100 contradict the continuous symbol, which decays like 1/k.
- **Errors in accepted documents, corrected by the referee.**
  - ‖A‖ ≈ 150, not 75, so the residual target is about 5.6e-7.
  - K₀ = 40 is not coercive.
  - The (W1) complex op-norm needs a factor √2.
  - I₂ ~ 2π√(2R).
  - Lemma D exponent is 1.25, so C_D is about 5× worse.

## 3. The NK inequality

The target is (1 − Z₀)² > 2 Z₂ Y₀, with Z₂ = ‖A‖·Lip and Y₀ ≤ ‖A‖‖F(x̄)‖.

| Input | Value | Status |
|---|---|---|
| ‖F(x̄)‖_Y | 52.2 (old FD orbit, corrected operator); target ≲ 5.6e-7 to 1e-9 | **MISSING**: no valid x̄ |
| ‖A‖ ≈ ‖DF⁻¹‖ | ~150 (≥ (1−Z₀)/\|λ_amp\|, λ ∈ [−0.04, −0.02]) | [E] |
| Lip, k ≠ 0 | ≤ 1 (ASM §10.3); Lip_int = 2 | [P] |
| Lip, k = 0 quadratic | ∞ at σ = 1/4; finite at σ = 1/2 (costs 14.2× in the residual weight) | [P] negative; decision [O] |
| Lip_ell, boundary | ≤ 166 at R = 100 | [P*] |
| DtN Lipschitz | ℓ₁ ≤ 3.34, Lip ≤ 4.34 + L_ext + L_mix | [P/f], discrete |
| Z₀, time tail | C_f/(k₀Ω − Y₀); C_ω* ≤ 7.93, C_E ≤ 20.0 | [P]; Y₀ = 15.68 [E] |
| Z₀, Schur θ = ‖A⁻¹B‖‖D⁻¹‖‖C‖ | form proved; δ₀ = 0.56 to 2.1 at K₀ = 90/70 (ν = 0.02 inputs) | numbers [E]/MISSING |
| Z₀, coupled LU (N5.1) | no bound at any k₀ | **MISSING** |
| C_grad(±1), \|k\| ≥ 2 | M1 ≤ 343.04 (7 s iv smoke run); 404, 285 float; budget 467 | APPROVED runs pending |
| b₀ (k = 0 inverse) | 18.17 at Re_c [float]; 19.6/(1−q) at Re = 50; b₀(50) ≈ 20 | [E]; b50_k0 APPROVED |
| k = 0 exterior inverse (N5.7) | q₁ ≈ 920; b₀ = ∞ in the whole-plane pair | **OPEN, BLOCKING** |
| Cylinder factor | 27.6 proved; ≤ 4.7 needed | **GAP** |
| Exterior T_A, νT_B | 19.9, 0.68 | [P/f] (sup over x sampled) |
| Lemma A; τ_R | ≤ 4.01; ≤ 50 a₁g₁ | [P]; g₁ needs x̄ |
| Debye exterior | 1.59e-5 for \|k\| ≤ 5 | [P]; \|k\| > 5 [O] |
| Far-wake Oseen constants | C_U = 1.975, C_om = 4.411, c_k = 0.00585/0.0233/0.0521 | leading order [P]; remainders [O] |
| Ω̄ − r_Ω | ≥ 0.3825 required | needs a certified N3 |

**Verdict.**
- The inequality **cannot be evaluated**. Two inputs are missing, and one is known to be infinite in the current setting:
  - ‖F(x̄)‖ is missing (no valid x̄);
  - ‖A‖ via N5.1 and N5.7 is missing;
  - Lip at σ = 1/4 is infinite.
- Every budget verdict is [E]:
  - the α route fits;
  - the Dirichlet routes fail by 1.8× to about 30×;
  - the perturbative k = 0 route fails by about 3 decades.

## 4. Remaining items for Route B

**A. Centre x̄ (numerical; binding for every data constant)**
1. Re-converge the orbit in the corrected operator:
   - a linear ψ re-solve with ω held fixed, then a short Newton on F_sq;
   - or a Λ_t homotopy.
   - Risk: convergence is not certain. No APPROVED entry exists yet.
2. A spectral Re = 50 orbit with a consistent δ and Np across C1a/C2/C3.
   - Risks: Hopf proximity at Re₀ ≈ 47, and K=7 memory.

**B. k = 0 exterior (mathematical; blocking)**
3. A non-perturbative Oseen-about-(e₁ + wake) inverse carried inside A, or a sharp trace lemma with cylinder factor ≤ 4.7.
   - H-b, the finiteness of b₀ in the flat pair, is unproved.
   - The loop does not close at R = 100; it may need R ≈ 610, which changes the whole budget.
4. Adopt σ = 1/2 (or an equivalent) and redo the budget with its 14.2× cost.
5. Settle the W²|u₂| off-wake flux projection. The dipole claim is only [E].

**C. Operator consistency**
6. Bound the defect of the implemented rows against the proved rows, or switch to exact rows:
   - DtN: FD ∂_ξ;
   - wall: Woods scheme;
   - the model-vs-exact Oseen DtN gap: missing ω→ψ coupling, q₂ truncation, Laplace |m|.
7. Assembly edits:
   - the G_k circulation row;
   - the k = 0 ω-DtN row weight (Ŵ vs W²);
   - the row recount for I2 matching;
   - the D/mass row encoding Σα_n/κ_n = 0;
   - the ETACOUP k←k∓1 and |m| ≥ 3 terms;
   - making τ_R additive;
   - the (L-αw) α-tail leaf.

**D. Inverse bounds on the finite block**
8. N5.1, a verified coupled LU/inverse on k ≤ k₀ ≈ 60–70, about 130 harmonics. This is the heaviest item and is unproven feasible.
9. The Schur θ numbers, including the G1 mixed tail norm.
   - Risk: b can reach about 1e6 √N unless the tail norm is weighted.

**E. Rigour upgrades (small)**
10. Run the APPROVED entries mid_k0Fi_cert, mid_k0Fo_cert, mid_kge2_blocks and b50_k0. Then certify N3 with Ω̄ − r_Ω ≥ 0.3825.
11. Interval versions of the float constants:
    - T_A and T_B sup over x (needs the rounding lemma of G4);
    - H(R,0) and B1;
    - κ₄ and the Hermite tail;
    - Bessel envelope citations;
    - wake remainder constants.
12. Lemma D (H² up to r = R under the DtN), the Lemma 3 commutators, the Debye block for |k| > 5, gradient rows for |m| > 25, and the explicit asymptotic remainders for C_U and C_om.
13. Refereeing still needed:
    - ASM_T2REG Lemma 3.2;
    - the Floquet–Fourier multiplicity equivalence in the exterior Fredholm setting;
    - the VERIFY-NUMBER citations.

**Honest overall risk.**
- Items B3 and D8 are open research problems, not bookkeeping. Both could fail.
- Even with B and D solved, the residual target of about 1e-9 needs a spectral x̄ that does not exist yet.
