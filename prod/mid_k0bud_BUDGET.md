# MID_K0BUD — X_0 contraction and NK budget with the new gradient rows (mid-k0-budget, round 1, awaiting referee)
Pure mathematics. The only computation was a one-line float evaluation of products of constants that were already accepted. No MORNING_RUNS entry.
Inputs (all accepted with caveats): mid_k0grad (C_psi = 396.8 at R=200, 402.7 at R=50; W^2|grad om| <= 650F + 6708G), mid_k0F (F <= 2 max(ā1, b̄1)||h||), ASM_K0F (e-row coupling 24.57 a1 at R=200), ASM_K0CYL §5 (the 0 <-> ±1 structure) and mid_cylcorr (C_B = 26.59 at R=200).

## 1. Coupling table k=±1 -> k=0, per unit ||h||_X, R=200, whole plane
| X_0 row | data norm used | coupling | (1+R)^-1 gain? | at a1 = 0.9 [INDICATIVE] |
|---|---|---|---|---|
| e = sup W|om0| | G = sup W^2|g| | 24.57 a1 | yes | 22 |
| a0 = sup W|grad psi0| | V = sup (1+r)W^2|g| <= 2a1||h|| | 793.6 a1 | **no** | 714 |
| b0 = sup W^2|grad om0| | F, G | 1300 max(ā1,b̄1) + 66.7 a1 | F-part: **no** | ~1.2e3 |
There is no cylinder factor in this table. If the gradient rows need a Lemma-B-type trace factor, they gain a further factor (1 + C_B) ≈ 27.6 (OPEN).
C_psi(R) is essentially flat in R (396.8 at R=200, 402.7 at R=50), and a1(R) = sup_{r>=R} W|v̄1| is nonincreasing but has no proved decay. **So changing R does not shrink the new rows.** This is a structural finding, not a numerical accident.

## 2. Lemma P (row reweighting cannot help) [PROVED, elementary]
Let the 0 <-> ±1 couplings be bounded row by row by nonnegative matrices M_{0n} (k≠0 components -> X_0 rows) and M_{n0}. Perturbative (Neumann/Schur) closure of the 0/±1 block needs the loop-gain matrix Γ = M_{0n} M_{n0} to have norm < 1 in some weighted max norm. Rescaling the X_0 rows by a positive diagonal D changes Γ to DΓD^-1. By Perron–Frobenius, inf_D ||DΓD^-1||_∞ = ρ(Γ), and ρ(Γ) >= max_i Γ_ii. The a0 diagonal entry is
  Γ_aa >= 793.6 a1 · c_{n0}^{(a)},  where c_{n0}^{(a)} = ||L_{±1}^-1 (v0 ω̄1)||_{X_1} / a0 >= e_n · (weighted size of ω̄1).
This is R-independent in the sense of §1. Taking e_n >= 176 (L^2 bound) or M1 ≈ 330 (sup bound), Γ_aa ≈ 2e5 · ō1 with ō1 = sup W|ω̄1| [INDICATIVE]. Closure would need ō1 ≲ 5e-6, which is not plausible for the k=1 wake. The e-row loop was already > 1 (ASM_K0CYL §5).
**Verdict 1: the perturbative X_0 contraction (couplings in Z_0) does NOT close at R=200, and no choice of X_0 row weights or of R changes that.** The k ∈ {0, ±1} exterior coupling must be resolved inside A ("DE into A", ASM_K0N/K0CYL). This confirms that earlier recommendation and makes it compulsory.

## 3. With the coupling inside A: the V-fed a0 row cannot close [PROVED, construction]
Once the coupling is inside A, the new rows appear only through ||A|| and the Lipschitz constant. This has two consequences.
- (i) For A to be bounded into the a0 and b0 rows, Y_0 must measure the k=0 residual in V and F as well as G.
- (ii) The Lipschitz constant must then control the k=0 x k=0 quadratic term g = om0 grad^perp psi0 in V. **It does not.**

Construction. Take disjoint dipole bumps centred at (0, L_j), L_j = 4^j, with radius ρ_j = L_j^{1/2} and amplitude A_j = L_j^{-3/2} (zero mean, so psi_j is localised). The bump sits lateral to the wake, where W ~ L. Each bump satisfies
- W|om| ~ L·A = L^{-1/2} <= 1,
- W^2|grad om| ~ L^2 A/ρ = 1,
- W|grad psi| ~ L·Aρ = 1,
- and the tails of the other bumps are summable.
So e, a0, b0 < ∞. But V(om grad psi) ~ (1+r)W^2·A·Aρ ~ L^3 · L^{-3} · L^{1/2} = L^{1/2} -> ∞. The balance ρ = L^{1/2} is optimal: with (1+r)^s in place of (1+r), the family gives L^{s-1/2}.
A genuine drag-type wake perturbation has om ~ r^-1 and v ~ r^-1/2 in the wake, which also gives V ~ r^{1/2} [ESTIMATE, Oseen asymptotics].
**Verdict 2: the pair (X_0 with the a0 row, Y_0 with the V norm) does not close at any R.** The V data norm of mid_k0grad is correct for the linear 0 <- ±1 coupling but too strong for the nonlinearity.

## 4. Required weight/norm change [PROPOSED; one constant MISSING]
Feed the psi-row from the **velocity-flux (Lamb) form**. We have om v^perp = div(v⊗v) − grad(|v|^2/2), and the gradient is removed by the curl. So the k=0 forcing that enters the psi output can be written f = curl div T, with the data norm T := sup W^2|T|.
- Quadratic 0x0: W^2|v0⊗v0| <= a0^2. This is finite, and the V obstruction is gone.
- Coupling 0 <- ±1: W^2|v̄1⊗h + h⊗v̄1| <= 2 a1 a(h). This is finite, with no gain, which is fine once the coupling sits in A.
- Kernel: the output kernel is grad(Oseen velocity tensor). Its potential part is ~|z|^-2. In the lateral test used in GRADOUT this gives W(x)·L^-2·∫_{|y|<L}W^-2 ~ L^{-1/2}, so the net-force log/sqrt-L obstruction disappears [ESTIMATE; this is the classical Farwig anisotropic pairing u ∈ W^-1, T ∈ W^-2, CITED-to-verify].
- **MISSING: an explicit C_T with sup W|grad psi| <= C_T · sup W^2|T| (whole plane, rho >= R).** This is a new whole-plane lemma of the same type as mid_k0grad §3, with the Hessian bound C2 = 81.6 already available for the far part. By analogy C_T ~ 1e2–1e3 [ESTIMATE].
- The e and b0 rows stay on G and F. Their quadratic terms are fine: G(om0 v0) <= e a0 and F = W^3|v0·grad om0| <= a0 b0.
- The Y_0 residual norm becomes max(G, F, T) of the k=0 residual. x̄ must contain u_E so that T(F_0(x̄)) is small (ASM_K0 warning).

## 5. NK budget with the rows inside A [ESTIMATE]
The k=0 block of ||A|| is at least the largest row constant: 6708 (the G coefficient of the b0 row) and C_T (MISSING).
- With no cylinder factor: B_0 ~ 7e3. The cap 1/(2B^2) is about 1e-8, which is comparable to ASM_K0PLAN's B = 4e3–1.5e4. **So the budget can still close at the 1e-10 residual target, with 1–2 decades of margin.**
- If the gradient rows carry a (1 + C_B) ≈ 27.6 cylinder factor: B_0 ~ 1.9e5, and the cap is ~1.5e-11. **That is below the 1e-10 target, so the budget FAILS by about 1 decade** unless the target is tightened to about 1e-11, or the cylinder factor for gradient outputs is shown to be O(1).

## Status
- PROVED: the §1 table (from accepted constants); Lemma P (no reweighting and no R fixes the Z_0 route); the §3 construction (V-Lipschitz is infinite on X_0).
- PROPOSED: the T-form (Lamb) data norm for the psi row.
- MISSING: C_T; a1, ā1, b̄1, ō1 (forward team); the cylinder factor for the gradient outputs.
- ESTIMATE: every numerical budget number above.
