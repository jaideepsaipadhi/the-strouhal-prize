# mid_cylcorr25 — Theorem C and Lemma H at the adopted R = 25; α-route entries for the ASM k=0 block
Pure math. The only evaluation was a ~1 s mpmath evaluation of the ASM_K0F closed forms at R = 25 (same formula, same code path as the accepted R = 50/200 values). No MORNING_RUNS entry.
Fixes referee caveats 1 and 2 of "mid-k0-cylcorr — ACCEPTED_WITH_CAVEATS" (MIDDLE_LOG). Everything else is from mid_cylcorr_LEMMA.md, unchanged.

## 0. Notation (this replaces the clashing §4 notation of mid_cylcorr_LEMMA)
- ω₀ keeps its project meaning: the k = 0 time harmonic.
- ω_P := −∇Φ*g + DΦ*m is the whole-plane Oseen potential of the exterior data (called "ω₀" in mid_cylcorr_LEMMA §0/§4; renamed).
- ω_c := ω₀ − ω_P on Ω_R = {r > R}. It is homogeneous: Lω_c = 0, ω_c → 0, and its trace is τ = h − ω_P|_{r=R}.
- d_int := sup_{r≤R} W³|ω₀| is the ASM interior seminorm d (mid_extdebyenorm I4). D is the mass scalar and |D| its size. These three are distinct, so there is no clash.
- h := ω₀|_{r=R} is the interior trace. e(·) := sup_{r≥R} W|·|.

## 1. Constants at R = 25 [inputs PROVED; values floating-point, not interval]
| constant | R = 25 value | source |
|---|---|---|
| C_Φ | 18.195 | ASM_N57 §1 (R-independent) |
| C_F | 43.018 | ASM_K0F §2 (R-independent) |
| C_N(25) | 25.249 (T = b/6 + b/(6R) = 0.54167) | ASM_K0F §3 formula at R = 25 |
| C_tot(25) = C_F + C_N | 68.267 | |
| **C_Φ C_tot(25)** | **1242.15** | answers caveat 1: it is not 1234.4 (that is R = 200). R = 50 gives 1237.8, which is reproduced as a check |
| E_m (ρ₀ = 1) | 8.06 | ASM_THM_EBLOCK E2. R-independent, valid on r ≥ R because ρ₀ ≤ 1 < 25 |
| C_B(25) | 18.10 | mid_cylcorr_LEMMA Lemma B |
| C_H(25) = √26/(1 − 1/(8aR)) | 5.1011 | mid_cylcorr_LEMMA Lemma H |

## 2. Theorem C at R = 25 (Dirichlet route, proven fallback) [PROVED given the accepted inputs]
  e(ω₀) ≤ 19.10·[1242.15·G + 8.06·|D|] + 18.10·sup_θ W(25,θ)|h(θ)|
       ≤ 2.3725e4·G + 153.95·|D| + 0.6962·d_int.
The last step uses W(R,θ)² = (1+R)(1+d) ≥ 1+R, so W|h| = W³|h|/W² ≤ d_int/(1+R) = d_int/26.
Proof: the triangle inequality gives e(ω₀) ≤ e(ω_P) + e(ω_c). Lemma B gives e(ω_c) ≤ C_B sup W|τ| ≤ C_B(sup W|h| + e(ω_P)), because e(ω_P) already covers r = R. Then use e(ω_P) ≤ C_ΦC_tot G + E_m|D|. ∎
The multiplicative loss (1+C_B) = 19.10 applies to both the G column and the D column.

## 3. Lemma H at R = 25 and Theorem Cα (α route, RECOMMENDED) [PROVED]
Convention (this fixes what α is): α = (α_m)_{m∈ℤ} are the mid_extdebyenorm I1 coordinates at k = 0 of the homogeneous remainder ω_c. That is, ω_c = e^{ax₁}Σ a_m K_m(ar)e^{imθ}, with α_m = e^{aR}K_m(aR)a_m. α is not the coefficient vector of the whole field ω₀. Modes |m| ≤ 24 are unknowns and |m| > 24 are in the tail block. Lemma H is uniform in m, so it covers both, with ‖α‖ = Σ_all |α_m|.
- Lemma H (R = 25): e(ω_c) ≤ 5.1011·‖α‖_ℓ¹.
- **Theorem Cα:** e(ω₀) ≤ 1242.15·G + 8.06·|D| + 5.1011·‖α‖_ℓ¹.
  Proof: the triangle inequality with ω₀ = ω_P + ω_c on Ω_R. There is no maximum principle and no h term: the trace condition τ = h − ω_P|_R is enforced by the I2 matching rows, not by this bound. ∎
- Gain over §2: the G and D columns improve by the factor 19.10 (from 2.3725e4 to 1242.15). The d_int column 0.696 is replaced by 5.10 on the α column.

## 4. Entries for the ASM k = 0 A-block [PROVED as algebra given §3]
Setting. X carries the unknowns (…, α, …), and the exterior k = 0 vorticity is not an independent unknown: ω₀|_{Ω_R} = ω_P[g, D] + ω_c[α]. Let w_e and w_α be the X-norm weights of the e-seminorm and of ‖α‖_ℓ¹ (k = 0 has ρ^{|k|} = 1). Write A as rows over the X components, with A_α the α-rows of A, a finite numerical block plus the tail.

**(E-row of A, k = 0).** For ξ ∈ Y:
  e((Aξ)_{ω₀}) ≤ 1242.15·G((Aξ)) + 8.06·|D((Aξ))| + 5.1011·‖A_α ξ‖_ℓ¹.
So the ‖A‖ row sum for the e-output is
  w_e·[1242.15·ĝ + 8.06·D̂ + 5.1011·Σ_j ‖(A_α)_{·j}‖_ℓ¹·w_j⁻¹],
where ĝ and D̂ are the existing G and D row entries of the k = 0 exterior solve (ASM_K0F, EBLOCK), and w_j are the Y column weights. The Dirichlet-route term (1+C_B)(…) + C_B d_int/(1+R) is DELETED from this row. The α coupling enters only as an additive C_H times the α-row of A.

**(α-column, used in Z₀/Z₁/Z₂ and in ‖x‖_X).** Any perturbation δα moves the e-seminorm by at most C_H‖δα‖. So in every column bound (DF − A†, Lipschitz of DF, NK radius), the α-column carries the extra entry
  w_e·C_H/w_α = 5.1011·w_e/w_α
into the e-row. Choosing w_α ≥ 5.1011·w_e makes this entry ≤ 1. It then costs nothing in Z₂, and the I2 matching rows absorb the scale of α.

**(Unchanged.)** The trace/matching rows I2 (physical angle at r = R, Y border norm A(S¹)) and the tail block. The k ≠ 0 α-columns are NOT covered (§5).

## 5. Status
- VERIFIED here (hand, plus a 1 s evaluation of the accepted closed forms): C_ΦC_tot(25) = 1242.15, (1+C_B)C_ΦC_tot = 2.3725e4, (1+C_B)E_m = 153.95, C_B/(1+R) = 0.6962, C_H = 5.1011. The R = 50/200 values 1237.8/1234.4 are reproduced as a check.
- PROVED: Theorem C at R = 25 (§2), Theorem Cα (§3), and the A-block row/column entries (§4, algebra).
- Floating-point only, not interval arithmetic; the margins are large. C_N(25) comes from a 1-D mpmath quadrature (same method as the accepted ASM_K0F values).
- OPEN (inherited): the Ŵ-cap redo of Q and C_tot; the gradient rows W²|∇ω| and W|∇ψ| (Lemma H does not cover them); a k ≠ 0 Lemma H, which needs a lower bound on |K_m(ζ)| for complex ζ; the numerical norm of the α-row of A (forward team); the citation for existence/regularity of ω_c (Finn/Galdi).
