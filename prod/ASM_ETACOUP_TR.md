# ASM_ETACOUP_TR — exterior transfer and k-uniformity of η_coup (asm_etacoup_tr_, round 1, awaiting referee)

Pure math. The only computation is a <1 s evaluation of the closed-form majorants below (asm_etacoup_tr_maj.py,
floating point, NOT interval). No MORNING_RUNS entry: no small run closes a gap here (see §4).
Notation as in ASM_ETACOUP §1–2: κ=κ_k=(2ν)⁻¹√(1+4iνkΩ), a=Re κ, c=a−1/2ν, d=|1/2ν−κ|, β=1/2ν−3/2=11,
ρ_R(r)=(1+r/(1+R))^{3/2}, P_k=sup_{r≥0}e^{−cr}ρ_R(r): P_k=1 if c(1+R)≥3/2, else e^{−cr*}(1+r*/(1+R))^{3/2} with
r*=3/(2c)−(1+R). At R=200, only k=1 has c(1+R)<3/2 (1.17), and there P₁≈1.00.

## 1. Elementary kernel inequalities (PROVED)
With u=cosh t−1, dt=du/√(u(u+2)) ≤ du/√(2u) and ≤ du/u:
 (K1) e^xK₀(x) ≤ √(π/(2x));  (K2) e^x(K₁−K₀)(x) ≤ min(1/x, √(π/8)x^{−3/2});  (K3) e^xK₁(x) ≤ 1/x + e^xK₀(x).
 (K4) (1+s)^{3/2}e^{−s/2ν} ≤ e^{−βs} (log(1+s)≤s); ∫₀^{2π}σe^{−rβσ}dθ ≤ 2π/(eβr); ∫₀^{2π}|sinθ|e^{−rβσ}dθ ≤ 2/(βr).
 (K5) (1+t)^{3/2} ≤ √2(1+t^{3/2}), so ∫₀^∞e^{−cr}r^αρ_R dr ≤ J_α := √2[Γ(α+1)c^{−α−1}+Γ(α+5/2)c^{−α−5/2}(1+R)^{−3/2}].
 (K6) arg κ ∈ (0,π/4): |κ| ≤ √2 a;  d ≤ |κ|+1/2ν;  c_k, a_k strictly increasing in k (Re√(1+it)=√((√(1+t²)+1)/2));
      a/c = (1−1/(2νa))⁻¹ decreasing in k.

## 2. Theorem A (uniformity in k ≥ 1, PROVED)
(a) Exact monotonicity. M0_k and S_k (ASM_ETACOUP §2 definitions) are NONINCREASING in k: their integrands are
  e^{−c_k r}·[e^{a_k r}K₀(a_k r)]·(k-free) = K₀(a_k r)e^{r/2ν}·(k-free), and K₀ is decreasing, a_k increasing.
  Hence sup_{k≥1}M0_k = M0_1 and sup_k S_k = S_1 (table values 490 / 250 at R=200, floating).
(b) Majorants. From (K1)–(K5):
  M0_k ≤ ν⁻¹√(π/2a) J_{1/2},
  M1_k ≤ ν⁻¹[ d√(π/2a) J_{1/2} + |κ|√(π/2a) J_{−1/2}(1/e+1/π)/β + (|κ|/a) J₀ ],
  S_k  ≤ 2√R·P_k·ν⁻¹√(π/2a).
  By (K6) each term is a product of nonincreasing factors ((a/c)^γ, c^{−γ}, a^{−γ}, |κ|/a ≤ √2), so every majorant is
  NONINCREASING in k. In particular for all k ≥ k₀: M1_k ≤ M̄1_{k₀}.
(c) Asymptotics (k→∞, a~c~√(kΩ/2ν), |κ|~√2a): M0_k = O(k⁻¹), S_k = O(k^{−1/4}√R),
  M1_k → 2π(1/e+1/π)/(νβ) ≈ 6.3 (the angular σ/|sinθ| terms; the others are O(k^{−1/2})). So M1 is bounded, not decaying,
  under these bounds — enough for uniformity.
Values (majorants, floating, R=200 / R=100):
| k | M0 ≤ | M1 ≤ | S ≤ |
|---|---|---|---|
| 9 | 38.2 / 38.3 | 240 / 241 | 246 / 174 |
| 16 | 8.2 | 96.6 | 240 / 169 |
| 64 | 0.44 | 23.9 | 199 / 141 |
| 10⁶ | 8e-6 | 7.0 | 19 / 13 |
The majorants are crude at small k (k=1: M0 ≤ 6.9e4 vs quadrature 490), because they drop the wake narrowing; so:
 sup_{k≥1} (M0,M1,S)_k ≤ max( ASM_ETACOUP table k≤8 [floating quadrature, still needs k=5,6,7 rows — trivial by
 (a) for M0,S; M1 at k=5..7 from asm_etacoup_consts2.py prints k=6 only], majorant at k=9 ).
 Honest gap: M1 is not proved monotone, so k=5,7 are covered only by the majorant at k=5 (≤ ~700) unless quadrature is
 added. This does not matter for the verdict: the dominant term M0·G₀ is maximal at k=1 by (a).
Consequence: η_coup,k ≤ η_coup,1-type bound for all k in the stretching term; uniformity CLOSED at proof level
(numbers floating).

## 3. Theorem B (transfer to the exterior operator with r=R boundary, PROVED as a reduction)
Setting. On E={r>R} the row-k exterior field solves (λ_k−νΔ+∂₁)w = f := 1_E ΣT_m h in E, and w's traces on Γ={r=R}
are those of the interior/DtN solve. Split w = w' + h, w' = K_k*f (whole plane, ASM_ETACOUP §2), so h is a homogeneous
solution in E, bounded, with the Dirichlet/Neumann traces h_Γ = w_Γ − w'_Γ, ν∂_n h = T_R-consistent flux.
(B1) Green representation (k ≥ 1; K_k decays like e^{−c_k|z|}, so no contribution at infinity):
  h(x) = ∫_Γ K_k(x−y)[ν∂_n h + n₁h](y) dS_y − ∫_Γ ν∂_{n_y}K_k(x−y) h(y) dS_y,  x ∈ E (n outward from E).
(B2) Double layer, weighted. Using ∇K from ASM_ETACOUP (ii), (K3) and |κ|/a ≤ √2, the singular part is bounded by
  √2·|ẑ·n_y|/(2π|z|), and for the circle ∫_Γ|(x−y)·n_y|/(2π|x−y|²)dS ≤ 1 (identity x·n_y−R = (|x|²−R²−|x−y|²)/2R and
  the exterior Poisson kernel has mass 1). The weight transfer (iii) and (K4) give W³(x)/W³(y)·e^{z₁/2ν−ar}·… ≤ P_k.
  Hence sup_E W³|DL h| ≤ D_k sup_Γ W³|h|,  D_k := √2 P_k + (ν|κ| + 3/2) S_k.
(B3) Single layer: sup_E W³|SL g| ≤ S_k sup_Γ W³|g| (same estimate as the surface term in ASM_ETACOUP (iv)).
(B4) Result:  η^ext_coup,k ≤ η^wp_coup,k + D_k·τ_D,k + S_k·τ_N,k (+ S_k·τ_D,k/ν for the n₁ term, already inside D_k),
  where τ_D = ‖h ↦ sup_Γ W³|w_Γ − w'_Γ|‖ and τ_N = ‖sup_Γ W³|ν∂_n h|‖ are operator norms from X, i.e. INTERIOR-BLOCK
  quantities (the interior/DtN solve's response to the exterior source through Γ).
  D_k, S_k are nonincreasing-majorised in k by §2 (ν|κ| grows like √k but S_k ≲ k^{−1/4}·…; D_k majorant at k=9,R=200 ≈
  √2 + 1.2·246 ≈ 3e2; at k=1 ≈ 1.4 + 1.0·250 ≈ 2.5e2).
Rigour status: (B1)–(B3) PROVED (standard Green identity for the adjoint pair λ−νΔ±∂₁; signs irrelevant after |·|).
τ_D, τ_N are NOT bounded here: τ_N is the pointwise Neumann trace, which is not controlled by the X sup norms (BMO,
ASM_NEARW); it must be replaced by the Fourier flux rows of ASM_NEARW, and then the single layer needs a WEIGHTED Fourier
norm (Σ_m|(W³g)^_m|), because an unweighted ℓ¹ norm loses (1+2R)^{3/2} upstream. That is the exact remaining interface.

## 4. Verdict and what remains
- Uniformity in k: CLOSED (Theorem A), modulo floating evaluation and the k=5,7 M1 rows (majorant suffices qualitatively).
- Transfer: REDUCED (Theorem B) to two interior trace constants τ_D, τ_N; the transfer adds D_k τ_D + S_k τ_N with
  D_k, S_k ~ 2.5e2 at R=200. Since η^wp_coup,1 is already ~10²–10³ (ASM_ETACOUP §4), the transfer does not change the
  verdict: the sup-weight Neumann step cannot close; the wake coupling must go into the exterior operator.
- S_k ~ √R·(…) is itself crude (surface term bounded by a sup over all u≤R); a sharper local surface estimate would give
  O(1). Not needed for the verdict.
- No MORNING_RUNS entry: interval re-evaluation would not close any gap (the verdict is a failure of the bound, not a margin).
Files: ASM_ETACOUP_TR.md, asm_etacoup_tr_maj.py.
