# 143 — Tail choice (T⊥ / T* / T_B) and the per-mode tail Poincaré certificate (round v27, item A)

2026-09-29. Inputs read: ROUND_V27_CONTEXT, 97, 118, 109, 89, 61, 71, REFEREE "97/89", "108–112", "113–122", ledger v24–v26. **02 and every other proof file are not edited.** Owned: this file, `scripts/tc_*.py`.

Labels: PROVED, RIG (arb-certified number), IND (float), OPEN.

| script | log | content | label |
|---|---|---|---|
| `tc_rho_perp.py` | `tc_rho_perp.log` (1 row; the 590 s cap killed the rest) | 91's proxy composites on T⊥ next to T_B and T\* (doc80 J) | IND |
| `tc_rho_mixed.py` | `tc_rho_mixed.log` | ρ̂ for the mixed representation (trial T⊥, test T\*) | IND |
| `tc_submesh.py` | stdout below, `tc_submesh_0.05.json` | **arb**: the local piece S_W of Lemma 143-L on an L80f sub-mesh | **RIG** |
| `tc_cert.py` | `tc_cert_Lt40_probe.log`, `tc_cert_Lt40_sample.log` | per-mode S_V (Ritz on V ⊖ J), S2/S0/Q_m on L80f; float prototype of the certificate | IND |

## 0. Verdict

1. **Decision: the proof's tail is T⊥, the a-orthogonal complement of J, on L80f.**
   - T\* is kept only as a *test-side representation* inside the ρ̂ estimate. Lemma 143-I shows this is legitimate: the Schur complement is the same operator for every choice of trial and test complement.
   - T_B remains the certified fallback (89): doc80, n = 1.82e6.
2. **Lemma 143-I (PROVED).** Σ = L_tt − L_tc L_cc⁻¹ L_ct, written in quotient coordinates, does not depend on the trial complement or the test complement. A "tail choice" therefore only chooses:
   - the norm on X/J;
   - the dual norm on the data;
   - how Σ is split into pieces for estimation.

   λ^S and κ^S are artefacts of the split, not properties of Σ.
3. **Lemma 143-S (PROVED).** In the canonical quotient norms (solution ‖A t⊥‖, data = dual over T⊥), the Stokes Schur complement satisfies ‖(Σ^S)⁻¹‖ ≤ 1/ν. There is **no angle** and **no representation choice**. This is 118 route B's coercivity with the 1/sin removed.
4. **Lemma 143-L (PROVED): certificate structure for T⊥.** Take V⁺ = C² piecewise (P_q + triharmonic kernel T_m) on any sub-mesh 𝒮 of the layout, with V⁺ ⊇ J. Then

   sup_{T⊥_m} B/a ≤ S_V(m) + S_W,

   where:
   - S_V is the sup over the *finite* space V⁺ ⊖ J;
   - S_W = max_s w_s/Λ_s², with Λ_s 61's **already certified** all-bubble constant on the sub-element s.

   No gap parameter and no Lehmann–Goerisch step are needed. The global constrained problem becomes one finite PD test per mode plus certified element-local numbers.
5. **S_W is certified (RIG, `tc_submesh.py`).** On the 1489-sub-element mesh of L80f:
   - S2_W ≤ 0.04990 and S0_W ≤ 0.00249 (target weights);
   - Q_W ≤ 0.00938.
6. **Q on T⊥/L80f.**
   - m > 603: T⊥ is everything, and 71-T1 gives **Q = 0.187702658 (RIG, identical to 89)**.
   - m ≤ 603: Q_m ≤ Q_V + Q_W. The worst sampled mode is m = 495: Q_V = 0.1769 (IND), so **Q_m ≤ 0.1863 < 0.18770** (IND in Q_V, RIG in Q_W).
   - S2 ≤ 0.9387 + 0.0499 = 0.989 ≤ 1 at m = 495. Every sampled mode passes.
   - **Minimal missing input:** the verified PD test for S_V(m) on V⁺, for all m ≤ 603. This is a pod job; §4 gives the spec and §5 the command.
7. **ρ̂ (IND).**
   - On the doc80 proxy, T⊥ composites = T_B composites to 4 digits (λ^S 1.871, ρ₁ 0.0774). So the ikΩb₁ cross is physical, not an obliqueness artefact.
   - Mixed split (trial T⊥ for the field, test T\* rows): λ^S = κ^S = 0 and ρ̂ = **1.026** (doc80 far p; X\* = 83.8), or **0.841** with far p ×2 (X\* = 102.5 = g_T × 1.19).
   - Full-T\* bookkeeping gives 0.861, but it needs Level-2 on the k-dependent T\*_k and 118's q\*.
   - The mixed route needs only the **T⊥** certificate plus the far-p lever. The proxy's far p are doc80's (64…18), which is larger than L80f's (20…25). **The composites must be rerun on L80f + far p (OPEN).**

## 1. The decision against all consumers

| consumer | T_B (doc80, global M) | **T⊥ (L80f)** | T\* (doc80 proxy) |
|---|---|---|---|
| sin²_a(J, T) | 0.738 (1e-8 on ring M) | **1 (PROVED)** | 0.20–0.30, k-dependent |
| core n per harmonic | 1.82e6 | **3.64e5** (4.86e5 with doc80 far p, 5.54e5 with L80f far p × 2) | as the underlying layout |
| Poincaré / Level-2 certificate | 61 P1 + 71 T1: RIG (89) | Lemma 143-L: S_W RIG, S_V per-mode PD OPEN (pod) | per (m, k), ≈ 604 × 290 complex PD tests. Possible only via the atom trick of §3.4 (T\*_k = Ĵ_k^{⊥a}), and 71-T1 does not transfer |
| Q | 0.18770 (0.16 % margin) | 0.18770 (m > 603, RIG); m ≤ 603 ≤ 0.1863 (IND) | not computed |
| σ_ct / λ^S (doc80 proxy, k = 240) | 0.747 / 1.871 | 0.746 / 1.871 as *trial*; **0 as test rows** (Lemma 143-I) | 0.054 / 0 |
| ρ̂ at g_T = 86 | > 1.026 | 1.026 (mixed, doc80 far p) / 0.841 (far p × 2) | 0.861, conditional on q\* ≤ 0.15 (118) |
| g_T Stokes part | carries sin²/γ_Σ | **1/ν, angle-free (143-S)** | 1/ν in T\* norms (118-B) |
| Z₂ / ‖C‖ | — | no 1/sin | ‖C‖ × 1/sin ≈ × 2.2 (109 §2) |
| Y_T = ‖(I−Q)F(x̄)‖ | measured | projector is a per-mode banded solve; J is × 5 smaller, so it must be **measured on L80f** (97 R8, OPEN) | k-dependent projector |

**Why not T\* as the space.**
- T\*_k depends on k, so every spatial constant multiplies by the number of bands.
- It is oblique (sin² ≈ 0.2), so the angle goes into ‖C‖.
- Its only advantage, λ^S = κ^S = 0, is available to T⊥ as well, by testing the tail rows with T\* representatives (143-I). The residual difference is ρ₁/ρ₀: the core response to the *forward* cross is 0.077 on T⊥ vs 0.019 on T\*. The far-p lever buys that back (0.034).

**Why not T_B.** It is certified, but it costs × 5 in n (global M = 603 and the μ-rule), and ρ̂ ≥ 1.026 even with λ^S deleted.

## 2. Schur invariance and the angle-free Stokes inverse

**Lemma 143-I.** Let X = J ⊕ T_tr (trial) and let the test side split as J ⊕ T_te. Write Σ(T_tr, T_te) = L_tt − L_tc L_cc⁻¹ L_ct in the coordinates of a fixed parametrisation t ↦ [t] of X/J. Then Σ does not depend on (T_tr, T_te).

*Proof.*
- Trial change t′ = t + Jc(t): (L_ct, L_tt) → (L_ct + L_cc c, L_tt + L_tc c). Then Σ′ = L_tt + L_tc c − L_tc L_cc⁻¹(L_ct + L_cc c) = Σ.
- Test change t̃′ = t̃ + Jd: (L_tc, L_tt) → (L_tc + dᵀL_cc, L_tt + dᵀL_ct). Then Σ′ = Σ, by the same computation. ∎

Equivalently: Σ[t] is the functional ℓ(t̃) = ⟨L x_L, A t̃⟩, where x_L ∈ [t] is the unique element with ⟨L x_L, Ay⟩ = 0 for all y ∈ J. ℓ vanishes on J, so it is a functional on the quotient.

**Lemma 143-S.** Let Σ^S be the Stokes (L^S = ikΩ + νA) Schur complement. Put ‖[t]‖ := ‖A t⊥‖ = dist_a(t, J) and ‖ℓ‖_* := sup_{[t̃]} |ℓ(t̃)|/‖A t̃⊥‖. Then ‖[t]‖ ≤ ‖Σ^S[t]‖_*/ν.

*Proof.* Let x = x_S ∈ [t] be the Stokes-harmonic representative.
- Test with t̃ = x: Re ℓ(x) = Re⟨(ikΩ + νA)x, Ax⟩ = ν‖Ax‖², because ⟨x, Ax⟩ is real.
- |ℓ(x)| = |ℓ(x⊥)| ≤ ‖ℓ‖_*‖Ax⊥‖ ≤ ‖ℓ‖_*‖Ax‖.
- So ν‖Ax⊥‖ ≤ ν‖Ax‖ ≤ ‖ℓ‖_*. ∎

No complement enters. 118's "angle-free Stokes Schur on T\*" is the special case in T\* norms.

**Where the angle and the cross terms go.** Σ − Σ^S tested with a T\* representative t̃\* is ⟨B x_L, A t̃\*⟩. The Stokes part of x_L − x_S lies in J, and J is killed by T\*-testing. Hence:
- (i) Transport acts on the actual field x_L = t⊥ + (the core response to t⊥'s forward cross). Poincaré is needed **only on T⊥** (Lemma 143-L). The core part is the ρ₁/ρ₀ composite of the T⊥ trial (0.077/0.0093 on doc80, 0.034/0.0019 with far p × 2).
- (ii) The ⊥-dual norm of this functional compares t̃\* with t̃⊥. The difference ⟨Bx_L, AJc(t̃)⟩ is exactly 118's P\*-type term (transport tested against the core adjoint response). This is where q\* lives. 91's recursion charges it inside κ_c/g_T. **Not re-proved here.** 118's q\* ≤ 0.15 (or the mixed X\* budget) is still the item for g_T.

## 3. Lemma 143-L: the per-mode tail certificate on T⊥

### 3.1 Statement
Fix a mode m and weights w_e ≥ 0 per layout element. B(u) = Σ_e w_e b_e(u), with b_e = ‖∇u‖²_e (b2) or ‖u‖²_e (b0), and a = ‖Δu‖² = ‖∇Δψ‖². H_m is the mode-m space (ψ ∈ H³, ψ = ψ′ = 0 at r = 1, ψ = ψ′ = ψ″ = 0 at r = 100).
- Let 𝒮 be a sub-mesh refining the layout, with sub-elements s. Let T_m = ker Δ_m³ = span{r^{±m}, r^{2±m}, r^{4±m}} (with r^α log r at the double roots when m ∈ {0, 1, 2}).
- Let V⁺ = {ψ ∈ H_m : ψ|_s ∈ P_{q_s} + T_m for every s}, with q_s ≥ p_{e(s)}, so V⁺ ⊇ J.

Then

  **sup_{u ∈ T⊥_m} B(u)/a(u) ≤ S_V + S_W**,
  S_V := sup_{v ∈ V⁺, v ⊥_a J} B(v)/a(v),  S_W := max_s w_{e(s)}·κ_s,
  κ_s := sup over all bubbles β on s (β = β′ = β″ = 0 at the ends) of b_s(β)/a_s(β).

### 3.2 Proof
- **(a) Splitting.** W := V⁺^{⊥a}. Since J ⊂ V⁺, T⊥ = (V⁺ ⊖_a J) ⊕_a W. For u = v + w: a(u) = a(v) + a(w), and |B(v, w)| ≤ B(v)^{½}B(w)^{½} because B ⪰ 0. So B(u) ≤ (√(S_V a(v)) + √(S_W′ a(w)))² ≤ (S_V + S_W′)a(u) by Cauchy–Schwarz in ℝ², where S_W′ := sup_W B/a.
- **(b) W is element-local.** Take w ∈ W.
  - Let ℓ be the piecewise-T_m function with w's traces (ψ, ψ′, ψ″) at every sub-node. Six traces fix one element of T_m per sub-element, so ℓ exists, is C², and is in V⁺.
  - β := w − ℓ is a bubble on each s.
  - For a bubble β and h ∈ T_m on s, three integrations by parts give a_s(β, h) = −∫_s βΔ³h = 0. The boundary terms carry β, ∂_rβ or Δβ, all zero at the ends.
  - Hence 0 = a(w, ℓ) = a(ℓ) + a(β, ℓ) = a(ℓ), so ℓ = 0 and w = β.
  - Moreover a_s(β, f − ℓ_s(f)) = 0 for all f ∈ P_q. So W = ⊕_s W_s, with W_s ⊂ the bubbles of s.
- **(c) Local bound.** B and a are sums of sub-element integrals. So B(w) = Σ_s w_s b_s(β_s) ≤ Σ_s w_s κ_s a_s(β_s) ≤ S_W a(w). ∎

### 3.3 κ_s (both closed or certified)
- **Radial:** κ_s^{(2)} ≤ 1/Λ_s² and κ_s^{(0)} ≤ 1/Λ_s⁴, with Λ_s = 1/(h_s √(λ₅(ρ_s+1)/(ρ_s−1))).
  - λ₅ = 50711252413/125000000000 is the arb-certified unweighted constant of 61 P1 for p = 5 (all bubbles), from `poinc_bubble.certify(5)`.
  - The weight factor bounds w = ρ + s ∈ [ρ−1, ρ+1].
  - Level 2 and level 0 follow from 61 P2 (local IBP, bubbles clamped).
- **Angular (m ≥ 4):** κ_s^{(2)} ≤ ((m−1)/(m−3))(b_s/m)², by 71-T1 on the one clamped sub-element; κ_s^{(0)} ≤ κ_s^{(2)}(b_s/(m−1))² by 61 P3. Either bound may be used, whichever is smaller.

### 3.4 Remarks
- **(i) Relation to the referee's route.** Interlacing plus Lehmann–Goerisch would need a spectral gap of the broken problem above the kernel count. Lemma 143-L needs none. It is the Liu–Oishi a-priori bound, with the projection-error constant made *exactly local* by putting T_m into V⁺.
- **(ii) The same lemma for T\*_k.** T\*_k = Ĵ_k^{⊥a} with Ĵ_k = span{νy − ikΩ A⁻¹y}. A⁻¹ of a polynomial mode function is again a finite combination of r^j, r^{±m}, r^{2±m} (Δ_m r^j = (j² − m²)r^{j−2}). So Ĵ_k can be adjoined to V⁺, and 143-L gives the T\* certificate too, at × (number of bands) the cost (§1).
- **(iii) Practical variant 143-L′.** Poly-only V⁺, with ℓ controlled by δ_s = ‖(I−Π_s)(ñ − ℓ(ñ))‖. This is exponentially small on small s, but it needs the global coercivity of a on E and δ·√S_E ≪ 1 (S_E ≲ 3e7). Not pursued. Lemma 143-L is exact.

## 4. Numbers

### 4.1 S_W on L80f (RIG, `tc_submesh.py 0.05 0.05 8`)

| zone | t_e | sub-elements per element | h_s | Λ_s (min) |
|---|---|---|---|---|
| wall [1, 1.5] | 175.3 | 37 / 42 / 48 | 1.96e-3 | 794 |
| [1.5, 4] | 36.01 | 17–37 | 9.5e-3 | 162 |
| [4, 28] | 17.64 | 22–125 | 1.96e-2 | 79 |
| [28, 100] | 6.03 | 45–69 | 5.8e-2 | 27 |

- Certified, for every m: **S2_W ≤ 0.049894, S0_W ≤ 0.0024894, SGs_W ≤ 9.62e-5, SGf_W ≤ 3.70e-8**.
- These give Q_W := (SGs_W + √SGf_W)/ν ≤ **0.0093800**.
- Size: 1489 sub-elements, dim V⁺ ≈ 4.1e4 per mode. This is a certificate-side space; the core J / L80f n are unchanged.
- The sizing is driven by the wall's q_π target (S2). For Q alone the far ring could be ~2× coarser.

### 4.2 S_V and Q_m (IND, `tc_cert.py`; V = 97's poly rich space at Lt = 40, a subset of V⁺, Lt-converged per 97)

| m | n_J | S_V: S2 / S0 | Q_V | + S_W (RIG) → S2 / Q_m bound |
|---|---|---|---|---|
| 0 | 505 | 0.861 / 0.767 | 0.1637 | 0.911 / 0.1731 |
| 219 | 388 | 0.703 / 0.504 | 0.1330 | 0.753 / 0.1424 |
| 495 (= M[23,28]+1) | 53 | **0.939 / 0.887** | **0.1769** | **0.989 / 0.1863** |
| 603 | 15 | 0.800 / 0.640 | 0.1502 | 0.850 / 0.1596 |
| > 603 | 0 | 71-T1: S2 ≤ 0.998 | — | **Q = 0.187702658 (RIG)** |

The totals printed in the logs use a *local Ritz* S_W at the coarse q, not the sub-mesh S_W, and are superseded by this table. Those local numbers (0.17–0.24 on the wall) are exactly why the sub-mesh is used.

**Q on T⊥/L80f = max(0.18770, max_{m≤603} Q_m) = 0.18770, provided every Q_V(m) ≤ 0.1783.** The sampled worst is 0.1769. By construction (97 §2.4) the binders are m = M_e + 1, where Λ_θ = m/b_e ≈ t_e.

## 5. Pod commands
- **IND sweep of every m ≤ 603** (≈ 150 s per mode single-thread, ≤ 1 GB per shard; 30 shards ≈ 50 min, within the 32-core / 15 GB side-job cap):

  ```
  cd /root/cyl/prod/final_proof; for i in $(seq 0 29); do SHARD=$i/30 OMP_NUM_THREADS=1 nohup python3 scripts/tc_cert.py all 40 24 > scripts/tc_cert_all_$i.log 2>&1 & done
  ```

  Pass: every line has Q_V ≤ 0.1783 and S2(S_V) ≤ 0.950.
- **Certificate (OPEN; spec, not yet coded):** per mode, a verified test of μ·a − B ⪰ 0 on V⁺ ⊖ J, with V⁺ on the §4.1 sub-mesh.
  1. Local Grams in arb from exact moments: all atoms are r^β log^k r with integer β, so every integral has a closed form, scaled by x = r/c_s.
  2. Exact local trace/bubble elimination, giving a banded global matrix with arb radii.
  3. The J-constraint by the exact Schur form Z = [−A_JJ⁻¹A_JR; I], with the residual-bounded G̃ plus a perturbation term.
  4. PD by float Cholesky with the Higham 10.3 backward-error bound, c > γ_{n+1}‖R‖²_F + ‖radii‖.
  5. μ := S_V(IND)·(1 + 1e-3).

  Size: n ≈ 4.1e4 banded + rank 2n_J ≤ 1e3. Estimated ≤ 1 min per mode on 4 cores, so 604 modes ≈ 2.5 h on 32 cores.

## 6. Status table

| item | status | evidence |
|---|---|---|
| Tail choice | **CLOSED (decision)**: T⊥ is the spatial tail; T\* is used only as test rows in ρ̂; T_B is the fallback | §1, 143-I |
| Lemma 143-I (Schur invariance under trial/test complement) | CLOSED (PROVED) | §2 |
| Lemma 143-S (‖Σ^S⁻¹‖ ≤ 1/ν in quotient norms, angle-free) | CLOSED (PROVED) | §2 |
| Lemma 143-L (T⊥ sup ≤ S_V + S_W, W element-local) | CLOSED (PROVED) | §3 |
| S_W on L80f sub-mesh (all m) | **CLOSED (RIG)**: S2 ≤ 0.0499, S0 ≤ 0.0025, Q_W ≤ 0.00938 | tc_submesh |
| Q, m > 603 on T⊥/L80f | CLOSED (RIG): 0.187702658 | 71-T1, = 89 |
| Q_m, S2 for m ≤ 603 | **REDUCED**: IND ≤ 0.1863 / 0.989 on 4 sampled modes (binder m = 495); **minimal missing input = the verified per-mode PD for S_V on V⁺ (§5)** | tc_cert |
| ρ̂ with T⊥ | REDUCED (IND): mixed 1.026 (doc80 far p) / 0.841 (far p × 2); OPEN: proxy rerun on L80f + far p; q\*-type term (§2(ii), 118) for g_T | tc_rho_mixed, tc_rho_perp |
| σ_ct under T⊥ as trial | IND: equals T_B on doc80 (0.746 vs 0.747); physical, not an angle artefact. 97's 0.70 is a ring-M comparison | tc_rho_perp |
| Y_T on L80f's smaller J | OPEN (unchanged from 97 R8) | — |

## 7. Self-referee
- **R1. Is Lemma 143-L's W really local?** Everything rests on a_s(β, h) = 0 for bubbles β and triharmonic h. Per mode: a_s(β, h) = ∫∇Δβ·∇Δh. The first IBP moves ∇ onto ∇Δh and leaves boundary term Δβ·∂_rΔh, where Δβ = β″ + β′/r − m²β/r² = 0 at the ends. Then ∫Δβ Δ²h = ∫β Δ³h plus boundary terms in β and ∂_rβ, which are zero. ✓ The C² gluing of ℓ needs six independent trace functionals on T_m|_s. That is the unisolvence of the triharmonic Hermite problem on an annulus, true because the 6×6 trace matrix is a generalized Vandermonde in distinct (or log-confluent) exponents at two distinct radii. This is not verified numerically here; add it to the certificate as an assert.
- **R2. Direction of every number.** S_W is an upper bound (RIG). S_V from Ritz on a *subset* of V⁺ is a lower bound on S_V(V⁺). So §4.2's totals are IND in the unsafe direction until §5 runs. The pod certificate uses μ above the Ritz value and fails loudly if the richer V⁺ raises the sup.
- **R3. Mode sampling.** Only m ∈ {0, 219, 495, 603} were run at Lt = 40 (97 sampled 21 modes at Lt = 16 with the same S_V up to 3 digits: 0.939 at 495). The margin at the binder is 0.8 % in Q (0.1863 vs 0.1877) and 1.1 % in S2. It is thin, and the §5 sweep must cover every m.
- **R4. ρ̂ numbers are proxies at doc80's far p (64…18), not L80f's (20…25).** The "0.841" is not an L80f statement. The mixed row also re-uses 91's X = g_T = 86, which was built with T_B-type bookkeeping. 143-S removes the angle from the Stokes part only.
- **R5. 143-I is algebra.** It says nothing about which split gives the *sharpest* estimate. The claim "T\* is only a test representation" is a statement about bookkeeping. The analytic content left open is the §2(ii) term, i.e. 118's q\*.
- **R6. Q form.** Q_m = (SGs + √SGf)/ν with separate sups is 71/81's form and is ≥ the joint sup. G_sym zone values are still 54-ASSUMED (REFEREE 97/89). The 0.16 % margin at m > 603 is inherited, unchanged.
- **R7. Not done:** the poly+T_m arb Gram code (§5 spec), and x̄/Y_T on L80f.

## 8. Proposed ledger line (02 not edited)
> 143 tail choice: spatial tail = T⊥ (a-orthogonal to J) on L80f (n 3.64e5, sin² = 1); T\* only as test rows in ρ̂ (Lemma 143-I: Schur complement independent of trial/test complement; PROVED). 143-S: ‖Σ^S⁻¹‖ ≤ 1/ν in quotient norms, angle-free (PROVED). 143-L: sup_{T⊥} B/a ≤ S_V(finite, V⁺ = C² piecewise P_q + ker Δ³ on a sub-mesh) + max_s w/Λ_s² (61 all-bubble constant); W exactly element-local (PROVED). S_W RIG on 1489-sub-element mesh: S2 ≤ 0.0499, Q_W ≤ 0.0094. Q = 0.18770 for m > 603 (RIG); m ≤ 603 IND ≤ 0.1863 (binder m = 495). ρ̂ mixed 1.026 (doc80 far p) / 0.841 (p × 2), IND. OPEN: verified per-mode PD for S_V (pod spec §5); proxy on L80f; q\*; Y_T.
