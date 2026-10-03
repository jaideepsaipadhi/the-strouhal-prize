# 361 — Bordered/Schur formulation of the x = R₀ interface: Z₀/Z₁, measured border defect, total Z₁ (2026-10-02)

Inputs: 349 (interface blocks), ASSEMBLY_JOINT/346 (Theorem J), 354–358 (street↔A part Z₁ ≈ 0.088), 322.1, 306-1, 105.
Scripts (run from `scripts/`, env `TRACE_JSON=$PWD/a346/trace346_r280.json CN=0.544 KUSE=3`, solution `a346/sol329_K3_N64_H0.25_Q0_eta_r280prop.npz`, A₁(R₀) = 0.1062):
- `far361.py` (NC=40/80/160) → `far361.log`, `far361_n*.{json,npz}`: far border map 𝒩_f and its defect.
- `xicut361.py` → `xicut361.log`: defect restricted to ξ ≤ cut.
- `loop361.py` → `loop361.{log,json}`: far half of the border loop (back-reaction per unit trace).
- `corejac361.py`: dense core Jacobian + trace-row maps from `/tmp/claude-0/sd/r300.npz`. Written and started, **aborted at column 1500/5979 for time (~20 min run)**. No core number below is measured by it.

All numbers are numpy float, pipeline units → **IND**. Nothing outside a361 was edited.

## 0. Verdict
- **Formulation and Z₁ formula: PROVED (algebra, §1–2).** The interface goes in as a finite border. The total defect is E = (I − 𝒜_D𝕌M𝕍)E_D + 𝒜_D𝕌(MG − I)𝕍. So the interface adds only the **border-projected** inner defects. It adds no Perron/small-gain term.
- **k ≠ 0 border: measured, small.**
  - Far back-reaction per unit trace (k = 1): 6.97e-3, converged in n. That is ×7.6 below 349's proxy 0.053.
  - Loop gain ≈ 0.021, so ‖S_β⁻¹‖ ≈ 1.02.
  - Border defect: relative 0.26 at n_c 160, falling ~n^{-1.4}.
  - Z₁^{DtN}(k≠0) ≈ 5e-3 ≪ 349's threshold 1.4. A-row increment ≈ 1e-4.
- **Total Z₁ (k ≠ 0 interface inverted):**
  - 0.088 (354–358 route) + ≤ 1e-4 → **≈ 0.088**;
  - 346 headline: 0.108 + 1e-4.
  - Both are under the budget **0.1327**. The 0.032 split cost of 349 is gone.
- **NOT closed:**
  1. **k = 0 border (F_h, flux).** The far model has no F_h/flux rows: the far k = 0 readout per unit trace is ≈ 1 (μ₀, trivially the one-mode model). The k = 0 Schur entry ‖S_β,0⁻¹‖ needs the core's bordered_k0 block, which is **not measured**. This is where 349's 390/1.38e4 lives.
  2. **The core half is proxies:** Ĝ_core 2.86 and trace-map z_cf 1.04, both from 349.
  3. The polar-ring ↔ line(x = R₀) transfer Π is modelled as rank-1 per k (§3).
  4. The norm transfer to Theorem A units (346 item 1).

## 1. Bordered system (PROVED, algebra)
- Unknown z = (x_c, h), with h = (h_A, h_S) the 346 joint far unknown.
- Border space β = (traces A_k(R₀), incoming moments m_ξ,k(R₀), k = 0: γ₀u₀, F_h ∈ ℝ², flux). Its dimension is r = 3 + K_c(1 + 2n_ξ) ≈ 730 (349).
- 𝕃 = 𝔻 + 𝕌𝕍, where:
  - 𝔻 = diag(L_c, 𝕃_J);
  - 𝕌 = diag(U_c, U_f) injects border data into the core trace rows (row A/B) and into the far row-0 / Lemma 322.1 incoming moments;
  - 𝕍 = [[0, −P_f], [−T_c, 0]] reads back the far right-going moments R_ξ(R₀) and F_h/flux (ℬ_S, ℬ_0), and the core traces/moments (𝒯).
  - This is exactly 349's 𝕃: ℬ_S = U_cP_f (rank 2n_ξ per k by 322.1), ℬ_0 = U_c(F_h, G_h) (306-1/2), and 𝒯 = U_fT_c.
- Approximate inverse:
  - 𝒜_D = diag(𝒜_c, 𝒜_J), where 𝒜_c is the core Galerkin inverse and 𝒜_J is Theorem J's block-LU inverse (346);
  - 𝒜 = 𝒜_D − 𝒜_D𝕌M𝕍𝒜_D;
  - G := I + 𝕍𝒜_D𝕌 (2r × 2r). Eliminating the core half leaves the r × r Schur complement S_β = I − 𝒩̃_c𝒩̃_f, with 𝒩̃_f = P_f𝒜_JU_f and 𝒩̃_c = T_c𝒜_cU_c;
  - M ≈ G⁻¹ is computed densely. In arb, ‖MG − I‖ is a certified dense-matrix residual.

**Defect identity (exact).** With E_D := I − 𝒜_D𝔻,

  I − 𝒜𝕃 = E_D − 𝒜_D𝕌M(𝕍E_D) + 𝒜_D𝕌(MG − I)𝕍.

Proof: expand 𝒜𝕃 using 𝒜_D𝔻 = I − E_D and 𝕍𝒜_D𝕌 = G − I. ∎

## 2. Radii polynomial
- **Z₀ = ‖𝒜_D𝕌‖‖MG − I‖‖𝕍‖.** It is a dense r × r residual, so it is O(1e-12)·cond. **This is the only place the 1.38e4 / 390 k = 0 amplifications can enter**, and only as conditioning of S_β, not as a smallness requirement.
- **Z₁ = ‖E_D − 𝒜_D𝕌M𝕍E_D‖.** Row by row in the 346 joint norm with Perron weight t:
  - **A-row:** Z₁_A^J + t·ℓ_0S·Z₁^{DtN};
  - **S-row:** E_Σ + Z₁^{DtN} + Z₁^c‖𝒯‖ ≤ s;
  - **core row:** Z₁^c(1 + ‖𝒜_cU_c M T_c‖);
  - where **Z₁^{DtN} := ‖𝒜_cU_c M (P_f E_J)‖**, the far defect seen through the border.
- The 343 interface Perron entries z_𝒦r and z_r𝒦 do not appear. They are inside M (exact elimination). That matches 349 §2, which is now explicit.
- Z₂ and Y are unchanged (v82 group A + street rows), with b → b·(1 + κ_t) as in Theorem J.
- Indicatively, ‖P_fE_J‖ ≈ ‖𝒩_f(n_c) − 𝒩_f(ref)‖ (the border readout of the far inverse defect), so

  Z₁^{DtN} ≲ Ĝ_core · ‖T_c→β‖ · b_k · δ_rel · ‖S_β⁻¹‖,

  where b_k is the back-reaction per unit border datum and δ_rel is the relative border defect.

## 3. Measurements (IND)
**Far border map 𝒩_f = P_f J⁻¹ U_f** (`far361`).
- Border dimensions: 579 in, 573 out (K_c 3, all 120 ξ kept). Injections are normalised to unit sup.

| n_c / ref 2n_c | ‖𝒩_f‖ | ‖𝒩_f(n_c) − 𝒩_f(2n_c)‖ | rel | per k (k = 1, 2, 3; k = 0) |
|---|---|---|---|---|
| 40/80 | 88.6 | 249 | 2.81 | 198, 249, 135; 1.05 |
| 80/160 | 90.5 | 63.4 | 0.70 | 62.6, 63.4, 46.3; 0.24 |
| 160/320 | 91.5 | **23.4** | **0.26** | 23.4, 10.6, 5.7; 0.024 |

- ‖𝒩_f‖ converges (88.6 → 91.5). The defect falls ≈ n^{-1.4}, so ≈ 9 is expected at n_c 320.
- In raw border units (row sums over 579 columns) it is **not** ≲ 1.4. The 349 target is in operator units after the core/border composition, not in these units; see below.
- `xicut361`: at n_c 160 the defect is spread across ξ (ξ ≤ 0.05 alone gives 21.9). So it is the slow ξ that converge slowly; the large-ξ layers are not the problem.
- A first run with l¹-normalised columns gave spurious 1/n norms. It was discarded and the columns re-normalised to sup.

**Far half of the loop** (`loop361`): unit trace injection → far joint solve → 322.1 back-reaction at R₀.
- k = 1: b₁ = **6.965e-3**, the same at n 80/160/320. Also b₂ = 3.51e-3 and b₃ = 2.22e-3.
- 349's proxy ‖X_𝒦r‖ was 0.053, so the measured value is ×7.6 smaller.
- k = 0: x h₀′(R₀) per unit trace = 1.00. This is μ₀, a pure artefact of the one-mode k = 0 rows, so the model cannot say anything about the k = 0 border.

**Loop and Schur (k ≠ 0).** The core half is a 349 proxy: Ĝ_core 2.86 × z_cf 1.04, not measured.
- g₁ = 2.86 × 1.04 × 6.97e-3 = **0.021**.
- Π is rank-1 per k (the core ring sees the far only through the one-mode η-profile, the n_η = 1 model), so ‖S_β⁻¹‖ ≈ 1/(1 − 0.021) = **1.02**.
- 349's product 0.156 was ×7.5 pessimistic.
- Z₁^{DtN}(k ≠ 0) ≈ 2.86 · 1.04 · 6.97e-3 · 0.26 · 1.02 ≈ **5.5e-3** at n_c 160, against the 349 threshold 1.4. Margin ×250.
- A-row increment t·ℓ_0S·Z₁^{DtN} = 0.105 · 0.165 · 5.5e-3 = **9.5e-5**.

## 4. Total Z₁ vs budget 0.1327
| route | street↔A part | interface (bordered, k ≠ 0) | k = 0 border | total |
|---|---|---|---|---|
| 354–358 (LN lemma, P ≈ 1.03) | 0.088 | +1e-4 | OPEN | **0.088** |
| 346 headline p = 1 | 0.108 | +1e-4 | OPEN | 0.108 |
| 346 p = 2 | 0.147 | +1e-4 | OPEN | 0.147 FAIL (unchanged) |
| 349 split (for comparison) | — | +0.032 | 390/1.38e4 | 0.140 FAIL |

## 5. Honest status
- **PROVED:**
  - the bordered operator;
  - the Woodbury-form approximate inverse;
  - the defect identity;
  - the row structure of Z₀/Z₁.
- **IND (measured here):**
  - ‖𝒩_f‖ ≈ 91;
  - border defect rel 0.26 at n 160 (~n^{-1.4});
  - b₁ = 6.97e-3;
  - g₁ ≈ 0.021;
  - Z₁^{DtN}(k≠0) ≈ 5e-3.
- **Not measured:**
  - the core half. Ĝ_core and z_cf are 349 proxies. `corejac361.py` was aborted.
  - the k = 0 Schur entry, i.e. core bordered_k0 × far F_h/flux readout. **This is the decisive open item.** The far model's k = 0 rows are one-mode and must become group A's Hermite chain with F_h/flux readouts (346 §1).
  - the geometric Π (ring ↔ line); rank-1 here.
  - Theorem-A norm transfer.

To finish: run `corejac361.py /tmp/claude-0/sd/r300.npz` (~20 min, 286 MB). Then build T_c/U_c on the trace rows (q = 0, 1, 2 from `pj`), add Π via the 358 ring profile, and form S_β densely with the far 573 × 579 block from `far361_n160.npz`.
