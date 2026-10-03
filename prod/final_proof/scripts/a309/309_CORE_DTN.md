# 309 — Core transparency with the DTN m = 0 edge: the 0F defect removed, c₁ cost, and item 2's remaining pieces (a)–(c)

2026-10-01. Continues 306 (ledger item 2: "[A3] C satisfies 117-T up to a Z₁ defect").
Inputs: 306 (+log), 117, 105 v66, `scripts/gal/gal_bc.py` (`Closure`, `_ExactBasis`, `m0_edge`, `resolve_dtn`), `scripts/gal/BASIS_SPEC.md` §3, 240/241/249/260 (c₁ chain), `scripts/gal/orbit300.sh`, `ladder300.sh`.
**No existing file edited.** New files (all in `scripts/a309/`):

| script | what | runtime | log |
|---|---|---|---|
| `m0check309.py` | m = 0 edge acting on Γ log r, DTN vs 0F | < 1 s | `m0check309.log` |
| `c1sweep309.py` | sweep260 with the DTN c₁ and e-row | 20 s | `c1sweep309.log` (+ `c1_rerun309.log`: c1_260/leak260 reruns) |
| `dtn309_arb.py` | (a) arb tables + a-posteriori row-B residual, exact and symbol modes | 1–60 s | `dtn309_symbol.log`, `dtn309_permode.log`, `dtn309_exact603.log` |
| `etail309_arb.py` | (b) Dirichlet-edge reflection of Ê, per (k, m), arb | < 1 s | `etail309.log` |
| `na309.py` | (c) N_A^h from an orbit npz | 0.5–2.5 min (small ckpts) | `na309_plumbing.log` |

Labels: PROVED / CLOSED (arb) / EXACT / REDUCED / IND / OPEN.

## 0. Verdict

| item | status |
|---|---|
| m = 0 swirl defect r_0F (306 T2-d) under GAL_BC_M0=DTN | **REMOVED (PROVED, §1)**. The m = 0 edge row is row B, which vanishes identically on Γ log r. Row A is not imposed at m = 0. Γ/(2πr) is therefore admitted exactly. What is left is row B's own accuracy in the m = 0 slot, which is part of r_DtN |
| Production really is DTN everywhere? | **Not quite.** `orbit300.sh`: DTN. `ladder300.sh` still exports `GAL_BC_M0=0F`. Checkpoint meta does **not** record the convention (all 7 local ckpts). Provenance is unverifiable from the npz → **pipeline fix owed** (§1.4) |
| c₁ under DTN | **CLOSED (arb).** The current chain is the **C² cut (260)**: c₁ = **1.41259776637 ± 1.1e-12** (was 1.34647429487), +4.91 %. The C¹ pair 1.40899391969 / 1.34235915305 that the request quotes is superseded since v55/260 (§1.2) |
| K* (x·y ≤ 2.5) | **1.3942·10⁶ → 1.5175·10⁶ (W2), 2.1702·10⁶ → 2.3658·10⁶ (W0)**, +8.8 % / +9.0 %. REDUCED, float sweep exactly as 260 (§1.3) |
| (a) DtN tables | Tables: **CLOSED (arb)**. Exact mode, visible subspace: **CLOSED (arb), 1.2·10⁻⁹**. **But production does not use the exact tables.** orbit300 has M = 128 < 350, so `resolve_dtn` = **symbol**. Its defect on exact exteriors is enclosed: k = 0 per-mode **2·10⁻⁴–8·10⁻⁴** relative. Invisible (upstream) part: **OPEN** (§2) |
| (b) Ê Dirichlet edge, potential part | **Computed (arb per (k, m); sup over k IND).** At (ρ_c, R) = (50, 300): **θ_Ê ≤ 0.0278 at ρ_c, ≤ 0.0334 on [1, ρ_c]** (m = 1). m = 0 has no potential reflection at k ≠ 0 (PROVED). Book θ_Ê in Z₁ (§3) |
| (c) N_A | **Precise definition + script (§4).** Plumbing on small ckpts: N_A^h ≈ **2.9·10³ (DTN) / 1.15·10³ (0F)** at R = 300. These are coarse, IND, **not production**. Production run: OPEN (command given) |
| Item 2 overall | **REDUCED, not closed.** Open: r_DtN (symbol remainder at k = 0 and the invisible part), N_A at production, the provenance flag, and the c_z m = 0 recheck (§1.3) |

## 1. GAL_BC_M0 = DTN: the m = 0 reflection defect is removed

### 1.1 Lemma 309-1 [PROVED]
Under `GAL_BC_M0=DTN` the m = 0 edge conditions at r = R are (i) and (ii); row A is never imposed at m = 0 (`boundary_rows`, `nz` mask):
- (i) the flux Stokes row (Galerkin, unchanged);
- (ii) row B in the q = 1 slot: R(ω_r − (Xω)₀) = 0, or the symbol ring row.

These hold for **every** trace of a decaying exterior field of the form const + Γ log r + (Oseen vortical). Hence the m = 0 swirl is transparent up to row B's own defect.

*Proof.* ψ = Γ log r has ω = −(ψ″ + ψ′/r) ≡ 0 and ω_r ≡ 0. Row B is linear in (ω, ω_r) in both modes, so it vanishes on this mode at every m (X couples m, but the input is 0). The constant is invisible to every row. On the vortical part, row B at m = 0 is the m = 0 row of the same Oseen DtN as at m ≠ 0, so its error is r_DtN (§2). At k ≠ 0 the m = 0 swirl has no harmonic part at all (§3.1). ∎

Under 0F, the slot reads R ψ₀′(R) = Γ ≠ 0, so the Dirichlet edge rejects the circulation mode. That rejection is 306's d₀.

`m0check309.log` (symbol, M = 24, R = 300, linear part of the rows):
- DTN: |rows on Γ log r| ≤ **1.3·10⁻²¹**;
- 0F: m = 0 slot = **1.000**.

**306 T2-d is therefore deleted from ρ_h**, with two conditions:
- the certified C uses `GAL_BC_M0=DTN` (§1.4);
- the m = 0 row-B defect is carried inside r_DtN.

### 1.2 c₁ for the DTN test space [CLOSED, arb]
- **Y_c changes at m = 0 only.** Under DTN the m = 0 swirl trace is free. That is 240/260's edge "N" (free edge). For m ≥ 1 the edge rows are *identical in both modes* (rows A/B), so 240's caveat ("N rows m ≥ 1 not valid") does not arise. The m ≥ 1 entries stay the D values.
- Hence **c₁(DTN) = max(‖Π₁‖₀^N, sup_{m≥1}‖Π₁‖_m^D)**.

| quantity | 0F (D), C² | **DTN (N), C²** | C¹ (0F / DTN), superseded |
|---|---|---|---|
| ‖Π₁‖₀ = c₁ | 1.34647429487 ± 3.1e-12 | **1.41259776637 ± 1.1e-12** | 1.34235915305 / 1.40899391969 |
| sup_{m≥1} ‖Π₁‖_m | 1.047021 | 1.047021 (same rows) | 1.046366 |
| ‖Π₂‖₀ | 1.5020171 | **1.6028693** | 1.4961484 / 1.598085 |
| e-row loc coef, m = 0 | 0.202013 | **0.194099** | 0.185148 / 0.177895 |
| e-row sup used (E_RING) | 0.202013 | **0.194099** (m = 1: 0.191869) | — |

Reruns are in `c1_rerun309.log` (`CUT=5 c1_260_arb.py 30`, `CUT=5 leak260_arb.py 20 600`) and match 260 to all printed digits.

**Cost: +4.91 % in c₁ (C²).** The e-row coefficient *decreases* by 3.9 %.

### 1.3 Downstream recompute (`c1sweep309.py`; float, IND exactly as sweep260)

| variant | x·y ≤ 2.5, W2 / W0 | x·y ≤ 2.0, W2 / W0 | Δw_ee^tail/λ_𝒪 at K* (W2 / W0) |
|---|---|---|---|
| 260 adopted (0F) | 1.3942·10⁶ / 2.1702·10⁶ | 2.1214·10⁶ / 3.3175·10⁶ | 0.3819 / 0.3363 |
| **309 DTN (c₁ 1.412598, E_RING 0.194099)** | **1.5175·10⁶ / 2.3658·10⁶** | **2.3118·10⁶ / 3.6203·10⁶** | **0.3598 / 0.3167** |
| C¹ reference 0F / DTN | 8.341·10⁵ / 1.287·10⁶ → 9.059·10⁵ / 1.400·10⁶ | | |

- x·y is monotone on [K*, 10¹⁰] in every row.
- **K* rises 8.8 % (W2) / 9.0 % (W0).** The Δw_ee loc slot falls by 6 %.

**Not rechecked (owed, cheap):**
- c_z (249), c_ee and e_z (260) are attained at m = 1, which is the same in both modes.
- c_ee and e_out have no m = 0 entry (ψ₀ ≡ 0 on [1, ρ_b], zk260 l.167), so they are edge-independent.
- 249's m = 0 c_z entry uses the reduction ‖Π₁z‖_{Y_c,0} ≤ ‖χ₁ψ₀‖. Whether it holds verbatim for the free-edge test space has not been checked. If it does not, c_z could change only if the m = 0 value overtook 12.885.

**Where 1.342…/1.346… must be replaced by the DTN value.** These are the documents that state c₁ as the operative constant. Substitute **1.41259776637** (C², current) or **1.40899391969** wherever the C¹ cut is still used.

| file | location | what changes |
|---|---|---|
| `105_PARAMETRIX.md` | l.363 ("Leakage factor … c₁ = 1.342359153", 240 §2) and l.370 (x = c₁‖ring‖ + c_z‖z_K‖, "c₁ = 1.342359") | 105 still carries the **C¹** value: stale twice (C² and DTN). Should read 1.41259776637 (DTN, C²) |
| `260_RING_C2_ZK.md` | §0 row 1 (adopted c₁), §1.1 table, §3 adopted K* row | c₁ → 1.41259776637; ‖Π₂‖ → 1.6028693; e-row → 0.194099; K* → 1.5175·10⁶ / 2.3658·10⁶ |
| `scripts/sweep260.py` | V[...] c1 = 1.346475; E_RING = 0.202013 | → 1.412598 / 0.194099 (as `c1sweep309.py`) |
| `scripts/a295/sweep295.py` + `295_LEAK_241T.md` §0 | base c1 1.346475; K* 1.3942e6 / 2.1702e6 | sensitivity rows rerun with 1.412598 |
| `249_PI1_ZK.md` | l.54 (x = c₁(T1+T2+T3)…, c₁ = 1.3424), K* table | C¹ and 0F; historical; superseded by 260 → 309 |
| `240_C1_0F.md` | §0 items 2 and 4 (c₁ = 1.34236, K*), §1 "c₁ = 1.342 applies" | the convention verdict "0F" no longer matches production. 240's own DTN row (1.40899, K* 7.86·10⁵ / 1.23·10⁶) becomes the relevant one at C¹ |
| `241_PI2_TAIL_BW.md` | §0, the m = 0 table, l.89 sup, K* table (l.132–140), l.158 | the "free" rows (1.408994 / 1.598085 / 0.177895) become operative |
| `scripts/gal/BASIS_SPEC.md` §3, LIFT q = 1, m = 0 | "v62 (0F, default) … c₁ = 1.34235915305" | the production default is now DTN; the c₁ cite should be 260/309 N |
| `gal_bc.py` docstring at `m0_edge` | "0F (default) … c1 = 1.34235915305"; code default `"0F"` | the code default still 0F (see §1.4) |
| `257/258/259` "Reproduced: c₁ = 1.34647… K* 1.3942e6 / 2.1702e6" | reproduction lines | historical; any rerun should use 309 |
| `02_LEAF_LEDGER.md` l.871/874/878 | v53–v56 entries | historical (no edit); the next ledger entry should record 1.41260 / 1.5175·10⁶ |
| `225/226/230/231` | 1.342 FD era | historical, superseded since 240; no action |
| downstream of K*: `276_FLUX_SLOT`, `285_FLUX_B`, `290_REG_O`, `scripts/a294/294_Z1_OFFDIAG.md`, `253_D_INTERVAL` | they quote K* 1.394·10⁶ / 2.170·10⁶ | rescale by the ×1.088 / ×1.090 above. Not recomputed here (each is its own sweep) |

### 1.4 Provenance (pipeline condition; nothing edited)
- `orbit300.sh` exports `GAL_BC_M0=DTN`.
- `ladder300.sh` exports **0F**.
- `m0_edge()` defaults to **0F**.
- `gal_newton` does not write the convention into `meta`. All 7 local checkpoints under `/tmp/claude-0/sd/` lack it.

**Requirement:**
- gal_newton records `meta['bc_m0'] = m0_edge()` (and `dtn` mode).
- gal_checks, defect_dd and certinv refuse a mismatch.
- `ladder300.sh` is switched to DTN, or retired.

Until then "production = DTN everywhere" is an **assertion about how the run was launched**, not a property of the npz.

## 2. (a) Validated DtN tables and the a-posteriori row-B residual (`dtn309_arb.py`)

**Setup.** Exact Oseen exteriors are ω = e^{λx}Σc_nK_n(μr)e^{inθ}. Column-normalised trace pairs at R:
- Φ = A, with A_mn = Î_{|m−n|}(λR);
- Φ′ = B_m + AG, with G = diag μK_n′/K_n(μR).

For the declared row B, define E by **row B(Av, Φ′v) = R·Ev** for exterior coefficients v. All matrices are in acb (160 bits). Bessel functions use arb `bessel_i` / `bessel_k`. The float tables and `L`, `U_r` are converted **exactly**, so the residual encloses the **declared** float row.

**Visible-subspace bound.** Take τ = 10⁻⁶. With W = V_rS_r⁻¹ from the float SVD of A, AW = U_r + Δ, where Δ is enclosed. For every trace ω = U_ra:
- |row-B defect| ≤ R·ε_vis·|a|, with **ε_vis := ‖EW‖_F**;
- ω lies within ‖Δ‖|a| of an exact exterior trace.

| check | value | status |
|---|---|---|
| Î_j(λR) tables, j ≤ 2M+2 (R = 100, 300; M ≤ 603) | \|arb − float\| ≤ **4.3·10⁻¹⁹** (R = 300), 8.2·10⁻¹⁹ (R = 100) | **CLOSED (arb)** |
| G_n = μK_n′/K_n, n ≤ M, k = 0, 1, 8 | relative ≤ **3.7·10⁻¹⁶** | **CLOSED (arb)** |
| symbol quantities (q₂, R_m) float vs arb | ≤ 5·10⁻¹² | CLOSED |
| **exact mode**, M = 603, R = 300 (declared rank 52), τ = 10⁻⁶ (32 visible dirs) | ε_vis ≤ **1.16·10⁻⁹ (k = 0), 1.17·10⁻⁹ (k = 1)**; R·ε = 3.5·10⁻⁷; ‖Δ‖ ≤ 1.5·10⁻¹⁰ | **CLOSED (arb), visible part** |
| exact mode, M = 128, R = 300 (rank 17) | ε_vis ≤ 2.7·10⁻¹⁰ | CLOSED (arb) |
| **symbol mode, M = 128, R = 300 = what orbit300 runs** (auto: M < 350) | **per exterior mode, relative to λ\|ω\|:**<br>• k = 0: **2.0·10⁻⁴ (n = 0) → 7.7·10⁻⁴ (n = 128)**<br>• k = 1: 2.8·10⁻⁶ → 2.0·10⁻⁵<br>• k = 8: 4·10⁻⁷ → 1.2·10⁻⁵<br>**Per unit visible trace (9 dirs):**<br>• k = 0: ε_vis = **6.9·10⁻²** (R·ε = 20.8; = 4·10⁻³ of λ; = O(1) of \|ω_r\|, which nearly cancels at k = 0)<br>• k = 1: 1.6·10⁻³ | **CLOSED (arb) as enclosures; NOT small at k = 0** |
| symbol, M = 128, R = 100 | k = 0 per mode 3.1·10⁻⁵ (n = 0) → **3.4·10⁻³** (n = 128) | CLOSED (arb) |
| invisible part (trace ⊥ range U_r; upstream weight ~e^{−2λR}) | ‖EA⁻¹‖ there ~ 1/S_min (≥ 10²⁰ in float; true ~e^{2λR}). It needs the **upstream exterior amplitude of the core continuation** (orbit) | **OPEN** |

**Reading.**
1. **The "declared exact tables, rcond 1e-15" are not the production object.** At R = 300 the exact DtN needs M ≳ √(2λR·37) ≈ 600 (gal_bc's own rule). With M = 128 it would be rank-starved (17 directions). So `resolve_dtn` selects the **symbol** row.
2. In production, r_DtN is therefore the **symbol remainder**. Measured on exact single exterior modes it is 2·10⁻⁴–8·10⁻⁴ at k = 0 and R = 300. That is **larger than at R = 100 for low n**, contrary to the docstring's "1/R at k = 0". The likely cause is that M = 128 under-resolves the R = 300 trace (bandwidth ~√(λR)·few), so aliasing dominates. This is IND as an explanation; the numbers themselves are arb.
3. Booking. For the visible part:

   **‖r_DtN,vis‖ ≤ R·ε_vis(k)·‖U_r^Tω_h‖** per k, with arb ε_vis as tabulated.

   - At k ≥ 1 this is ≤ 5·10⁻¹ × trace (symbol) or ≤ 4·10⁻⁷ × trace (exact, M = 603).
   - At k = 0, symbol mode, it is O(10¹) × trace in the visible frame, i.e. the k = 0 symbol row is **not usable as a certified transparent row**.
   - **Recommendation:** certify with `GAL_DTN=exact` at M ≥ 603 (ε_vis 1.2·10⁻⁹, arb), or pass Lrad ⊇ |E| to certinv2 `--rad` for k = 0 only.
4. The invisible part remains OPEN. It is the 306 "e^{−2λR} not enclosed" item, now stated as a precise orbit input.

## 3. (b) Time tail Ê with a Dirichlet edge: potential reflection (`etail309_arb.py`)

### 3.1 Statement
Fix |k| ≥ K_E and mode m, and let d := Ê_Dirichlet − (transparent continuation).
- d solves the homogeneous equation on 1 < r < R with zero wall data, and minus the transparent trace at R.
- The transparent field near R = (outgoing potential r^{−m}) + (vortical part ≤ e^{−g_k(R−ρ_c)} relative, 306 T2-e).
- At (ρ_c, R) = (50, 300), K_E = 87, Ω_lo = 0.43: g_87 = 11.21 (arb), so the vortical factor is ≤ **5.8·10⁻¹²¹⁸**.

**m = 0, k ≠ 0 [PROVED]:** the swirl satisfies ikΩV − ν(V″ + V′/r − V/r²) = 0. This is a modified Bessel equation with no harmonic solution, because Γ/r would need a multivalued pressure −ikΩΓθ. So the m = 0 reflection is purely vortical: ≤ e^{−g_kD}.

**m ≥ 1 [arb per (k, m) in the unsteady-Stokes per-mode model; sup over k IND]:**
- Model: ψ_d = Ar^m + Br^{−m} + C I_m(κr) + D K_m(κr), κ = √(ikΩ/ν).
- Conditions: ψ(1) = ψ′(1) = 0, (ψ, ψ′)(R) = −(R^{−m}, −mR^{−m−1}).
- Measure: Q(k, m) := |u_d|(ρ_c)/|u_inc|(ρ_c).
- The k → ∞ limit (boundary layers decouple; normal condition only) is Q_∞ = (ρ_c/R)^{2m}(1 + ρ_c^{−2m})/(1 − R^{−2m}).

| (ρ_c, R) | m = 1: Q at k = 87 / 600 / 10⁴ | Q_∞ | sup_{[1,ρ_c]} \|u_d\|/\|u_inc(ρ_c)\| (k = K_E, grid 200) | m = 2 | m = 5 |
|---|---|---|---|---|---|
| **(50, 300)** (105's ρ_c = 50) | **0.027782 / 0.027780 / 0.027778** | 0.027789 | **≤ 0.0334** | 7.72·10⁻⁴ | 1.65·10⁻⁸ |
| (40, 100) | 0.16008 / 0.16004 / 0.16002 | 0.16012 | 0.198 | 0.0256 | 1.05·10⁻⁴ |
| (100, 300) | 0.11113 | 0.11112 | 0.123 | 0.0123 | 1.7·10⁻⁵ |
| (40, 300) | 0.017780 | 0.017789 | 0.0220 | 3.2·10⁻⁴ | 1.8·10⁻⁹ |
| (250, 300) (105 §5.1 "R₂ ≈ ρ_c + 50") | **0.6945** | 0.6945 | 0.709 | 0.482 | 0.162 |

- Q decreases in k on every grid row.
- It is k-uniform to 4·10⁻⁴ relative. This confirms 116-Q/F: the potential part is k-independent.

### 3.2 Booking in Z₁
Put θ_Ê := sup_{m≥1, |k|≥K_E} sup_{r≤ρ_c}|u_d|/|u_inc(ρ_c)|. Then the Ê slot of C is C_Ê = C_Ê^T(1 + D_Ê), with ‖D_Ê‖ ≤ θ_Ê on r ≤ ρ_c (mode-diagonal, attained at m = 1). Book:

  **Z₁ ∋ θ_Ê·‖(Ê-slot contribution to the Z₁ row)‖, θ_Ê ≤ 0.0334 at (ρ_c, R) = (50, 300)**   (plus the vortical part, ≤ e^{−g_{K_E}(R−ρ_c)} ≈ 6·10⁻¹²¹⁸).

**Status and caveats.**
- The per-(k, m) values are arb (radii ≤ 4·10⁻⁷, so they do not shrink with precision; that is the arb Bessel radius at |κR| ~ 10⁴, still an enclosure).
- The sup over k is IND: a grid of 6 values plus the closed-form limit. Monotonicity in k is not proved.
- The sup over r is a 200-point grid (IND).
- **Model gap:** Oseen convection is dropped in the boundary-layer part. It does not act on the harmonic part (φ harmonic solves Oseen with p = −(ikΩ + ∂₁)φ). It only shifts the O(m/|κ|R) boundary-layer correction, whose total size here is the k = 87 vs ∞ spread (4·10⁻⁴ relative). Hence **IND**, not PROVED.
- **Warning:** the layout R₂ ≈ ρ_c + 50 (105 §5.1) gives θ_Ê ≈ 0.7, which is unusable. Only a far edge (R/ρ_c = 6: 0.03) makes the Dirichlet Ê acceptable.
- **The clean fix is unchanged from 306 §5.3:** give Ê the Laplace DtN row (row A) at R. Then this defect is EXACT (0).

## 4. (c) N_A as a precise orbit input (`na309.py`)

### 4.1 Definition
- **J₀** = dR₀/dc₀, the k = 0 diagonal block of the gal_core Jacobian at the orbit (`gal_jac.block(core, c, Ω, 0, 0)`). It is the linearisation about the time mean c₀ + base, with gal_bc edge rows under `GAL_BC_M0` and drag eliminated, i.e. L_w at k = 0 on D₂ with B_w supported in D₂ (χ_w ≡ 0 for r > R, 306 T1-c).
- **Output norm:** ‖∇u‖_{L²(D₂)}, with K the per-m Gram of ∇(∇^⊥φ_j) over all dofs.
- **Input:** interior-row data b_i = ⟨ρ, Aφ_i⟩. Edge rows are 0: their defects are booked in ρ_h, 306 §3.
- For ρ = div G, |aᴴb| ≤ ‖G‖‖∇Aφ_a‖, hence **‖ρ‖_N ≥ ‖b‖_{W⁻¹}**, where W is the per-m Gram of ∇(Aφ_i) over the interior rows.

  **N_A^h := ‖K^{1/2}J₀⁻¹P_int W^{1/2}‖₂ (top singular value; ARPACK on LU solves) ⇒ ‖∇u‖ ≤ N_A^h‖ρ‖_N on the discrete interior class.**

- The FORCE column (F·δ_*) is not included: add Φ_F (07) separately.
- ∇(Aφ) is taken by a centred FD in r (h = 10⁻⁶r, inside elements).
- W is numerically rank-deficient (min relative eigenvalue ~10⁻¹⁷). A 10⁻¹⁴ jitter is used. Those rows are invisible to N-data, which is correct but should be confirmed.
- **Status: IND (float Galerkin proxy).** Rigorous N_A needs an enclosure of J₀⁻¹ (certinv2-type) plus the Z₁^c defect.

### 4.2 Plumbing (`na309_plumbing.log`; coarse local ckpts, not production)

| ckpt | size | BC | N_A^h | next σ | ‖J₀⁻¹‖ (coeff) |
|---|---|---|---|---|---|
| r300.npz (R = 300) | 12,6,24,2 | DTN | **2.932·10³** | 1.154·10³ | 1.09·10⁶ |
| r300.npz | 12,6,24,2 | 0F | 1.154·10³ | 8.31·10² | 8.91·10⁵ |
| r300k4.npz | 12,6,24,4 | DTN | 3.003·10³ | 1.156·10³ | 1.09·10⁶ |
| r100.npz (R = 100) | 8,6,24,2 | DTN | 1.156·10³ | 7.41·10² | 4.45·10⁴ |

Comparison: 1/ν = 32.5 (the L_ext bound, 306 Lemma 2).

- **Reading (IND):** N_A^h is ~10²× the L_ext bound.
- DTN adds one direction above the 0F spectrum (2.9·10³ vs 1.15·10³; the 0F top equals the DTN second). This is plausibly the newly admitted m = 0 circulation, i.e. the lift/F₂ ↔ Γ channel. **Not verified.**
- Consequence for K0 (306 §4): the loop is c_{S₂}·N_A·‖ρ_h‖_N with N_A ~ 3·10³. A Z₁-small loop needs ‖ρ_h‖_N ≲ 10⁻⁴/c_{S₂}. That is far below θ_Ê ≈ 0.03 and the k = 0 symbol defect. **So both the Ê fix (row A) and an exact k = 0 row B are required, not optional**, unless production N_A is much smaller.
- The local checkpoints were not solved under a recorded convention (§1.4), and are under-resolved.

**Production run (OPEN, hand-off):**
- Command: `cd scripts/a309 && OMP_NUM_THREADS=8 GAL_BC_M0=DTN python3 na309.py /workspace/R300_orbit_23_14_128_8.npz --k 4`.
- GAL_R, GAL_RE and the DtN anchor are read from the npz meta.
- J₀ is (2·128+1)·n with n ≈ 277 (~7·10⁴); splu plus ~10–40 ARPACK iterations.
- Estimated memory and time: minutes to ~1 h (not measured at this size).

## 5. Ledger delta for item 2 (306 §3 table)

| piece | 306 | 309 |
|---|---|---|
| r_0F (m = 0 swirl) | OPEN | **DELETED** under DTN (Lemma 309-1); provenance condition §1.4 |
| r_DtN | OPEN (rcond tables) | tables **CLOSED (arb)**. Exact visible part **CLOSED, 1.2·10⁻⁹** (M = 603). **Production = symbol row: k = 0 defect enclosed and not small → OPEN** (switch to exact M ≥ 603 or `--rad`). Invisible part OPEN (orbit upstream amplitude) |
| r_Ê potential | OPEN | **θ_Ê ≤ 0.0334** at (50, 300). m = 0 PROVED zero. Arb per (k, m); k/r-sup IND; model IND. Booked in Z₁. Fix = row A for Ê |
| N_A | OPEN | **defined + script**; plumbing IND (~3·10³ at coarse R = 300); production OPEN |
| c₁ | 1.3424 (C¹, 0F) | **1.41259776637 (C², DTN), CLOSED**; K* 1.5175·10⁶ / 2.3658·10⁶ REDUCED |

## 6. Self-referee
- **S1.** Lemma 309-1 covers only the harmonic m = 0 mode. The vortical m = 0 trace goes through row B, so its accuracy is r_DtN's m = 0 row. The table in §2 does not isolate m = 0, and that row is not separately reported.
- **S2.** "Free edge = DtN test space" for Y_c at m = 0 is 260's "DtN proxy" reading. Row B constrains ω, not V, so the swirl trace is free in the test space. I accept the identification; a referee may ask for the m = 0 dual-norm with the actual row-B constraint.
- **S3.** The ε_vis bounds hold for traces in range(U_r) of the float SVD. They are not a bound on the full trace.
- **S4.** §3 assumes ρ_c = 50 and R = 300 from 105's ρ_c = 50 and orbit300's GAL_R. If the certified layout differs, read the table row.
- **S5.** §4 N_A^h is the frozen-mean k = 0 block. The k-coupled group-A operator (Schur over k ≠ 0) is a different number, and that difference is not computed.
- **Reproduce:**
  - `python3 m0check309.py`
  - `OMP_NUM_THREADS=1 python3 c1sweep309.py 0.4355`
  - `GAL_DTN_CACHE=<scratch> python3 dtn309_arb.py symbol 128 300 0 0.472` (and `PERMODE=0,1,4,16,64,128 …`; `… exact 603 300 0 0.472`)
  - `python3 etail309_arb.py 0.43 87`
  - `python3 na309.py <npz> --m0 DTN`

## Referee
**Verdict: ACCEPTED_WITH_NOTES** (item 2 REDUCED, not closed, as the doc says).
- Reruns all match: m0check309 (DTN rows on Γ log r 1.3e-21; 0F slot 1.000), c1sweep309 0.4355, etail309_arb 0.43 87, dtn309_arb symbol 128 300 k=0 (tables 4.33e-19 / 3.07e-16, ε_vis 6.94e-2, i.e. R·ε = 20.8). Lemma 309-1 is accepted. c₁ 1.41260 (C², DTN) is accepted via the c1_rerun log.
- **Key finding, confirmed:** production (M = 128 < 350) uses the symbol row-B, whose k = 0 defect is 2–8e-4 per mode and O(10¹) per unit visible trace. That is NOT a transparent row. Certify with `GAL_DTN=exact`, M ≥ 603, or carry |E| as a radius. The invisible part is OPEN.
- Ê reflection: θ_Ê ≤ 0.0334 is a 200-point r-grid and a 6-point k-grid (IND). **Inconsistency:** the computed Q(m = 1) decreases toward 0.027778 (k = 10⁴) while the quoted closed-form "limit" Q_∞ = 0.027789 lies ABOVE every computed value. Either the (1 + ρ_c^{−2m}) factor in Q_∞ is wrong, or Q is not monotone. Harmless at the 0.0334 level, but "monotone in k, confirms the limit" is not supported. Also, 105's R₂ ≈ ρ_c + 50 layout (θ ≈ 0.7) is unusable, which is a real warning. Row A for Ê is the fix.
- N_A ~3e3 is coarse float on unrecorded-convention checkpoints. It is not usable beyond motivating the conclusion that the row-A/exact-row-B fixes are required.
- Provenance (§1.4) is a real defect: ladder300.sh still sets 0F, `m0_edge` defaults to 0F, and meta does not record bc_m0. Until gal_newton writes meta['bc_m0'] and the consumers refuse a mismatch, "DTN everywhere" is an assertion.
- 15+ documents still carry the stale c₁/K* values (table §1.3). The sweeps downstream of K* (276/285/290/294/253) are owed.
