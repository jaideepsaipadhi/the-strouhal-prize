# 252 — The St / C_d window: where it enters, what the prize needs, the domain effect, revised window

Status summary: (1) CLOSED (inventory). (2) REDUCED: the far-field DtN deficit error is quantified, but the R=100/200 pair **cannot** be Richardson-extrapolated. The extrapolation gives implausible limits, so the pair is confounded. (3) PROPOSAL: edits are listed, not applied. The degree-14 final value is to be plugged in.

Units: radius 1, ν = 2/65 = 0.0307692, St = Ω/π, C_d = D.

## 1. Where the window and target St enter

| # | Location | What it says | Role |
|---|---|---|---|
| 1 | `00_THEOREM.md` l.26 | "Expected values, INDICATIVE … St ≈ 0.14 and C_d ≈ 1.3–1.5" | Not a window. Items 4 and 5 of the theorem state St*, C_d ∈ **certified enclosures** [Ω̄ ± r_Ω]/π and [D̄ ± r_D], whatever those turn out to be. |
| 2 | `scripts/gal/gal_checks.py` l.17 (docstring), l.38–39 `FF_ST=(0.1394,0.1397)`, `FF_DRAG=(1.362,1.367)`, l.533–534 defaults `--st-tol 5e-4`, `--drag-tol 1e-2`, l.415–427 `check_st_drag` | Default window = FreeFEM values **for its finite domain** (the docstring says so) | Check (e), which is informational |
| 3 | `scripts/gal/run_gal.sh` l.71 `CHECK_ARGS` | `--st-win 0.1375,0.1403 --st-tol 0 --drag-win 1.34,1.40 --drag-tol 0` (Williamson 0.2175−5.106/Re = 0.13895, ±1%) | Pod default |
| 4 | `scripts/gal/API.md` l.295 | Documents the FF defaults 0.1394–0.1397 / 1.362–1.367 | Documentation |
| 5 | `scripts/gal/gal_mms.py` l.32, API.md l.301 | `OMEGA = π·0.1395` | MMS manufactured problem only. Not a check, so no change is needed. |
| 6 | `02_LEAF_LEDGER.md` l.869 | "FAILS the gal_checks (e) window from 00_THEOREM (St [0.1395,0.1415], Cd [1.37,1.41])" | **Misattribution.** The string [0.1395, 0.1415] / [1.37, 1.41] appears in no file in the repo. It was a pod command-line override. 00_THEOREM contains no such window. Flag this for the ledger owner (not edited here). |
| 7 | Prize statement (Scott, "The Strouhal Prize", 16 Mar 2025) | Not stored in the repo. From the stored scoping notes: "a non-constant, periodic-in-time solution at the Reynolds numbers indicated", with u ∈ C² and p ∈ C¹ in space, C¹ in time. 00_THEOREM l.9 adds that Scott confirmed one Re suffices. | — |

**What the prize requires:** existence of one non-constant time-periodic classical solution at one Re in range.
- **No St range is required.** St is whatever the certified orbit has. It is reported, not constrained.
- **The window is therefore not a proof obligation.** Its only legitimate role is a branch sanity check: the right mode, the primary shedding orbit, and not a subharmonic or spurious orbit.
- **A failed (e) cannot invalidate a certificate, and a passed (e) cannot validate one.**

## 2. Domain effect

### 2a. Data

| Run | St | C_d | Remarks |
|---|---|---|---|
| R=100 (16,14)/(24,14) | 0.1405 | 1.391 | in-space residual ≤ 3.97e-2, angular tail 0.111 |
| R=200 deg-10 (19,10,48,16) | 0.14534 | 1.4557 | \|R\| 4.9e-11. strongres3 lower bound 0.104, k=1 dominated. 19 elements on [1,200] |
| R=200 deg-14 (19,14,48,16) | ≈0.1449 | ≈1.452 | \|R\| 0.06, NOT converged (**PENDING**) |
| FreeFEM, large domain | 0.1442 | 1.4645 | IND |
| Williamson parallel-shedding fits, Re=65 | 0.1390 (0.2175−5.106/Re); 0.1408 (−3.3265/Re+0.1816+1.6e-4 Re) | — | experiment |

The degree change 10→14 moves St by −4e-4 and C_d by −4e-3. Radial polynomial degree is therefore not the cause of the 3% gap. **Radial element count is not yet excluded:** R=200 has 19 elements on [1,200] against 16–24 on [1,100], so the wake elements are roughly twice as long. The decisive test in the ledger (≥32–38 elements at R=200) is still open.

### 2b. Deficit-induced DtN error

The DtN is exact for the Oseen operator linearised about U=1. Outside R, the true advecting velocity in the wake is 1 − u_d, where u_d is the Oseenlet deficit. With momentum deficit A = C_d (since ρU = 1):

u_d(x) = C_d / √(4πνx), with Gaussian half-width σ = √(2νx).

| R | u_d (C_d=1.391) | u_d (C_d=1.452) | σ | angular width σ/R | arc per mode, 2πR/97 (\|m\|≤48) |
|---|---|---|---|---|---|
| 100 | 0.224 | 0.234 | 2.48 | 0.0248 | 6.48 |
| 200 | 0.158 | 0.165 | 3.51 | 0.0175 | 12.95 |

- The neglected term (u_base − e₁)·∇ω′ + u′·∇ω_base has size O(u_d(R)) **inside the wake strip**. That is a 22–23% error in the advection speed at r=100 and 16% at r=200. The ratio is exactly √2, so the model error is ∝ R^{−1/2}.
- The wake strip at the cut is **narrower than one angular mode** at both radii: σ = 2.5 against 6.5 at R=100, and 3.5 against 13 at R=200. The deficit is therefore angularly unresolved at the outer boundary. This is consistent with the observed angular tail (|m|>48 = 0.111) dominating the residual. The DtN error and the truncation error at r=R are entangled.
- The sign of the effect on St is not derived. A slower true convection speed beyond R changes the phase of the feedback from the wake to the formation region. No sensitivity ∂St/∂(u_d) has been computed. That would require an adjoint or perturbed-DtN run (**POD**, below).

### 2c. Limit R→∞ from the pair (two-point, model-dependent)

Model St(R) = St∞ − c R^{−p}.

| Pair | p = 1/2 (deficit law) | p = 1 |
|---|---|---|
| St: R=100 vs R=200 deg-14 | St∞ = 0.1555 (c = 0.150) | 0.1493 |
| St: R=100 vs R=200 deg-10 | 0.1569 | 0.1501 |
| C_d: 1.391 vs 1.452 | 1.599 | 1.513 |

**Verdict: the extrapolation is not meaningful.** Five points support this.
1. The p = 1/2 limits (St 0.156, C_d 1.60) are about 8% above both FreeFEM (0.1442/1.4645) and the fits. The literature value is on the other side.
2. **[278, replaces the v56 point 2, per Referee 252 R14] Domain direction is not evidence either way.** The repo's own FreeFEM data move the same way as R=100→200: finite domain St 0.1394–0.1397 / C_d 1.362–1.367, large domain St 0.1442 / C_d 1.4645 (values as quoted in Referee 252 R14 from gal_checks/02; not re-derived in 278). So in this setup a larger domain *raises* St and C_d, and R=100→200 (0.1405→0.1449, 1.391→1.452) is *consistent with a domain effect*. The earlier claim "blockage raises St, so growth with R points to resolution" is withdrawn; the recalled Posdziech–Grundmann direction (not re-checked) evidently does not describe this far-field setup. Point 2 therefore gives no discrimination between domain and resolution; if anything it mildly favours domain. The split stays **OPEN** (point 3, POD test (i)).
3. The two runs differ in R, in radial element size in the wake, and in angular resolution per unit arc at the cut. This is the same "changed several things at once" confound as MACHINERY §43.
4. The fits favour R=100: 0.1405 sits between 0.1390 and 0.1408. FreeFEM favours R=200 (0.1442 against 0.1449). Neither reference is a converged 2-D benchmark at Re=65, so this settles nothing.
5. Honest bracket for the true 2-D value, not certified: **St ∈ [0.139, 0.146], C_d ∈ [1.38, 1.47].**

POD tests that would settle it (not run; each is well over 5 min):
- (i) R=200 with 38 elements, a fixed element size h on [1,100] identical to the R=100 run, and (19,14,48,16) otherwise. If St drops to about 0.1405, the gap is resolution. If it stays at about 0.145, it is domain.
- (ii) R=100 with the same h as (i) and M raised to 96, to test the unresolved wake at the cut.
- (iii) R=300 at the same h, which gives a third point, so the fit becomes testable.
- Run command template, per `POD_RUNBOOK.md`: `OMP_NUM_THREADS=1 CHECK_ARGS="--st-win 0.135,0.150 --st-tol 0 --drag-win 1.30,1.50 --drag-tol 0" bash run_gal.sh <size> <R> <elements>`. The exact positional arguments follow the runbook; check them there.

## 3. Revised window

Rationale:
- (e) is a branch check, not a proof check.
- It must accept every credible value of the primary orbit: the fits 0.139–0.141, FreeFEM 0.1442, R=100 0.1405, R=200 0.1449.
- It must reject the wrong branch:
  - a steady or decayed state, caught by (a) and (b) anyway;
  - the onset St ≈ 0.117 of the Re≈47 mode;
  - period doubling (St/2 ≈ 0.07);
  - a harmonic (≈ 0.28).
- 00_THEOREM already states C_d ≈ 1.3–1.5.

| Quantity | Current (pod override) | Proposed | Tolerance |
|---|---|---|---|
| St | [0.1395, 0.1415] ± 5e-4 | **[0.135, 0.150]** | 0 |
| C_d | [1.37, 1.41] ± 0.01 | **[1.30, 1.50]** | 0 |

Add a separate **INFO** row (non-failing): "St, C_d vs reference [0.1390, 0.1449] / [1.39, 1.465] — domain/resolution not settled (252 §2c)". The upper end is the **degree-14 final value, to be plugged in when it converges.**

### Exact edits (NOT applied)

**00_THEOREM.md l.26.** Replace it with:
> Expected values, INDICATIVE, not part of the theorem (the prize imposes no St range): St ∈ [0.139, 0.146] (R=100 orbit 0.1405; R=200 degree-14 orbit ⟨FINAL⟩; FreeFEM 0.1442; Williamson fits 0.139–0.141), C_d ∈ [1.38, 1.47]. The domain/resolution split of the R=100/200 gap is open (252). Items 4 and 5 are whatever the certificate encloses.

**gal_checks.py**
- l.17: replace "DEFAULTS (St 0.1394-0.1397, drag 1.362-1.367) are FreeFEM values for ITS finite domain…" with "DEFAULTS are a branch sanity window (252): St 0.135–0.150, C_d 1.30–1.50, tol 0; a failure means wrong branch, not wrong digits."
- l.38–39: `FF_ST = (0.135, 0.150)`, `FF_DRAG = (1.30, 1.50)`. Renaming them to `BRANCH_ST`/`BRANCH_DRAG` is optional; if renamed, update the uses at l.533–534.
- l.533–534: default `--st-tol 0.0`, `--drag-tol 0.0`.
- In `check_st_drag` (after l.427): add `rep.add("(e) St/Cd ref", "INFO", f"St {St:.5f} vs ref [0.1390, <deg14 St>], C_d {D:.4f} vs [1.39, <deg14 Cd>]")`. A new `--st-ref`/`--drag-ref` argument pair is optional.

**run_gal.sh l.71.** `CHECK_ARGS="${CHECK_ARGS:---st-win 0.135,0.150 --st-tol 0 --drag-win 1.30,1.50 --drag-tol 0}"`. Change the comment to "branch sanity window, see 252; Williamson fits 0.139/0.141, R=100 0.1405, R=200 <deg14>".

**API.md l.295.** Update the numbers to match.

**Pod command lines.** Drop the `--st-win 0.1395,0.1415 --drag-win 1.37,1.41` override.

**02_LEAF_LEDGER l.869** (for the ledger owner). Change "from 00_THEOREM" to "from a pod CHECK_ARGS override". Under the new window, both orbits pass.

## 4. Side flag (outside this task, verify)

The group-A far-wake constants are computed with `PPL_D = 1.3635` (common context). Every orbit gives C_d between 1.391 and 1.456, which is 2–7% higher. The Oseenlet amplitude A = D enters group-A through the deficit profile. Unless the certified A-constants use an interval for D that contains the certified D̄ ± r_D, they must be re-run at the final D̄. This is **OPEN**: check 195/198 to see how D enters.

## Referee section
(empty — awaiting referee)

## Referee 250/251/252
Hostile pass, Sept 30. Checks are by hand and with one-line floats (IND). This section is appended identically to 250, 251 and 252.

**250**
| item | verdict |
|---|---|
| R1 Kato, complex case | **Agree, CLOSED.** Re(ω̄·iΩkω) = 0. The identity Re(ω̄Lω)/\|ω\| = L\|ω\| + ν\|∇ω\|²_⊥/\|ω\| has the correct sign. |
| R2 Lemma M″ | **Agree as a lemma.** g − κ⁻¹g′ = σ, ∫g = ∫σ, and LB ≥ σ each check. B depends on x only, so Ū·∇B = Ū_xB′. No sign on Ū_y is needed. **The hypothesis inf_D Ū_x ≥ 0.834 is not "IND via the w_A row".** It needs sup_D\|w_A\| ≤ ~0.011 on ALL of D, including U = {r>R₀, x<R₀}. 251 §2.3 marks a_U = sup_U\|w_A\| **OPEN**. So M″'s hypothesis is REDUCED to an OPEN item. Downgrade row 2 to "CLOSED as a lemma; hypothesis OPEN on U". |
| R3 Prop U | Agree, conditional as stated. |
| R4 Negative finding §5 | **The reason given is wrong.** It bounds w·∇d by \|w\|·\|∇d\| and so loses the sign of w₁. Exactly: −w·∇d = w₁t − w₂y/r with t = d/r and \|y/r\| ≤ √(2t). The bracket is therefore ≥ (a − \|w₁\|)t − \|w₂\|√(2t) + ν/r. The condition becomes **r·w₂² ≤ 2ν(a − sup\|w₁\|)**, not \|w\|²r ≤ 2aν. In the wake, w₁ ≈ −ε (0.155) and r\|w₂\| ≲ 0.38 (Oseen; 251 C2). At β′ = 8, a = 0.508 and the right side is 2.1e-2. The left side is 7.2e-4 (Oseen) and 4.8e-3 (with 251's bootstrap r\|w_{A,2}\| ≤ 0.6). **The drift does NOT obstruct the global e^{−β′(r−x)} barrier.** That barrier would give \|ω\|² ≲ e^{−β′νη²} with β′ν = 0.246 > β_H = ⅛, which is the Gaussian η-decay that §6 calls unreachable. The **real** obstruction is the one in 251 §2.2: the data on r = R must satisfy \|ω\| ≤ Ce^{−β′(R−x)}, i.e. e^{−β′·2R} at θ = π, and the NK ball cannot certify that. Rewrite §5 and §6 accordingly. Row 5 becomes "NEGATIVE for the stated reason: retracted. Obstruction = boundary trace (OPEN)." A trace-localised variant (exponential barrier on a wake sector, with the polynomial barrier of 251 outside) is worth one line. It is not done. |
| R5 k=1 factor | Numbers reproduce: 2.832/0.834 = 3.396, +0.085 gives **3.48**, and 1.112/0.834 + 0.085 gives **1.42**. The finding that "0.27" in 242 is inconsistent stands. |

**251**
| item | verdict |
|---|---|
| R6 Constant | 2.83·5.766·√32.5 = **93.03**, not 93.95 (a 1% slip). Both instances still reproduce: **0.043 / 0.082**. |
| R7 C_cac = 7.234 | Reproduces. Agree (PROVED modulo the standard absorption). |
| R8 BOOKKEEPING (§1.5): **ANSWERED.** | Group A's k=0 data include the Reynolds forcing. A_ROUND4 l.1093 has (Y_A) with g = Σω_{−j}u_j^⊥ and q = Σu_j·∇ω_{−j}, and "row G_k must be added". ROUTE_B_MATH l.7 (Lemma A) and B_ROUTE l.20 say "k=0 block fed only by the Reynolds stress". ASM_T2REG l.81 confirms reading G (F_ext = Reynolds stress in ‖F‖_Y). **So the first alternative holds: N0 ≥ Γ·‖q‖, which is O(A₁²), NOT residual-sized.** Consequences: (i) 243 §3 / R6 "N0 ~ 2e-5" is **withdrawn**. (ii) σ_R is not double-counted: it enters H2 as the local source, while N0 enters through the similarity rows. **But both are now O(A₁²).** Lemma G ≈ 93√(G·σ) then scales like A₁², not √(residual·A₁²). (iii) The 232 target ∇w_A ≲ 1e-2 on r ≥ 200 is **not reachable by this route**, unless it is split as w_A = w_R (explicit Reynolds response, computed/quadrature) + w_res (residual-sized). **Recommendation:** subtract an explicit Oseen response to −curl⟨u′·∇u′⟩ built from x̄ and put only the remainder in Theorem A. This is the same structure as the Oseenlet split. **Status: OPEN → REDUCED to the split.** |
| R9 Collar splice | Agree, CLOSED as a lemma. It needs the one-sided rows on U, which are OPEN. |
| R10 Barrier on U (p ≤ ν/2) | The s = 0 line check holds: only ν/(2r)·(something) survives, and p = 0.012 fails in the table, consistent with ν/2 = 0.0154 minus the drift terms. The grid is IND; the minimum at s = 0.005 needs an s ∈ [0, 5e-3] refinement. The script's s-grid starts at 0, so this is covered. Agree, CLOSED (lemma), margin IND. |
| R11 K∗(ω_A1_D) on U | Agree, OPEN. |

**252**
| item | verdict |
|---|---|
| R12 Inventory | Verified: 00_THEOREM l.26 is indicative only; FF_ST/FF_DRAG at gal_checks l.38/533; run_gal.sh l.71 = 0.1375–0.1403 / 1.34–1.40. The ledger l.869 misattribution stands. |
| R13 Prize | Agree: no St range is required, and (e) is a branch check only. |
| R14 Domain direction (§2c point 2) | **Contradicted by the repo's own FreeFEM data.** The finite-domain FreeFEM gives St 0.1394–0.1397 / C_d 1.362–1.367 (gal_checks). The large-domain FreeFEM gives 0.1442 / 1.4645. The larger domain gives larger St and C_d there too, the same direction as R=100→200. Point 2 is therefore not evidence for resolution over domain. Remove it or reverse it. The pair is still confounded (point 3 stands). |
| R15 Confounding | Agree. The degree-14 run shows that degree moves St by only 4e-4. It fixes the element count at 19 on [1,200], so wake element length stays ~2× that of R=100. **It does not address element density.** POD test (i) is the right one. |
| R16 Window | Agree: [0.135, 0.150] / [1.30, 1.50], tol 0, plus an INFO row. |
| R17 Side flag D | **CONFIRMED, and sharper.** agrp_r8c l.41 uses `arb(_D)`, a point value, not an interval. 1.3635 is the **small-domain FreeFEM drag** (window 1.362–1.367). All orbits give 1.391–1.456 (+2–7%). A = D/√(4πν) scales linearly. Every group-A constant is at the wrong D and is not enclosure-valid. **Required:** set PPL_D to the certified interval [D̄ ± r_D], run as an arb ball, and re-run agrp_*. **OPEN (blocking for group-A numbers).** |
