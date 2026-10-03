# 278 — Housekeeping (v60): loop inputs from r8c, C_d range, 252 §2c pt 2, 270 labels + QT-free

Backups: `*.bak_v60` next to each edited file. 02_LEAF_LEDGER.md, REFEREE_LOG.md not edited. 00_THEOREM.md **not edited** (see §2).

## 1. arb206_loop reads T̃, C_L̃, ‖Z‖ from r8c (Referee 253 R3)
Files: `scripts/arb206_loop.py`, scratchpad `a253/arb206_loop_Dint.py` (the D-interval variant; only a253 variant that exists). Same patch in both; logic = 267 `loop.py` (env LP_*), plus a direct r8c path, and **no hard-coded fallback**.
```diff
-import os, sympy as sp
+import os, sys, sympy as sp
-T = arb('1.675108'); CL = arb('1.42005'); Zn = arb('0.99998')
+# [278] env LP_T/LP_CL/LP_Z (as 267 loop.py), else R8C_CFG="lam0 R" runs re65/agrp_r8c_Dint.py at the same
+# PPL_D and parses its C2 line (||T~||_w, ||Z||_w, C_L~^w), each rounded UP by 1e-6. Neither set -> exit.
+_T, _CL, _Z, _src = _r8c_TCLZ()
+T = arb(_T); CL = arb(_CL); Zn = arb(_Z)
+print('[278] T~ ... C_L~ ... ||Z|| ... (source: ...)')
```
py_compile: OK (both). No-input run exits with a message (rc 1) — intended.

r8c (0.98, 7), PPL_D = 1.36,1.47, 3.8 s: ‖T̃‖_w ≤ 1.675122, ‖Z‖_w ≤ 0.999998, C_L̃^w ≤ 1.35150, g ≥ 0.96642.

Reruns (arb; R8_G 0.96642, R8_A 0.60573, R8_C from 253 sweep2 with CFG "0.98 7"):
| D | T̃ / C_L̃ / Z | source | loop upper |
|---|---|---|---|
| [1.36, 1.47] | 1.675123 / **1.42005** / 1.0 | env (253 R3 inputs) | **0.940789** (253 R3: 0.941016; ≤ 0.941 reproduced) |
| [1.36, 1.47] | 1.675123 / 1.351501 / 1.0 | env | 0.927836 |
| [1.36, 1.47] | 1.675123 / 1.351501 / 0.999999 | R8C_CFG (sweep2.sh) | **0.927836** |
| 1.47 | 1.675123 / 1.351501 / 0.999999 | R8C_CFG | 0.925316 |

- The 0.941 of 253 used the old hard-coded C_L̃ 1.42005, which is an over-estimate of r8c's 1.35150 (safe direction). With all three inputs now from r8c, the loop is **≤ 0.9279** on the D interval. 0.941 remains a valid (looser) upper bound.
- 0.940789 vs 0.941016: small difference in R8_C (253 R3's exact C vector not recorded); both < 0.941.
- Status: loop at (0.98, 7), D ∈ [1.36, 1.47]: **CLOSED (arb) given the r8c inputs**; R3 defect removed. The R = 7 downstream items stay as in 253/270.
- Commands: `cd scratchpad/a253; R8C_CFG="0.98 7" CFG="0.98 7" bash sweep2.sh "1.36,1.47"`; point-D: `PPL_D=1.47 R8C_CFG="0.98 7" R8_G=0.96642 R8_A=0.60573 R8_C="3.999 6.293 5.1708 14.369" python3 scripts/arb206_loop.py`.

## 2. C_d range: 00_THEOREM vs gal_checks
00_THEOREM (l.26) already says C_d ∈ [1.38, 1.47] (= 252 §2c pt 5). The mismatch was gal_checks. Aligned gal_checks to 00_THEOREM (INFO row, non-failing):
```diff
-... C_d {Ds} vs [1.39, <deg14 Cd>] (domain/resolution not settled, 252 2c)")
+... C_d {Ds} vs [1.38, 1.47] (indicative, = 00_THEOREM; D-interval [1.36,1.47]; domain/resolution not settled, 252 2c)")
```
py_compile OK. Choice: [1.38, 1.47] kept because it is the doc-wide bracket (252 pt 5, 00_THEOREM) and lies inside the certified-chain D interval [1.36, 1.47]. The St side (`<deg14 St>` placeholder) untouched.

## 3. 252 §2c point 2 (Referee 252 R14)
```diff
-2. Domain effects ... normally run the other way. Finite-domain blockage raises St and C_d ... That fits better
-   with resolution changing between the two runs than with a far-field error.
+2. [278] Domain direction is not evidence either way. The repo's own FreeFEM data move the same way as
+   R=100→200: finite domain St 0.1394–0.1397 / C_d 1.362–1.367, large domain 0.1442 / 1.4645 (as quoted in
+   Referee 252 R14; not re-derived in 278). A larger domain raises St and C_d here, so R=100→200 is consistent
+   with a domain effect. The blockage argument is withdrawn (Posdziech–Grundmann direction not re-checked,
+   evidently not this setup). No discrimination; if anything mildly favours domain. Split stays OPEN (pt 3, POD (i)).
```
Caveat: the FreeFEM small-domain numbers were not found verbatim in gal_checks.py (only FF_WALL and a window there); they are taken from the referee's citation.

## 4. 270 relabel + QT-free numbers (Referee 269/270)
- 7 occurrences of "directed float" in the body → **"float with monotone enclosures, not rigorous"**; the §0 arithmetic line now states the IEEE round-to-nearest caveat. Referee section left verbatim.
- New §2.3 (QT = 0, `agrp_unified.py`, ≈ 6 s each, reruns 278):

| R₀ | D | b0_A | loop QT=0 | QT=1 |
|---|---|---|---|---|
| 200 | 1.36 / 1.47 | 21.42 / 28.97 | **0.695 / 1.246** | 0.662 / 1.197 |
| 250 | 1.36 / 1.47 | 15.20 / 17.99 | **0.319 / 0.455** | 0.301 / 0.430 |
| 300 | 1.36 / 1.47 | 12.89 / 14.21 | **0.197 / 0.259** | 0.185 / 0.244 |
| 250 ×1.5 / ×2 rows | 1.47 | — | 0.759 / 2.165 | 0.728 / 2.121 |
| 300 ×2 rows | 1.47 | — | **0.572** | 0.551 |

Matches the referee's QT-free values (1.246, 0.455, 0.259, 0.572, 0.759, 28.97). §5 summary rows now quote QT-free alongside.
- **Not fixed (flag):** 270's R₀ 200 row-factor thresholds (×0.875 at D 1.452, ×0.805 on the interval) and §2.1 are still QT-conditional; QT-free thresholds would be a little tighter. Not recomputed here.

## Status
| item | status |
|---|---|
| loop R3 (inputs from r8c) | **CLOSED (arb)** given r8c; ≤ 0.9279 (D interval); 0.941 reproduced with old C_L̃ |
| C_d range consistency | **CLOSED** (gal_checks → [1.38, 1.47]) |
| 252 §2c pt 2 | **fixed**; domain/resolution split **OPEN** |
| 270 labels / QT-free | **fixed**; R₀ 250/300 conclusions survive QT=0; R₀ 200 OPEN; row thresholds QT-conditional (flag) |

## Referee 278 (hostile; diffs vs .bak_v60, py_compile, rerun)
- Diffs: arb206_loop.py and a253/arb206_loop_Dint.py — exactly the documented patch; hard-coded T/CL/Z removed; no fallback ✓. gal_checks.py — one INFO string ✓. 252 §2c pt 2 replaced as quoted ✓. 270: "directed float" now only in the Referee section (3 hits, l.183–192) ✓. py_compile OK (all three scripts).
- Rerun (R8C_CFG "0.98 7"): point D 1.47 → **0.925316** ✓; sweep2 D ∈ [1.36,1.47] → **0.927836** ✓ (each < 1 min).
- Nits: (a) the script still prints a "[r8b hard-coded]" loop (0.904/0.907) — lower and stale; label it or delete, or a reader will quote it. (b) scripts/arb206_loop.py rejects PPL_D="1.36,1.47" (arb parse error); only the a253 variant takes intervals — say so in §1. (c) +1e-6 round-up assumes r8c prints ≥ 6 decimals rounded-to-nearest; OK for the present C2 line. (d) 252 pt 2 FreeFEM numbers are referee-cited, not verified (278 says so).
- 105/250/271 .bak_v60 exist with differing bodies — not 278's edits (other agents); not attributed here.
Verdict: CLOSED as stated; the 0.941 → 0.9279 statement is correct given r8c inputs.
