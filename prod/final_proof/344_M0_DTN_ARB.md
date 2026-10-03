# 344 — m = 0 band constants certified in arb for the DTN (free outer) edge

2026-10-02. This closes 316 §2 ("still owed"). The M0SC = 1.03 float estimate has been replaced by certified m = 0 inputs.

## 0. Verdict
**Band D gate with DTN-edge m = 0 inputs: x·y(120) = 1.6802 ≤ 2.0. PASSES.**
- x·y is at its maximum at K = 120 over K = 120…160.
- The scale margin is s = 1.1052 at 2.0 and 1.2544 at 2.5.
- The Dirichlet edge reproduces 1.3243 exactly.

Status: the m = 0 inputs are now CERTIFIED (arb) for the free edge. The m ≥ 1 cells, T/K and L1/L1p are unchanged from 286.

The 316 float estimate of 1.4049 was too optimistic. The rigorous ext N_U bound rises 24 %, not the 1.2 % that FD gave (§3).

## 1. Code (switch `EDGE=D|N`, default D, byte-identical D outputs)
- `scripts/arb244.py`
  - EDGE=N removes the mean term, setting `IlR = 0` instead of 1/log R. The test φ(R) is then free, so the H⁻¹ output norm is the plain L² of the flux function F, which vanishes for x > s₂. There is no P⊥.
  - The change enters the Galerkin Gram (`lam_main`) and V1, HSK and VL2.
  - Backup: `.bak_v69`.
- `scripts/arb259.py`
  - Uses `A.IlR` in the joint Gram, so k259 inherits the switch.
- `scripts/arb216_m0.py` (used by `arb258_ys.py`)
  - `Mt` drops `|iF2|²/log R` under EDGE=N.
- `scripts/a286/bound286.py`
  - Adds env `EDGE=N`, which swaps in the N1 grid below and the y_S grids `ys{3540,838}_cut5_N.json` from `YSDIR`.
  - The banner prints EDGE and M0SC.
  - Backup: `.bak_v68`.

The input side is edge-independent and unchanged: the covariance c₀ and the Lemma 239.1–3 checks. The x(c₀−σ₀) ≤ −0.4468 check is the same under N.

## 2. Certified values (scratchpad `d344/`)
All values are certified in arb. Each pair is D → N.

| | core D → N | ext D → N |
|---|---|---|
| N0 k=∞ (arb244) | 4.22980 → 4.22980 | 4.92542 → 4.92542 |
| N0 k-uniform (k275, K=120) | 4.23613 → 4.23613 | 4.95468 → 4.95468 |
| N1 grid k = 120 / 140 / 160 / 240 / 960 | 11.756/12.207/12.612/13.928/19.588 → **12.107/12.565/12.977/14.318/20.092** | 16.842/17.382/17.871/19.480/26.589 → **17.361/17.894/18.377/19.970/27.057** |
| N_U k-cover sup_{k≥120} (k259, model D, 1.01-cells to 3e4 + tail) | 4.2613 → **4.3558** (+2.2 %) | 6.9817 → **8.6893** (+24.5 %) |
| y_S grids (arb258_ys, 3540 dense + 838 points to 4.97e5) | ŷ_S(120) 0.2819 → **0.2885** | — |
| N_g (not needed under PAIR=sym) | k=∞ 6.682 → 6.834 | 8.658 → 8.735 |

The y_S grids are complete in this session's scratchpad (`log838N.txt`, `log3540N.txt`). **No pod job is needed.**

## 3. Why the ext N_U rises more than the FD estimate
The FD comparison in mid211 (OUT=N) gives about 1.2 % for the true constant. The certified upper bound rises 24.5 % because:
- The ext layout has a long constant-F region, 0 < x < log 20, inside log R = log 1000.
- Under D, the mean projection removes most of that region. Under N it stays in the bound.
- In particular, the TUS piece (through VL2: 38.5 → 48.7) grows.

This is a looseness of the rigorous bound, not a contradiction. It still clears the gate.

## 4. Commands
```
cd scripts; SP=<scratchpad>; O=$SP/d344; W="OM=0.4355 GSJ=$SP/d233/gs_D.json USJ=$SP/d225/us_3zone.json FARG=0.089 FARU=1.43 CUT=5"
EDGE=N LAY=core|ext NG=200 python3 arb244.py inf 120 140 160 240 960          # ~1.5 min
env $W EDGE=N LAY=core NB=100 ND=100 python3 k259.py 3.125 ; (ext: 3.12)      # ~2-3 min
env $W EDGE=N LAY=core NINF_N0=4.22980 NINF_NG=0 python3 k275.py 120           # (ext NINF_N0=4.92542)
EDGE=N CUT=5 python3 arb258_ys.py --file <k-file> $O/ys838_cut5_N.json   (and 3540)   # done; pod-scale if redone
env EDGE=N YSDIR=$O DDIR=1 DN0_CORE=4.23613 DN0_EXT=4.95468 DNU_CORE=$O/k259_core_N.txt DNU_EXT=$O/k259_ext_N.txt \
    D275C=$SP/d275 ARB=1 CERT=1 PAIR=sym python3 a286/bound286.py D $(seq 120 160)
```

## 5. Remaining
- The m ≥ 1 cells were not re-examined for the edge, consistent with 311's scope.
- `meta['bc_m0']` and the ladder300 re-solves are still open from 316 §4.
- Top notes in 316 and 286 should point here. 316's 1.4049 is superseded by **1.6802**.
