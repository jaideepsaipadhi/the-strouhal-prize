# The paper

`strouhal.pdf` is the complete proof, `strouhal.tex` and `sections/` the source. To build it: `latexmk -pdf strouhal.tex`.

How to set up the programs and repeat the computations: [`../REPRODUCE.md`](../REPRODUCE.md). The short programs of the table run with `python3 ../scripts/check_all.py`, the large ones with `bash ../scripts/reproduce.sh`.

Which program and which output belong to which statement (all paths below `../scripts/`; the first lines of each program say how it is called):

| statement in the paper | documents | programs | output |
|---|---|---|---|
| Proposition 4.1 (residual of the flow), Lemmas 10.1–10.4 | 913, 914 | `a908/rig9.py`, `rg.c`, `geo914.py`, `ends914.py`, `sum914.py` | `a908/run914/bounds914.txt` |
| the circles, Lemma 10.5 | 923 §3 | `a923/join0.py`, `joink.py`, `circles.py` | `a923/run/join0.log`, `joink.log`, `circles.log` |
| the wake beyond R⁽⁰⁾, Lemma 10.6 | 914, 923 | `a923/farres.py`, `wakearb.py`, `store_wake.py` | `a923/run/farres.log` |
| the table of Section 10 | 923 §4 | `a923/total923.py` | `a923/run/total.log` |
| Proposition 4.2 (condition (A)), Lemmas 12.1–12.6, 12.9–12.12 | 909, 916 | `a909/cell3.py`, `flowerr.py`, `formerr.py`, `mode8.py`, `osc8.py`, `osctail.py`; `a923/nodes.py` | `a909/run916/` (last step with κ = 0.02: `final_kappa0.02.log`), `a923/run/nodes.log` |
| the region r > R_∞, Lemmas 12.7, 12.8, 13.3, 13.4 | 909, 916, 917 | `a923/rinf.py`, `wakearb.py` | `a923/run/rinf.log` |
| the flow in the multiplier, Lemma 12.13 | 922 §1 (7) | `a923/axis.py`, `usharp.py`, `geo923.py` | `a923/run/axis.log`, `usharp.log` |
| two versions of the far wake, Lemma 12.14 | 919 §8 | `a923/twoflows923.py` | `a923/run/twoflows.log` |
| Proposition 4.3 (the 35 solutions), Section 11 | 915, 919 §6, 923 §3 | `a908/cert9.py` (solver), `rigc.py`, `rgc.c`, `sumR.py`; `a923/join0.py` (with T₀), `joinx.py`, `axisL.py`, `wakeprod.py` | `a908/run915/final/`, `a908/run919/`; `a923/run/joinT.log`, `joinx.log`, `axisL.log`, `wakeprod.log` |
| Proposition 4.4 (explicit part, functionals), Lemmas 14.1, 14.2 | 917 §3 | `a908/xn17.py`, `xsum17.py`, `modes17.py`; `a923/explicit_far.py`, `gradX.py`, `axisL.py` | `a909/run917/n/`; `a923/run/explicit_far.log`, `gradX.log`, `axisL.log` |
| Proposition 4.5 (quadratic forms), Lemmas 13.1, 13.2, 13.5 | 917 §4 | `a909/cellm.py`, `mform.py`, `w917.py`, `gfac17.py`, `barta6.py`, `hardy17.c` | `a909/run917/` |
| Proposition 4.6 (bounds of the flow) | 917 | `a909/oscb.py`, `sup17.py`, `dyu2.py`; `a923/first.py` | `a909/run917/osc/`, `a922/run/dyu2_far.log`, `a923/run/first.log` |
| the bounds (6.1) | 922 | `a923/r2.py`, `wakearb.py` | `a923/run/r2.log` |
| the numbers in Section 6 and in Lemma 7.2 | 917, 922 | `a922/sec6_arb.py` | `a922/run/sec6_arb.log` |
| the numbers d_ζ, d′_ζ, C_H, ϱ₁, I₀ of Sections 7 and 8 | 922 | `a922/elementary.py` | `a922/run/elementary.log` |
| Proposition 8.1, Lemma 8.2, Section 9 | 922 | `a922/last_arb.py`; check: `last.py` | `a922/run/last_arb.log`, `last.log` |

The checks of Section 15:

| check | documents | programs | output |
|---|---|---|---|
| values of the flow and of the solutions, residuals at single points | 919 §7 | `a919/flow2.py`, `check_flow2.py`, `check_residual.py` | `a919/run/` |
| second bound of the dual norms | 921 | `a921/flow_bound.py`, `upper.py`, `outside.py`, `against_first/` | `a921/run/` |
| condition (A), second program | 919 | `a919/cells2nd.py`, `count2.py` | `a919/run/` |
| the quadratic forms, second program | 920 | `a920/above1.py`, `aboveV.py`, `below1.py`, `belowV.py` | `a920/run/` |
| the explicit part and the functionals | 922 §5 | `a922/check_explicit.py` | `a922/run/check_explicit.log` |
| the bounds of the flow | 922 §5 | `a922/check_flowbounds.py` | `a922/run/check_flowbounds.log` |
| Lemmas 5.1, 5.2, 7.2 (tests) | 922 §5 | `a922/test_oseen.py`, `test_box.py` | `a922/run/` |
| Lemma 12.1 (test) | 909 | `a909/identity909.py` | |

The data (flow, solutions, functionals) are in `../data/re50/run915/` and `../data/re50/final/`.
