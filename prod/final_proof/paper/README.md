# The paper

`strouhal.pdf` is the complete proof, `strouhal.tex` and `sections/` the source. To build it: `latexmk -pdf strouhal.tex`.

Which program and which output belong to which statement (all paths below `../scripts/`):

| statement in the paper | documents | programs | output |
|---|---|---|---|
| Proposition 4.1 (residual of the flow) | 913, 914 | `a908/rig9.py`, `rg.c`, `geo914.py`, `far9.py`, `ends914.py`, `sum914.py` | `a908/run914/bounds914.txt` |
| second bound in Table 2 | 921 | `a921/flow_bound.py`, `upper.py`, `outside.py` | `a921/run/` |
| Proposition 4.2 (condition (A)) | 909, 916 | `a909/cell3.py`, `flowerr.py`, `formerr.py`, `mode8.py`, `osc8.py`, `osctail.py`, `tail17.py` | `a909/run916/` |
| the same, second program | 919 | `a919/cells2nd.py`, `count2.py` | `a919/run/` |
| Proposition 4.3 (the 35 solutions) | 915, 919 §6 | `a908/cert9.py` (solver), `rigc.py`, `rgc.c`, `far9t.py`, `sumR.py` | `a908/run915/final/`, `a908/run919/` |
| second bound in Table 3 | 921 | `a921/against_first/solutions.py`, `sum921.py` | `a921/run/` |
| Proposition 4.4 (explicit part, functionals) | 917 §3 | `a908/xn17.py`, `xsum17.py`, `xfar17.py`, `modes17.py`, `dya17.py`; check: `a922/check_explicit.py` | `a909/run917/n/`, `a922/run/` |
| Proposition 4.5 (quadratic forms) | 917 §4 | `a909/cellm.py`, `mform.py`, `w917.py`, `gfac17.py`, `barta6.py`, `hardy17.c` | `a909/run917/` |
| the same, second program | 920 | `a920/above1.py`, `aboveV.py`, `below1.py`, `belowV.py` | `a920/run/` |
| Proposition 4.6 (bounds of the flow) | 917 | `a909/oscb.py`, `sup17.py`, `dyu2.py`, `maj17.py`; `a922/farwake22.py`; check: `a922/check_flowbounds.py` | `a909/run917/osc/`, `a922/run/` |
| Lemmas 5.1, 5.2, 7.2 (tests) | 912, 922 | `a922/test_oseen.py`, `test_box.py` | `a922/run/` |
| Section 6 | 917, 922 | `a922/farwake22.py`, `sec6_arb.py` | `a922/run/farwake22.log`, `sec6_arb.log` |
| the numbers d_ζ, d′_ζ, C_H, ϱ₁, I₀ of Sections 7 and 8 | 922 | `a922/elementary.py` | `a922/run/elementary.log` |
| Proposition 8.1, Remark 8.2, Section 9 | 922 | `a922/last.py`, `last_arb.py` | `a922/run/last.log`, `last_arb.log` |
| Lemma 12.1 (test) | 909 | `a909/identity909.py` | |
| Section 12.5 (the field U♯), Section 13.7 (the functions j_i) | 922 §1 (6), (7), Lemma 4 | `a922/axis22.py`, `check_explicit.py` | `a922/run/axis22.log`, `check_explicit.log` |

The data (flow, solutions, functionals) are in `../data/re50/`.
