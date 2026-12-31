# How to repeat the computations for Re = 50

Everything the proof needs is in this folder: the flow, the 35 solutions, the functionals, all programs, and the logs of the runs that the paper quotes. This page says how to set it up, how to check it quickly, and how to repeat the large computations.

## 1. What you need

Linux, gcc, and Python with the packages in `scripts/requirements.txt`. The runs of the paper used gcc 13.3.0, Python 3.13.18, numpy 2.5.3, scipy 1.18.1 and python-flint 0.9.0 (FLINT 3.6.0) on two cores of an Intel Xeon at 2.3 GHz with AVX-512 and 8 GB of memory. The setup needs 3 GB of disk space, the large computations up to 10 GB.

The paths of the working folders are written in the programs: `/tmp/w908` to `/tmp/w923`, and `/home/claude/the-strouhal-prize` for the repository. The setup program fills the first ones. For the second one it makes a link to your copy, if nothing is there.

## 2. Set up and check

```
cd prod/final_proof/scripts
pip install -r requirements.txt
bash build.sh                  # compiles the C programs                              20 seconds
python3 setup_data.py          # unpacks data and run scripts, checks all checksums   20 seconds
python3 check_all.py           # repeats the short programs                            5 minutes
python3 check_all.py --long    # and three longer ones                                15 minutes
```

`check_all.py` compares what the programs print with the logs in the repository. It covers the last inequality, the total of the residual of the flow, the circles, the region far out, the sums for the solutions, and the constants of the functionals. `python3 check_all.py --list` shows which program belongs to which statement of the paper.

`build.sh` contains the compiler options. No C program of the proof uses `-ffast-math`, because this option would make the bounds for the rounding errors invalid.

On a processor without AVX-512 the last digits of some error bounds can differ from the logs, because the compiler then adds in another order.

## 3. The large computations

`bash reproduce.sh TARGET` runs them with all parameters and compares the result with the stored one. The times are those of the original runs on two cores. Run one target at a time: some need up to 6 GB of memory.

| target | statement in the paper | time | stored output |
|---|---|---|---|
| `geometry` | tables of the angular map, used by all the others | 10 minutes | none, 3.4 GB |
| `flow` | Proposition 4.1: residual of the flow | 25 minutes | `a908/run914/bounds914.txt`, `total914.txt` |
| `solutions` | Proposition 4.3: residuals of the 35 solutions | 3 hours | `a908/run915/final/`, `a908/run919/sumR.txt` |
| `norms` | Proposition 4.4: norms of the solutions | 15 minutes | `a909/run917/n/xsum_final.log` |
| `functionals` | Lemma 14.1 | 1 hour | `a909/run917/n/mod.log` |
| `flowbounds` | Proposition 4.6 | 1.5 hours | `data/re50/final/small.tar.xz` (`f3_*`, `f2_*`) |
| `conditionA` | Proposition 4.2: cells, elimination, errors of the functionals | 5 hours | `a909/run916/` |
| `laststeps` | the last step of (A) and of the six quadratic forms, from the stored states | 1 minute | `a909/run916/final_kappa0.02.log`, `a909/run917/*/final.log` |
| `weights` | the weights in the quadratic forms | 10 minutes | none |
| `forms` | Proposition 4.5: the six quadratic forms (needs `weights`) | 3 hours | `a909/run917/near2`, `boxa`, `boxb`, `xy`, `boxeta3`, `V` |

A part of `flow` or `solutions` is possible, for example `bash reproduce.sh flow 15` for the harmonics 15 to 17 (four minutes) or `bash reproduce.sh solutions 28-28` for one solution.

The elimination of (A) and of the forms can start from the stored state after any stage (`states_A.tar.xz`, `states_forms.tar.xz`).

**The second programs** (Section 15 of the paper) do not use the C programs above. They read the data that `setup_data.py` unpacks.

| check | commands, in the folder of the program |
|---|---|
| condition (A) | `a919`: `cells2nd.py mesh`, `cells2nd.py cells DIR p/P`, `cells2nd.py elim DIR` |
| the quadratic forms | `a920`: `above1.py "near:1.0,.5;boxa:1.0,.52;boxb:1.0,.65;far:1.0,.85,.75"`, `aboveV.py 1.0,.7`, `below1.py near,boxa,boxb,far` |
| dual norms of the residuals | `a921`: `against_first/dump_orbit.sh`, then `flow_bound.py`; `against_first/solutions.sh` for the solutions |
| the explicit part, the bounds of the flow | `a922`: `check_explicit.py`, `check_flowbounds.py` |

The first lines of each program explain its arguments.

## 4. What is not stored

These files are large, and the programs above make them again.

| what | size | made by |
|---|---|---|
| tables of the angular map | 3.4 GB | `a908/geotab.py`; the result is the same in every bit |
| tables of the weights (`W_near2`, `W_boxa`, `W_boxb`, `W_boxeta3`) | 0.2 GB | `a909/run917/mkW.sh`, `boxeta3.sh` |
| matrices of the single cells of (A) and of the forms | several GB, deleted after the elimination | `cells.sh`, `mrun.sh` |
| nodal values of the residual of the flow for the second bound | 4.7 GB | `a921/against_first/dump_orbit.sh` |
| strips of the second programs | 4.7 GB | `cells2nd.py`, `aboveV.py` |
| factors of the solvers | 2.2 GB | `a908/cert9.py`; they only serve to find the approximate solutions |

`scripts/working_files.tar.xz` contains 1,168 small files (programs, run scripts, logs and notes) of the working folders that are nowhere else in the repository. Most of them are earlier versions and tests. The proof does not need them.
