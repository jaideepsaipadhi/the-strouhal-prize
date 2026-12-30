# Final data for Re = 50 (30 December 2026)

Unpack with `xz -d FILE.xz` and `tar -xJf small.tar.xz`. The run scripts expect the files in `/tmp/w915` and `/tmp/w917` (see `scripts/a908/run915/final/`).

| file | what |
|---|---|
| `yA0.npz.xz` | the 35 approximate solutions, harmonics 1 and 2, frequency changes and coefficients of the explicit part |
| `xF4`, `xD3`, `xE3` | the same, harmonics 3–5, 6–8, 9–11 |
| `yZ3c` | the same, steady harmonic (104 angular intervals, cut off before r = 3.37·10¹⁰) |
| `small.tar.xz` | common mesh `rkR3.npy`; bounds of the flow on the cells (`f3_*`, `f2_*`); the table M of 917 §4 (`MXd2.npz`); tails of the harmonics 1–3 (`tails.npz`); the rotation O of 917, Lemma 3 (`rotF.npz`); the file with the explicit part T_0 alone (`e1.npz`) |

The flow itself and the 35 functionals are in `../run915/` (`orbit914b.tar.xz`, `inputs.tar.xz`, `mA.npz.xz`, `mF.npz.xz`). The files `xA6`, `xA1`, `xF1`, `xD1`, `xE1` there are older solutions and are not used any more.

The solutions belong together: a certificate needs all five files at once (`CERT=yA0,xF4,xD3,xE3,yZ3c`).
