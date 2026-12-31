# Final data for Re = 50 (30 December 2026)

Unpack with `xz -d FILE.xz` and `tar -xJf small.tar.xz`. The run scripts expect the files in `/tmp/w915` and `/tmp/w917` (see `scripts/a908/run915/final/`, main script `rall5.sh`).

| file | what |
|---|---|
| `tA.npz.xz` | the 35 approximate solutions, harmonics 1 and 2, frequency changes and coefficients of the explicit part |
| `tF`, `tD`, `tE` | the same, harmonics 3–5, 6–8, 9–11 |
| `tZ` | the same, steady harmonic (104 angular intervals, cut off before r = 3.37·10¹⁰) |
| `explicit_wake.npz` | the explicit steady wake as data (923): coefficients of the functions ℓ_nj and of the potential part, and the same for its derivative T_0. For r > 199,297 the steady flow is this formula, and for r > 3.366·10¹⁰ the steady part of x_i is a_iT_0 |
| `small.tar.xz` | common mesh `rkR3.npy`; the explicit wake with the list of all potential tails `ws28.npz`, and these tails in splines `tails28.npz`; bounds of the flow on the cells (`f3_*`, `f2_*`); the table M of 917 §4 (`MXd2.npz`); the rotation O of 917, Lemma 3 (`rotG.npz`); the file with the explicit part T_0 alone (`e1.npz`) |

The flow itself and the 35 functionals are in `../run915/` (`orbit914b.tar.xz`, `inputs.tar.xz`, `mA.npz.xz`, `mF.npz.xz`). The files `xA6`, `xA1`, `xF1`, `xD1`, `xE1` there are older solutions and are not used any more.

The solutions belong together: a certificate needs all five files at once (`CERT=tA,tF,tD,tE,tZ` and `WAKE=ws28.npz`).
