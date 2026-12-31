# Final data for Re = 50 (30 December 2026)

`python3 scripts/setup_data.py` unpacks everything into the places where the programs look for it and checks the checksums (see [`REPRODUCE.md`](../../../REPRODUCE.md)). By hand: `xz -d FILE.xz` and `tar -xJf FILE.tar.xz`; `scripts/LAYOUT.txt` lists where each file belongs.

| file | what |
|---|---|
| `tA.npz.xz` | the 35 approximate solutions, harmonics 1 and 2, frequency changes and coefficients of the explicit part |
| `tF`, `tD`, `tE` | the same, harmonics 3–5, 6–8, 9–11 |
| `tZ` | the same, steady harmonic (104 angular intervals, cut off before r = 3.37·10¹⁰) |
| `explicit_wake.npz` | the explicit steady wake as data (923): coefficients of the functions ℓ_nj and of the potential part, and the same for its derivative T_0. For r > 199,297 the steady flow is this formula, and for r > 3.366·10¹⁰ the steady part of x_i is a_iT_0 |
| `i_wake0.npz` | the localised part of the steady wake for r < 199,297 as a spline. Together with `../run915/orbit914b.tar.xz` and `inputs.tar.xz` (`i_b4`, `i_f5`) and `explicit_wake.npz` this is the complete definition of the approximate flow |
| `tan28_absorbed_104.npz.xz` | the same for the derivative T_0: its localised part for r < R_e as a spline. The steady part of x_i is the spline in `tZ` plus a_i times T_0 |
| `small.tar.xz` | common mesh `rkR3.npy`; the explicit wake with the list of all potential tails `ws28.npz`, and these tails in splines `tails28.npz`; bounds of the flow on the cells (`f3_*`, `f2_*`); the table M of 917 §4 (`MXd2.npz`); the rotation O of 917, Lemma 3 (`rotG.npz`); the file with the explicit part T_0 alone (`e1.npz`) |
| `explicit_part.tar.xz` | norms of the solutions on the radial ranges before and after the rotation (`Ga_*`, `Gb_*`), values of the second evaluation (`XG_*`), Gram matrices of the functionals (`M_*`), bound on the annulus beyond R_e (`An16`) |
| `states_A.tar.xz` | condition (A): state of the elimination after the stages 1 to 4 (the state after stage 5 is `scripts/a909/run916/S5.npz`) |
| `states_forms.tar.xz` | the six quadratic forms of 917 §4: state of the elimination after each of the five stages; the tables `MXd`, `W_xy`, `W_V28z` |

The flow itself and the 35 functionals are in `../run915/` (`orbit914b.tar.xz`, `inputs.tar.xz`, `mA.npz.xz`, `mF.npz.xz`). The files `xA6`, `xA1`, `xF1`, `xD1`, `xE1` there are older solutions and are not used any more.

The solutions belong together: a certificate needs all five files at once (`CERT=tA,tF,tD,tE,tZ` and `WAKE=ws28.npz`).
