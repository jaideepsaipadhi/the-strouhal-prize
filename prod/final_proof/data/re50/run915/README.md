# Data of the interrupted run 915/916 (27–28 Dec 2026)

The flow (`orbit914b.tar.xz`, `inputs.tar.xz`) and the functionals (`mA`, `mF`) are final. The solutions `xA6`, `xF1`, `xD1`, `xE1`, `xA1` and the strips `cells_A5_r2605` are older versions; the final ones are in `../final/`. `python3 scripts/setup_data.py` unpacks everything (see [`REPRODUCE.md`](../../../REPRODUCE.md)).

By hand: `xz -d FILE.xz`, archives with `tar -xJf FILE.tar.xz`. The scripts in `scripts/a908/run915` and `scripts/a909/run916` read the files from `/tmp/w908`, `/tmp/w909`, `/tmp/w913`, `/tmp/w914`, `/tmp/w915` and `/tmp/w916`.

| file | what | state |
|---|---|---|
| `xA6.npz` | the 35 approximate solutions, harmonics 0–2, mesh to r = 2·10¹¹ | new; no guaranteed residual yet |
| `xF1.npz`, `xD1.npz`, `xE1.npz` | harmonics 3–5, 6–8, 9–11 | previous version (old functionals); have to be recomputed with `xA6` |
| `xA1.npz` | harmonics 0–2, previous version | superseded; the numbers in 917 (L⁴ norm 205, 1.87·10⁵) come from it |
| `mA.npz`, `mF.npz` | the 35 functionals as smooth splines, harmonics 0–2 and 3–5 | current |
| `orbit914b.tar.xz` | the orbit of 914 and its meshes | final |
| `inputs.tar.xz` | common meshes, wake in splines, weights, modes of 909, Gram matrix of the solutions | current |
| `cells_A5_r2605.tar.xz` | 321 strips of cells of condition (A), r > 2,605 (`/tmp/w916/A5`) | current |

Not here, because they are large and can be recomputed: the factors of the linear system for harmonics 0–2 (11 GB, about 17 minutes) and the tables of the geometry (1.9 GB, minutes).
