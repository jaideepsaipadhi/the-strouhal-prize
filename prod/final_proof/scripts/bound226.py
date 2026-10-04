"""bound226.py -- doc 226: 211's x.y on the band K >= 120 with the arb226 (rigorous, 0F m = 0) remainder constants.
y(K) <= y_S(K) + (T/K)(NU_c + Ng_c),  x(K) <= x_S + (T/K)(NU_e + Ng_e);  T/K from bound211b (209 Step 1_w).
Ng: k-uniform value = main part at k = inf (c_g(k) <= c_g(inf), checked on the grid) + E_g(120);  NU: value at k = 120
(NU bound decreasing on the computed grid).  y_S: bound211b column (arb 0.25303 at K = 120, Omega_lo).  usage: python3 bound226.py"""
import importlib.util, os, io, contextlib
spec = importlib.util.spec_from_file_location('b', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bound211b.py'))
b = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(b)
gf = 8.2634
NUc, Ngc = 3.47873, 6.09633 + gf*0.00440          # arb226 core: NU(120); Ng main(inf) + g_f E0(120)
NUe, Nge = 7.82861, 7.91979 + gf*0.01670          # arb226 ext
xS = 3e-11                                        # 210 (FLOAT)
print(f"constants: core NU {NUc:.4f} Ng {Ngc:.4f} | ext NU {NUe:.4f} Ng {Nge:.4f}")
print("  K    T/K     y_S      y<=     x<=     x.y   | 211 (FD) x.y")
for i, K in enumerate(b.Kg):
    t = b.TK(K); y = b.yS[i] + t*(NUc + Ngc); x = xS + t*(NUe + Nge)
    y1 = b.yS[i] + t*(b.NUc + b.Ngc); x1 = xS + t*(b.NUe + b.Nge)
    print(f"{K:4d} {t:.5f} {b.yS[i]:.4f} {y:.4f} {x:.4f} {x*y:.4f}  | {x1*y1:.4f}")
t = b.TK(120)
for tgt in (2.0, 2.5):
    s = 1.0
    while (b.yS[0] + t*s*(NUc + Ngc))*(t*s*(NUe + Nge)) < tgt: s += 0.001
    print(f"K=120: x.y reaches {tgt} when all four certified constants are scaled by {s:.3f}")
