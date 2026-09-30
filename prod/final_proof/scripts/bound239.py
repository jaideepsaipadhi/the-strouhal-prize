"""bound239.py -- doc 239: bound226's x.y with k-UNIFORM (sup over k >= K) certified m = 0 constants from k239.py
(N_U: covering sup; N_g, N0: k = inf main + E(120)). Same T/K, y_S, x_S as bound226.  usage: python3 bound239.py"""
import importlib.util, os, io, contextlib
spec = importlib.util.spec_from_file_location('b', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bound211b.py'))
b = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(b)
# k239 output (LAY=core / ext, K = 120): sup_{k >= K'} N_U at K' in the table; N_g k-uniform for all k >= 120
SUPU = {'core': {120: 3.6698, 125: 3.6561, 130: 3.6427, 134: 3.6375, 140: 3.6243, 143: 3.6179, 150: 3.6019, 160: 3.5878, 200: 3.5244},
        'ext':  {120: 7.9859, 125: 7.9718, 130: 7.9580, 134: 7.9517, 140: 7.9383, 143: 7.9316, 150: 7.9154, 160: 7.9001, 200: 7.8353}}
Ngc, Nge = 6.1330, 8.0580
def sU(lay, K): return SUPU[lay][max(k for k in SUPU[lay] if k <= K)]   # sup over k >= K <= sup over k >= (largest table K' <= K)
print("  K    T/K     y_S    NUc     NUe     y<=     x<=     x.y  | bound226 (grid-point) x.y")
for i, K in enumerate(b.Kg):
    t = b.TK(K); y = b.yS[i] + t*(sU('core', K) + Ngc); x = 3e-11 + t*(sU('ext', K) + Nge)
    y0 = b.yS[i] + t*(3.47873 + 6.09633 + 8.2634*0.0044); x0 = 3e-11 + t*(7.82861 + 7.91979 + 8.2634*0.0167)
    print(f"{K:4d} {t:.5f} {b.yS[i]:.4f} {sU('core', K):.4f} {sU('ext', K):.4f} {y:.4f} {x:.4f} {x*y:.4f} | {x0*y0:.4f}")
