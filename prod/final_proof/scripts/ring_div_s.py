import mpmath as mp, sys
exec(open('ring_div.py').read().split('for s in')[0])
for s in (35.2, 35.5, 35.8, 36.2, 36.6, 36.8):
    vals = [(m, Adiv(m, mp.mpf(s))) for m in list(range(1, 400))]
    mm, mx = max(vals, key=lambda t: t[1])
    print(f"s = {s}: sup_(m<400) A_div = {float(mx):.4e} at m = {mm};  A_div(399) = {float(vals[-1][1]):.2e}  (ratio ~ poly(m)(s/37)^m -> 0)")
