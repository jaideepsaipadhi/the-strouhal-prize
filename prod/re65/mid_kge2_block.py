# mid_kge2_block.py -- BLOCK majorant for C_grad over all integer k in [k1,k2] (see mid_kge2_BLOCK.md).
# Runs the unmodified mid_k0Fi_cert.py arithmetic with the k-dependent parameters replaced by
# block-worst values: b, delta, pref from k1 (smallest; they enter decreasingly), kappa', |beta| from k2 (largest).
# kappa = k*Omega is the only k/Omega dependence: the block covers kappa in [k1*OM_LO, k2*OM_HI] (env, default 0.38249).
# usage: python3 mid_kge2_block.py float k1 k2 [NC NL]   (float preview)
#        python3 mid_kge2_block.py iv    k1 k2 [NC NL]   (mpmath.iv, rigorous)
import sys, io, contextlib, re
mode, k1, k2 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
NC = sys.argv[4] if len(sys.argv) > 4 else '3000'; NL = sys.argv[5] if len(sys.argv) > 5 else '300'
src = open('/root/cyl/prod/mid_k0Fi_cert.py').read()
anchor = "mb = sq(modw)                     # |beta|\n"
assert src.count(anchor) == 1 and src.count("Om = C('0.38249'); k = 1") == 1
import os
OL = os.environ.get('OM_LO', '0.38249'); OH = os.environ.get('OM_HI', '0.38249')
def params(kk, om):
    return ("Y = %d * C('" + om + "') / nu; modw = sq(X * X + Y * Y); b = sq((modw + X) / 2); im = Y / (2 * b);"
            " dl = b - a; kp = sq(dl * dl + im * im); mb = sq(modw)\n") % kk
inj = anchor + params(k2, OH) + "kp2 = kp; mb2 = mb\n" + params(k1, OL) + "kp = kp2; mb = mb2\n"
s = src.replace(anchor, inj)
argv = ['x'] + (['float'] if mode == 'float' else ['iv']) + [NC, NL]
out = io.StringIO(); sys.argv = argv
with contextlib.redirect_stdout(out): exec(compile(s, 'cert', 'exec'), {'__name__': '__main__'})
o = out.getvalue()
c = re.search(r"C_grad\(k=\+-1\) upper over L<6e4 = (\S+)", o).group(1)
m = re.search(r"M1 upper = (\S+)", o).group(1)
tb = re.search(r"tail B \(L>6e4\) <= (\S+)", o).group(1)
ta = re.search(r"tail A.*<= (\S+)", o).group(1)
print("block k[%d,%d] Om[%s,%s] %s: C_grad<=%s  M1<=%s  tailB<=%s tailA<=%s" % (k1, k2, OL, OH, mode, c, m, tb, ta), flush=True)
