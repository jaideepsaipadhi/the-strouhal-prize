from farwig_conv import *
import farwig_conv as F
for c in (0.5, 1.0, 2.0, 4.0):
    print("x=(L, %.1f sqrt L)" % c, " ".join("L=%g:%.3f" % (L, K(L, c*np.sqrt(L))) for L in (100, 1000, 10000)), flush=True)
# resolution check on axis L=1000
orig = F.polar_int
F.polar_int = lambda f, R: orig(f, R, nr=1000, nt=3200)
print("axis L=1000 fine grid:", "%.3f" % K(1000.0, 0.0))
