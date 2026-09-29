"""Item 4: re-run everything on the Lambda-fixed code (Nt=48): Hopf point -> B4 bracket -> B2 sweep -> orbit."""
import subprocess, sys, numpy as np, hopfpt
Rec, Om, sig, t = hopfpt.hopf_point(64, 48, 100.0, 46.0, 46.8)
print("HOPF (Lambda-fixed, 64x48 R100): Re_c = %.5f  Omega = %.6f  St = %.6f  |Re lam| = %.1e  (%.0fs)" % (Rec, Om, Om/np.pi, sig, t), flush=True)
def run(cmd):
    print("\n$ " + cmd, flush=True); subprocess.run(cmd, shell=True)
run("python3 -u b4cert48.py %.4f %.4f 2>&1 | grep -v '^|J'" % (Rec - 0.06, Rec + 0.06))
run("sed -i 's/^Nr, Nt, Rn, Re, Om = 64, 48, 100.0, .*/Nr, Nt, Rn, Re, Om = 64, 48, 100.0, %.5f, %.6f/' b23sweep48.py && python3 -u b23sweep48.py" % (Rec, Om))
run("python3 -u corb.py 64 48 100 %.5f 3" % Rec)
