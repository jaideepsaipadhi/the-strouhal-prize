"""346: trace json reader with forward propagation r -> R0 (replaces the hard 'json R == R0' asserts of street312 / tail321).
A trace measured at r <= R0 (clean radius, e.g. r = 280, 340/343) is carried to the matching surface R0 by the model's own
homogeneous Oseen-mode diagonal, harmonic by harmonic (street312 envelope equation Yt' + (gam_k - 1/(4x)) Yt = 0):
    A_k(R0) = A_k(r) * exp(-gam_k (R0 - r)) * (R0/r)^{1/4},   gam_1 = json gamma (measured), gam_k = -Re lambda_k^+ (k >= 2, exact Oseen root;
    the json 'gamma' of k >= 2 is a placeholder 1.0 in the 343 files and is NOT used).  k = 0 is not in per_k (A0 is set separately).
Nonlinear (Q) forcing over [r, R0] is dropped: it is O(A1^2) relative and is booked as an IND remainder (|Delta A_k|/A_k ~ beta A1/gam,
see ASSEMBLY_JOINT.md sec.6).  r > R0 is refused (backward propagation amplifies).  numpy float => IND."""
import json, math, numpy as np
NU = 2/65
def load_trace(path, R0, verbose=True):
    tj = json.load(open(path)); r = float(tj.get('R_meas', tj['R'])); Om = float(tj['Omega']); D = float(tj['D'])
    assert r <= R0+1e-9, f"trace at r={r} > R0={R0}: backward propagation not allowed"
    lamp = lambda k: (1-np.sqrt(1+4j*NU*abs(k)*Om))/(2*NU)
    g1 = float([e for e in tj['per_k'] if int(e['k']) == 1][0]['gamma'])
    amp, fac = {}, {}
    for e in tj['per_k']:
        k = int(e['k']); g = abs(g1) if k == 1 else -lamp(k).real
        fac[k] = math.exp(-g*(R0-r))*(R0/r)**0.25 if r < R0 else 1.0; amp[k] = float(e['A'])*fac[k]
    if verbose and r < R0:
        print(f"[346 traceprop] trace at r={r:g} propagated to R0={R0:g}: " + " ".join(f"A{k} {float(e['A']):.4g}->{amp[k]:.4g}"
              for k, e in ((int(e['k']), e) for e in tj['per_k'])), flush=True)
    return dict(amp=amp, g1=g1, Om=Om, D=D, r=r, fac=fac)
if __name__ == '__main__':
    import sys; print(json.dumps(load_trace(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 300.0), indent=1, default=str))
