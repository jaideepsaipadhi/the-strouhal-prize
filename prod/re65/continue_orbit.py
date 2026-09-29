"""STAGE C CONTINUATION -- walk the periodic branch from just above Re_c up to the target.

WHY CONTINUATION IS REQUIRED, not optional. The Hopf normal form is ordered only while
        eps << 1/(||A||_0 C_BS) = 1/(61.9 x 2.81) = 5.7e-3
(both constants PROVED: §15.1 and §14). At R = 50 the amplitude is ~0.118, about 21x outside that radius,
so no seed built from the expansion can land in Newton's basin at the target. MEASURED corroboration: the
O(eps^2) mean-flow correction the plain seed omits is 173x LARGER than the k=1 term it keeps.

WHAT EACH STEP NEEDS. Only the target Re -- the orbit's k=0 harmonic is an unknown, so the previous orbit
on the branch is a complete seed and no steady state has to be recomputed per step (RETARGET does this).

STEP CONTROL. Adaptive: on a converged step the size grows by GROW, on a refusal it halves. run_orbit
REFUSES to save a non-converged orbit, so a failed step leaves no file -- a missing output is an
unambiguous failure signal, never a silent bad seed. That gate is why this loop can trust its own inputs.

    python3 continue_orbit.py --steady steadyO_20_6_12_56_Re46.npz --hopf hopf_20_6_12_56_Re46.npz \
        --re0 46.5 --target 50 --K 3 --amp 0.01
"""
import numpy as np, subprocess, os, sys, argparse, glob


def run(steady, hopf, K, amp, Re, seed=None, env=None):
    e = dict(os.environ); e['RETARGET'] = '%g' % Re
    if seed: e['ORBSEED'] = seed
    e.setdefault('WMAP', '0.70'); e.setdefault('NFSEED', '1')
    if env: e.update(env)
    cmd = ['python3', 'run_orbit.py', steady, hopf, str(K), str(amp)]
    r = subprocess.run(cmd, capture_output=True, text=True, env=e)
    return r.returncode, r.stdout + r.stderr


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--steady', required=True); ap.add_argument('--hopf', required=True)
    ap.add_argument('--re0', type=float, required=True, help='first Re ABOVE Re_c')
    ap.add_argument('--target', type=float, default=50.0)
    ap.add_argument('--K', type=int, default=3); ap.add_argument('--amp', type=float, default=0.01)
    ap.add_argument('--dre', type=float, default=0.5, help='initial Re step')
    ap.add_argument('--grow', type=float, default=1.5); ap.add_argument('--minstep', type=float, default=1e-3)
    a = ap.parse_args()

    z = np.load(a.steady); Rn, E, J, M = int(z['Rn']), int(z['E']), int(z['J']), int(z['M'])
    def orbname(Re): return 'orbit_%d_%d_%d_%d_K%d_Re%d.npz' % (Rn, E, J, M, a.K, int(round(Re)))

    Re = a.re0; seed = None; dre = a.dre; nstep = 0
    print('continuation: Re=%g -> %g, K=%d, initial step %g' % (a.re0, a.target, a.K, a.dre), flush=True)
    while Re <= a.target + 1e-9:
        rc, out = run(a.steady, a.hopf, a.K, a.amp, Re, seed)
        tail = [l for l in out.strip().split('\n') if l.strip()][-2:]
        if rc == 0 and os.path.exists(orbname(Re)):
            seed = orbname(Re); nstep += 1
            print('  Re=%-7.3f OK    %s' % (Re, tail[-1]), flush=True)
            Re += dre; dre = min(dre*a.grow, 2.0)
        else:
            dre *= 0.5
            print('  Re=%-7.3f FAIL  step -> %g   %s' % (Re, dre, tail[-1] if tail else ''), flush=True)
            if dre < a.minstep:
                sys.exit('step collapsed below %g at Re=%g -- the branch is not being followed.\n'
                         '  Check: is re0 actually above Re_c? is K large enough for this amplitude?' % (a.minstep, Re))
            Re = Re - dre  # retreat and retry smaller
    print('DONE: %d steps, final orbit %s' % (nstep, seed), flush=True)
