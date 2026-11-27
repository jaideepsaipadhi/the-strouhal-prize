# 522: REAL Arnoldi - the period map is only R-linear in rfft coefficients (m=0 imag dropped, m <-> -m coupling via conj), so complex Arnoldi is invalid
import numpy as np, subprocess, os, time, sys
f = os.environ.get('ARNF', '/tmp/arn.bin'); raw = np.fromfile(f, dtype=np.int64, count=int(os.environ.get('HDRN', '9'))); nb, NM, M = int(raw[0]), int(raw[2]) + 1, int(raw[5])
ny = nb * NM; tot = os.path.getsize(f) // 8; off = tot - 2 * ny; m_ = np.tile(np.arange(NM), nb)
def matvec(x):
    d = np.memmap(f, dtype=np.float64, mode='r+'); d[off:off + 2 * ny] = x; d.flush(); del d
    subprocess.run([os.environ.get('STEPPER', '/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ6c'), f, '/tmp/arnW.bin'], capture_output=True, env=os.environ)
    w = np.fromfile('/tmp/arnW.bin').reshape(M, 2, ny)[-1]; out = np.r_[w[0], w[1]]; out[ny:][m_ == 0] = 0; return out
rng = np.random.default_rng(3); x = np.r_[rng.standard_normal(ny) * np.exp(-m_ / 4.0), rng.standard_normal(ny) * np.exp(-m_ / 4.0)]; x[ny:][m_ == 0] = 0
kmax = int(sys.argv[1]); V = [x / np.linalg.norm(x)]; Hm = np.zeros((kmax + 1, kmax)); t0 = time.time()
for j in range(kmax):
    w = matvec(V[j])
    for it in range(2):
        for i in range(j + 1): h = V[i] @ w; Hm[i, j] += h; w = w - h * V[i]
    Hm[j + 1, j] = np.linalg.norm(w); V.append(w / Hm[j + 1, j])
    ev = np.linalg.eigvals(Hm[:j + 1, :j + 1]); ev = ev[np.argsort(-abs(ev))]
    print('k=%d (%.0fs): |mu| ' % (j + 1, time.time() - t0) + ' '.join('%.4f' % abs(e) for e in ev[:8]), flush=True)
np.savez(os.environ.get('ARNOUT', '/tmp/arnoldi_r.npz'), H=Hm, V=np.array(V)) # + os.environ.get('ARNOUT', '/tmp/arnoldi_r.npz') + '', H=Hm, V=np.array(V))
