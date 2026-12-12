import numpy as np, jax, jax.numpy as jnp, time
import wjax as W
G = W.load('/tmp/cplW176d/wenv.json', '/tmp/cplW176d/w.npz'); res = W.build(G); y0, d0 = W.state_from(G), W.data_from(G)
fy = lambda y: res(y, d0); fd = lambda d: res(y0, d)
t = time.time(); _, Jy = jax.linearize(fy, y0); _, Jd = jax.linearize(fd, d0); print('linearize %.0fs' % (time.time() - t), flush=True)
rng = np.random.default_rng(0)
rnd = lambda t: jax.tree_util.tree_map(lambda v: jnp.asarray(rng.standard_normal(v.shape) + (1j * rng.standard_normal(v.shape) if jnp.iscomplexobj(v) else 0)), t)
dy = rnd(y0)
# FD check (central; residual is at most quadratic -> exact up to rounding)
h = 1e-4; yp = jax.tree_util.tree_map(lambda a, b: a + h * b, y0, dy); ym = jax.tree_util.tree_map(lambda a, b: a - h * b, y0, dy)
fdv = [(p - m) / (2 * h) for p, m in zip(fy(yp), fy(ym))]; jv = Jy(dy)
print('JVP vs central FD rel %.2e' % (np.sqrt(sum(float(jnp.sum(jnp.abs(a - b) ** 2)) for a, b in zip(fdv, jv))) / np.sqrt(sum(float(jnp.sum(jnp.abs(b) ** 2)) for b in jv))))
# transpose dot test (real inner product)
_, vjp = jax.vjp(fy, y0); w = [jnp.asarray(rng.standard_normal(r.shape) + (1j * rng.standard_normal(r.shape) if jnp.iscomplexobj(r) else 0)) for r in jv]
ip = lambda A, B: sum(float(jnp.real(jnp.vdot(a, b))) for a, b in zip(jax.tree_util.tree_leaves(A), jax.tree_util.tree_leaves(B)))
yb = vjp(w)[0]; print('<w,Jy dy> %.12e  <JyT w, dy> %.12e' % (ip(w, jv), ip(yb, dy)))
cj = lambda T: jax.tree_util.tree_map(lambda v: jnp.conj(v), T)
yb2 = cj(vjp(cj(w))[0]); print('conj convention: <JyT w, dy> %.12e' % ip(yb2, dy))
