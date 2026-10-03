"""322: load street312's model definitions (everything above its '# ---- build' line) WITHOUT running the solve.
Env as street312 (TRACE_JSON, KC, CN, ...). Exposes the namespace M (lamp, th, gam, nl_rows, Mk, beta, aj, xi, wxi, phi1, psi, nu, R0, ...)."""
import os, types
P = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'a312', 'street312.py')
src = open(P).read().split('# ---------------- build, calibrate kap0')[0]
M = types.ModuleType('m312'); M.__file__ = P; exec(compile(src, P, 'exec'), M.__dict__)
