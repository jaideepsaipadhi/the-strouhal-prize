"""97: layout definitions shared by tailsplit drivers."""
from tailsplit_core import *
def lay(name):
    if name == "L80g":  return E80, P80, [603]*28
    if name == "L71r":  return E71, P71, ring_M(E71)
    if name == "L80r":  return E80, p_target(E80), ring_M(E80)
    if name == "L80rp": return E80, P80, ring_M(E80)
    if name == "L71f":  M = ring_M(E71); return E71, P71, drop_fix(E71, M)
    if name == "L80f":  M = ring_M(E80); return E80, p_target(E80), drop_fix(E80, M)
    raise ValueError
def drop_fix(E, M, frac=0.6):
    """at every node where the zone target drops outward, raise the low side's M to >= frac*M_high (97 sec 3)"""
    M = list(M)
    for i in range(1, len(M)):
        tl, tr = tgt((E[i-1]+E[i])/2), tgt((E[i]+E[i+1])/2)
        if tr < tl: M[i] = max(M[i], int(np.ceil(frac*M[i-1])))
        if tl < tr: M[i-1] = max(M[i-1], int(np.ceil(frac*M[i])))
    return M
