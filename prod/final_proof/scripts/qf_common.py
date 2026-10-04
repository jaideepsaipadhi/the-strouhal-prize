"""80 (QF / oblique): shared real-layout data and the true phase S. Float, INDICATIVE."""
import numpy as np
from scipy.special import erf
G_S = 0.437/0.85; X_ON = 4.0; W_D = 1.5
def S_of_x1(x1):
    u = (x1 - X_ON)/W_D
    return -G_S*W_D*(u*(1+erf(u))/2 + np.exp(-u*u)/(2*np.sqrt(np.pi)))
EDGES = [1, 1.5, 2.5, 4] + list(range(12, 101, 8))
TARGET = [175.30, 36.01, 36.01] + [17.64]*3 + [6.03]*9          # 71 / a6_level2.log
P_71 = [48, 24, 32, 69, 69, 69] + [32]*9                          # 71 T5 (69 uncertified)
def ring_M(edges, target):
    return [int(np.ceil(b*t - 1e-9)) for b, t in zip(edges[1:], target)]
