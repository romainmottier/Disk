import math, numpy as np, scipy.linalg, sys
from hho_local import FloatBackend as FB
import corner, certify
for k in (1, 2, 3, 4):
    g_lo, g_up, l_lo, gf, lf = certify.constants(k)
    g = float(g_up.mid())
    def lam(a, b):
        K, M, n = corner.matrices(FB, a, b, g, k)
        K, M = np.array(K), np.array(M)
        return scipy.linalg.eigh((K + K.T) / 2, M, eigvals_only=True)[-1]
    lD = lam(0.0, 0.0)
    out = []
    for (a, b) in [(1e-4, 1e-4), (1e-3, 1e-3), (1e-2, 1e-2), (1e-3, 0.0), (0.0, 1e-3), (1e-2, 1e-3), (0.05, 0.05), (0.2, 0.1)]:
        r = lam(a, b) / lD
        out.append(f'({a:g},{b:g}): {r:.6f} [{(1 - r) / (a + b):.3f}]')
    print(f'k={k} lambda_D {lD:.4f}:', '  '.join(out))
