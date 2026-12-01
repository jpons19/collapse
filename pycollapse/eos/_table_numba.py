"""Nucleos compilados con Numba para TableEOS (press_cs2 y eps_cold).

Reproducen operacion a operacion la version numpy de table.py: localizacion en
(log rho, Ye), busqueda binaria del intervalo de T en la columna monotona de
logenergy e interpolacion lineal. Si Numba no esta disponible (o se define la
variable de entorno PYCOLLAPSE_NO_NUMBA=1), AVAILABLE es False y TableEOS usa numpy.
"""
import math
import os

import numpy as np

AVAILABLE = False
if not os.environ.get("PYCOLLAPSE_NO_NUMBA"):
    try:
        import numba
        AVAILABLE = True
    except ImportError:
        pass

if AVAILABLE:
    @numba.njit(cache=True, inline="always")
    def _locate1(rho, ye, rho_unit, lr0, dlr, nr, ye0, dye, ny, nt):
        lr = math.log10(max(rho * rho_unit, 1e-300))
        xr = min(max((lr - lr0) / dlr, 0.0), nr - 1 - 1e-9)
        ir = int(xr)
        wr = xr - ir
        xy = min(max((ye - ye0) / dye, 0.0), ny - 1 - 1e-9)
        iy = int(xy)
        wy = xy - iy
        base = (ir * ny + iy) * nt
        return base, (1 - wr) * (1 - wy), wr * (1 - wy), (1 - wr) * wy, wr * wy

    @numba.njit(cache=True, inline="always")
    def _val1(f, i, S, nt, w0, w1, w2, w3):
        return w0 * f[i] + w1 * f[i + S] + w2 * f[i + nt] + w3 * f[i + S + nt]

    @numba.njit(cache=True)
    def press_cs2(rho, eps, ye, le_mono, state4, shift, c2, rho_unit, press_unit,
                  lr0, dlr, nr, ye0, dye, ny, nt):
        n = rho.size
        S = ny * nt
        p_out = np.empty(n)
        cs2_out = np.empty(n)
        for k in range(n):
            base, w0, w1, w2, w3 = _locate1(rho[k], ye[k], rho_unit, lr0, dlr, nr, ye0, dye, ny, nt)
            target = math.log10(max(eps[k] * c2 + shift, 1.0))
            lo, hi = 0, nt - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if _val1(le_mono, base + mid, S, nt, w0, w1, w2, w3) < target:
                    lo = mid
                else:
                    hi = mid
            if _val1(le_mono, base + hi, S, nt, w0, w1, w2, w3) < target:
                jt = hi
            elif _val1(le_mono, base + lo, S, nt, w0, w1, w2, w3) < target:
                jt = lo
            else:
                jt = 0
            jt = min(max(jt, 0), nt - 2)
            c0 = _val1(le_mono, base + jt, S, nt, w0, w1, w2, w3)
            c1 = _val1(le_mono, base + jt + 1, S, nt, w0, w1, w2, w3)
            xt = (target - c0) / ((c1 - c0) if c1 > c0 else 1.0)
            xt = min(max(xt, 0.0), 1.0)
            i0 = base + jt
            q = np.empty(4)
            for m in range(4):
                a = (w0 * state4[i0, m] + w1 * state4[i0 + S, m]
                     + w2 * state4[i0 + nt, m] + w3 * state4[i0 + S + nt, m])
                i1 = i0 + 1
                b = (w0 * state4[i1, m] + w1 * state4[i1 + S, m]
                     + w2 * state4[i1 + nt, m] + w3 * state4[i1 + S + nt, m])
                q[m] = (1 - xt) * a + xt * b
            p = 10.0**q[0]
            e = (10.0**q[1] - shift) / c2
            rho_cgs = rho[k] * rho_unit
            p_geo = p / press_unit
            h = 1.0 + e + p_geo / rho[k]
            cs2 = (q[2] + p / rho_cgs**2 * q[3]) / c2 / h
            p_out[k] = p_geo
            cs2_out[k] = min(max(cs2, 1e-10), 1.0 - 1e-6)
        return p_out, cs2_out

    @numba.njit(cache=True)
    def eps_cold(rho, ye, logenergy, shift, c2, rho_unit, lr0, dlr, nr, ye0, dye, ny, nt):
        n = rho.size
        S = ny * nt
        out = np.empty(n)
        for k in range(n):
            base, w0, w1, w2, w3 = _locate1(rho[k], ye[k], rho_unit, lr0, dlr, nr, ye0, dye, ny, nt)
            le = _val1(logenergy, base, S, nt, w0, w1, w2, w3)
            out[k] = (10.0**le - shift) / c2
        return out
