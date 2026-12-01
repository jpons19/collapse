"""Nucleos compilados con Numba para TableEOS: press_cs2, eps_cold y con2prim.

Reproducen operacion a operacion la version numpy (table.py y hydro.con2prim):
localizacion en (log rho, Ye), busqueda binaria del intervalo de T en la columna
monotona de logenergy, interpolacion lineal y, en con2prim, el mismo Newton en la
presion. Las diferencias con numpy son de redondeo (~1e-12, por las funciones
log10/pow de cada libreria). Si Numba no esta disponible (o se define la variable
de entorno PYCOLLAPSE_NO_NUMBA=1), AVAILABLE es False y se usa numpy.

`shift` es el desplazamiento de la energia especifica por la interaccion con el
axion (ShiftedEOS): la EOS base ve eps_int = eps - shift.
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
    def _press1(rho, eps, ye, le_mono, state4, shift, c2, rho_unit, press_unit,
                lr0, dlr, nr, ye0, dye, ny, nt):
        """(p, cs2) de una celda; eps es la energia especifica de la EOS base."""
        S = ny * nt
        base, w0, w1, w2, w3 = _locate1(rho, ye, rho_unit, lr0, dlr, nr, ye0, dye, ny, nt)
        target = math.log10(max(eps * c2 + shift, 1.0))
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
        i1 = i0 + 1
        q0 = q1 = q2 = q3 = 0.0
        for m in range(4):
            a = (w0 * state4[i0, m] + w1 * state4[i0 + S, m]
                 + w2 * state4[i0 + nt, m] + w3 * state4[i0 + S + nt, m])
            b = (w0 * state4[i1, m] + w1 * state4[i1 + S, m]
                 + w2 * state4[i1 + nt, m] + w3 * state4[i1 + S + nt, m])
            q = (1 - xt) * a + xt * b
            if m == 0:
                q0 = q
            elif m == 1:
                q1 = q
            elif m == 2:
                q2 = q
            else:
                q3 = q
        p = 10.0**q0
        e = (10.0**q1 - shift) / c2
        rho_cgs = rho * rho_unit
        p_geo = p / press_unit
        h = 1.0 + e + p_geo / rho
        cs2 = (q2 + p / rho_cgs**2 * q3) / c2 / h
        return p_geo, min(max(cs2, 1e-10), 1.0 - 1e-6)

    @numba.njit(cache=True, inline="always")
    def _ecold1(rho, ye, logenergy, shift, c2, rho_unit, lr0, dlr, nr, ye0, dye, ny, nt):
        base, w0, w1, w2, w3 = _locate1(rho, ye, rho_unit, lr0, dlr, nr, ye0, dye, ny, nt)
        le = _val1(logenergy, base, ny * nt, nt, w0, w1, w2, w3)
        return (10.0**le - shift) / c2

    @numba.njit(cache=True)
    def press_cs2(rho, eps, ye, le_mono, state4, shift, c2, rho_unit, press_unit,
                  lr0, dlr, nr, ye0, dye, ny, nt):
        n = rho.size
        p_out = np.empty(n)
        cs2_out = np.empty(n)
        for k in range(n):
            p_out[k], cs2_out[k] = _press1(rho[k], eps[k], ye[k], le_mono, state4, shift, c2,
                                           rho_unit, press_unit, lr0, dlr, nr, ye0, dye, ny, nt)
        return p_out, cs2_out

    @numba.njit(cache=True)
    def eps_cold(rho, ye, logenergy, shift, c2, rho_unit, lr0, dlr, nr, ye0, dye, ny, nt):
        n = rho.size
        out = np.empty(n)
        for k in range(n):
            out[k] = _ecold1(rho[k], ye[k], logenergy, shift, c2, rho_unit,
                             lr0, dlr, nr, ye0, dye, ny, nt)
        return out

    @numba.njit(cache=True, inline="always")
    def _eos_shifted(rho, eps, ye, sh, le_mono, state4, shift, c2, rho_unit, press_unit,
                     lr0, dlr, nr, ye0, dye, ny, nt):
        """(p, cs2) con eps total = eps_int + sh (como ShiftedEOS; sh = 0 sin axion)."""
        ei = eps - sh
        p, cs2 = _press1(rho, ei, ye, le_mono, state4, shift, c2, rho_unit, press_unit,
                         lr0, dlr, nr, ye0, dye, ny, nt)
        if sh != 0.0:
            cs2 = cs2 * (1.0 + ei + p / rho) / (1.0 + eps + p / rho)
        return p, cs2

    @numba.njit(cache=True)
    def con2prim(D, S, tau, DY, X, p_guess, sh, tol, maxit, vmax,
                 le_mono, logenergy, state4, shift, c2, rho_unit, press_unit,
                 lr0, dlr, nr, ye0, dye, ny, nt):
        """Newton en la presion celda a celda (mismo algoritmo que hydro.con2prim)."""
        n = D.size
        rho_o, v_o, eps_o, ye_o = np.empty(n), np.empty(n), np.empty(n), np.empty(n)
        p_o, cs2_o = np.empty(n), np.empty(n)
        nbad = 0
        for k in range(n):
            Dk, Sk, tk, Xk, shk = D[k], S[k], tau[k], X[k], sh[k]
            ye = DY[k] / Dk
            p = max(p_guess[k], 1.0e-30)
            conv = False
            for _ in range(maxit):
                v = min(max(Sk / (tk + Dk + p), -vmax), vmax)
                W2 = 1.0 / (1.0 - v * v)
                W = math.sqrt(W2)
                rho = Dk / (W * Xk)
                eps = ((tk + Dk + p) / W2 - p) / rho - 1.0
                ec = _ecold1(rho, ye, logenergy, shift, c2, rho_unit,
                             lr0, dlr, nr, ye0, dye, ny, nt) + shk
                eps = max(eps, ec)
                pe, cs2 = _eos_shifted(rho, eps, ye, shk, le_mono, state4, shift, c2, rho_unit,
                                       press_unit, lr0, dlr, nr, ye0, dye, ny, nt)
                f = pe - p
                df = v * v * cs2 - 1.0
                pnew = max(p - f / df, 1.0e-30)
                done = abs(pnew - p) <= tol * abs(p)
                p = pnew
                if done:
                    conv = True
                    break
            if not conv:
                nbad += 1
            v = min(max(Sk / (tk + Dk + p), -vmax), vmax)
            W2 = 1.0 / (1.0 - v * v)
            rho = Dk / (math.sqrt(W2) * Xk)
            ec = _ecold1(rho, ye, logenergy, shift, c2, rho_unit,
                         lr0, dlr, nr, ye0, dye, ny, nt) + shk
            eps = max(((tk + Dk + p) / W2 - p) / rho - 1.0, ec)
            pp, cs2 = _eos_shifted(rho, eps, ye, shk, le_mono, state4, shift, c2, rho_unit,
                                   press_unit, lr0, dlr, nr, ye0, dye, ny, nt)
            rho_o[k], v_o[k], eps_o[k], ye_o[k], p_o[k], cs2_o[k] = rho, v, eps, ye, pp, cs2
        return rho_o, v_o, eps_o, ye_o, p_o, cs2_o, nbad
