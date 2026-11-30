"""Hidrodinamica relativista esferica en la formulacion de Romero et al. (1996).

Variables conservadas (por celda):
    D   = rho W X
    S   = rho h W^2 v
    tau = rho h W^2 - p - D
    DY  = D Ye

Ecuaciones:
    dU/dt + (1/r^2) d/dr [ r^2 (alpha/X) F ] = Src
    F   = ( D v,  S v + p,  S - D v,  D Ye v )
    Src_S = -rho(1+eps) alpha X (8 pi r p + m/r^2) + alpha X m p / r^2 + 2 alpha p/(X r)

Cambios respecto al Fortran (fluxes.f, rlnlx.f, getvf.f, source.f):
  * Flujo HLLE por defecto (el Roe original necesita derivadas de la EOS).
  * Reconstruccion lineal limitada (minmod o MC) de rho, v, eps y Ye; la presion
    se evalua con la EOS en cada interfaz en lugar de linealizarse.
  * Volumen de celda exacto (r+^3 - r-^3)/3, y el termino geometrico 2 alpha p/(X r)
    se discretiza como (alpha p / X)(r+^2 - r-^2)/vol, de modo que una presion
    uniforme no genera fuerzas espurias.
"""
import numpy as np

FOURPI = 4.0 * np.pi
VMAX = 1.0 - 1.0e-10


# ----------------------------------------------------------------------------
# conversiones
# ----------------------------------------------------------------------------

def prim2con(rho, v, eps, ye, p, X):
    W2 = 1.0 / (1.0 - v * v)
    W = np.sqrt(W2)
    D = rho * W * X
    rhohW2 = (rho * (1.0 + eps) + p) * W2
    return np.array([D, rhohW2 * v, rhohW2 - p - D, D * ye])


def con2prim(eos, U, X, p_guess, tol=1.0e-10, maxit=60):
    """Recupera (rho, v, eps, ye, p, cs2) a partir de U con Newton en la presion.

    Equivalente a getvf.f, pero vectorizado sobre todas las celdas y con
    f'(p) = v^2 cs^2 - 1 como en el original.
    """
    D, S, tau, DY = U
    p = np.maximum(p_guess, 1.0e-30)
    ye = DY / D
    active = np.ones(D.shape, dtype=bool)
    for _ in range(maxit):
        v = np.clip(S / (tau + D + p), -VMAX, VMAX)
        W2 = 1.0 / (1.0 - v * v)
        W = np.sqrt(W2)
        rho = D / (W * X)
        eps = ((tau + D + p) / W2 - p) / rho - 1.0
        eps = np.maximum(eps, eos.eps_cold(rho, ye))
        pe, cs2 = eos.press_cs2(rho, eps, ye)
        f = pe - p
        df = v * v * cs2 - 1.0
        pnew = np.maximum(p - f / df, 1.0e-30)
        conv = np.abs(pnew - p) <= tol * np.abs(p)
        p = np.where(active, pnew, p)
        active &= ~conv
        if not active.any():
            break
    v = np.clip(S / (tau + D + p), -VMAX, VMAX)
    W2 = 1.0 / (1.0 - v * v)
    rho = D / (np.sqrt(W2) * X)
    eps = np.maximum(((tau + D + p) / W2 - p) / rho - 1.0, eos.eps_cold(rho, ye))
    p, cs2 = eos.press_cs2(rho, eps, ye)
    return rho, v, eps, ye, p, cs2, int(active.sum())


# ----------------------------------------------------------------------------
# reconstruccion
# ----------------------------------------------------------------------------

def _limited_slope(q, r, limiter):
    dl = np.zeros_like(q)
    dr = np.zeros_like(q)
    dl[1:] = (q[1:] - q[:-1]) / (r[1:] - r[:-1])
    dr[:-1] = dl[1:]
    if limiter == "minmod":
        s = np.where(dl * dr > 0.0,
                     np.sign(dl) * np.minimum(np.abs(dl), np.abs(dr)), 0.0)
    elif limiter == "mc":
        s = np.where(dl * dr > 0.0,
                     np.sign(dl) * np.minimum(np.minimum(2 * np.abs(dl), 2 * np.abs(dr)),
                                              0.5 * np.abs(dl + dr)), 0.0)
    elif limiter == "none":            # primer orden
        s = np.zeros_like(q)
    else:
        raise ValueError(limiter)
    s[0] = s[-1] = 0.0
    return s


def reconstruct(grid, q, limiter):
    """Estados a izquierda (qL) y derecha (qR) de cada interfaz j = i0 .. i1."""
    s = _limited_slope(q, grid.r, limiter)
    j = np.arange(grid.i0, grid.i1 + 1)
    qL = q[j - 1] + s[j - 1] * (grid.rf[j] - grid.r[j - 1])
    qR = q[j] + s[j] * (grid.rf[j] - grid.r[j])
    return qL, qR


# ----------------------------------------------------------------------------
# flujo numerico
# ----------------------------------------------------------------------------

def _flux_state(eos, rho, v, eps, ye, X):
    p, cs2 = eos.press_cs2(rho, eps, ye)
    U = prim2con(rho, v, eps, ye, p, X)
    D, S, tau, DY = U
    F = np.array([D * v, S * v + p, S - D * v, DY * v])
    cs = np.sqrt(cs2)
    lm = (v - cs) / (1.0 - v * cs)
    lp = (v + cs) / (1.0 + v * cs)
    return U, F, lm, lp


def hlle_flux(eos, L, R, Xf):
    UL, FL, lmL, lpL = _flux_state(eos, *L, Xf)
    UR, FR, lmR, lpR = _flux_state(eos, *R, Xf)
    sl = np.minimum(0.0, np.minimum(lmL, lmR))
    sr = np.maximum(0.0, np.maximum(lpL, lpR))
    return (sr * FL - sl * FR + sl * sr * (UR - UL)) / (sr - sl)


# ----------------------------------------------------------------------------
# condiciones de contorno sobre las primitivas
# ----------------------------------------------------------------------------

def apply_bc(grid, prims, outer="reflect"):
    """prims = [rho, v, eps, ye]; centro: reflexion; exterior: 'reflect' u 'outflow'."""
    i0, i1 = grid.i0, grid.i1
    for k, q in enumerate(prims):
        sign = -1.0 if k == 1 else 1.0
        for g in range(i0):
            q[i0 - 1 - g] = sign * q[i0 + g]
        for g in range(grid.ncell - i1):
            if outer == "reflect":
                q[i1 + g] = sign * q[i1 - 1 - g]
            else:
                q[i1 + g] = q[i1 - 1]
    return prims
