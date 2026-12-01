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

Discretizacion (volumenes finitos):
  * Reconstruccion de rho, v, eps y Ye (o p) con minmod, van Leer, MC o PPM; la
    presion en las interfaces se evalua con la EOS.
  * Flujo numerico HLLC (Mignone & Bodo 2005) o HLLE.
  * Volumen de celda exacto (r+^3 - r-^3)/3; el termino geometrico se discretiza en
    solver.py de modo que una presion uniforme no genera fuerzas espurias.
  * Conversion conservadas -> primitivas con Newton en la presion, vectorizada.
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

    Vectorizado sobre todas las celdas, con f'(p) = v^2 cs^2 - 1 y el suelo
    eps >= eps_cold. Devuelve tambien el numero de celdas que no convergieron.
    """
    fast = getattr(eos, "con2prim_fast", None)
    if fast is not None:                     # version compilada (EOS tabulada con Numba)
        out = fast(U, X, p_guess, tol, maxit, VMAX)
        if out is not None:
            return out
    D, S, tau, DY = U
    p = np.maximum(p_guess, 1.0e-30)
    ye = DY / D
    idx = np.arange(D.size)                  # celdas que aun no han convergido
    for _ in range(maxit):
        Da, Sa, ta, Xa, ya, pa = D[idx], S[idx], tau[idx], X[idx], ye[idx], p[idx]
        eos_a = eos.subset(idx)
        v = np.clip(Sa / (ta + Da + pa), -VMAX, VMAX)
        W2 = 1.0 / (1.0 - v * v)
        W = np.sqrt(W2)
        rho = Da / (W * Xa)
        eps = ((ta + Da + pa) / W2 - pa) / rho - 1.0
        eps = np.maximum(eps, eos_a.eps_cold(rho, ya))
        pe, cs2 = eos_a.press_cs2(rho, eps, ya)
        f = pe - pa
        df = v * v * cs2 - 1.0
        pnew = np.maximum(pa - f / df, 1.0e-30)
        conv = np.abs(pnew - pa) <= tol * np.abs(pa)
        p[idx] = pnew
        idx = idx[~conv]
        if idx.size == 0:
            break
    v = np.clip(S / (tau + D + p), -VMAX, VMAX)
    W2 = 1.0 / (1.0 - v * v)
    rho = D / (np.sqrt(W2) * X)
    eps = np.maximum(((tau + D + p) / W2 - p) / rho - 1.0, eos.eps_cold(rho, ye))
    p, cs2 = eos.press_cs2(rho, eps, ye)
    return rho, v, eps, ye, p, cs2, int(idx.size)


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
    elif limiter == "vanleer":
        s = np.where(dl * dr > 0.0, 2.0 * dl * dr / np.where(dl + dr == 0, 1.0, dl + dr), 0.0)
    elif limiter == "none":            # primer orden
        s = np.zeros_like(q)
    else:
        raise ValueError(limiter)
    s[0] = s[-1] = 0.0
    return s


def ppm_flattening(p, v, eps_shock=0.33, w1=0.75, w2=10.0):
    """Coeficiente de aplanamiento f in [0, 1] de Colella & Woodward (1984, ap. A),
    calculado con la presion y la velocidad: f -> 1 en choques fuertes (PPM pasa a
    primer orden alli)."""
    n = len(p)
    ft = np.zeros(n)
    j = np.arange(2, n - 2)
    dp1 = p[j + 1] - p[j - 1]
    dp2 = p[j + 2] - p[j - 2]
    shock = (np.abs(dp1) / np.minimum(p[j + 1], p[j - 1]) > eps_shock) & (v[j - 1] - v[j + 1] > 0)
    ratio = dp1 / np.where(dp2 == 0.0, 1e-300, dp2)
    ft[j] = np.where(shock, np.clip((ratio - w1) * w2, 0.0, 1.0), 0.0)
    f = ft.copy()
    k = np.arange(3, n - 3)
    s = np.where(p[k + 1] - p[k - 1] < 0.0, 1, -1)        # celda aguas arriba del choque
    f[k] = np.maximum(ft[k], ft[k + s])
    return f


def _ppm(q, dx, flat=None):
    """Valores en las caras (qminus, qplus) de cada celda con PPM en malla no uniforme
    (Colella & Woodward 1984, ecs. 1.6-1.10).

    Tratamiento de extremos estandar: si la celda es un extremo local se hace
    constante; si la parabola tiene un extremo dentro de la celda, se ajusta el
    valor de una cara para que la parabola sea monotona. Las celdas sin plantilla
    completa (fantasmas exteriores) quedan constantes.
    """
    n = len(q)
    qm = q.copy()
    qp = q.copy()
    # pendiente monotonizada (ec. 1.7-1.8), celdas 1..n-2
    j = np.arange(1, n - 1)
    dl, dc, dr = dx[j - 1], dx[j], dx[j + 1]
    dqr = q[j + 1] - q[j]
    dql = q[j] - q[j - 1]
    da = dc / (dl + dc + dr) * ((2 * dl + dc) / (dr + dc) * dqr + (dc + 2 * dr) / (dl + dc) * dql)
    da = np.where(dqr * dql > 0.0,
                  np.sign(da) * np.minimum(np.abs(da), np.minimum(2 * np.abs(dql), 2 * np.abs(dqr))),
                  0.0)
    dam = np.zeros(n)
    dam[j] = da
    # valor en la cara j+1/2 (ec. 1.6), j = 1..n-3
    j = np.arange(1, n - 2)
    d0, d1, d2, d3 = dx[j - 1], dx[j], dx[j + 1], dx[j + 2]
    z1 = (d0 + d1) / (2 * d1 + d2)
    z2 = (d3 + d2) / (2 * d2 + d1)
    face = (q[j] + d1 / (d1 + d2) * (q[j + 1] - q[j])
            + 1.0 / (d0 + d1 + d2 + d3) * (2 * d2 * d1 / (d1 + d2) * (z1 - z2) * (q[j + 1] - q[j])
                                           - d1 * z1 * dam[j + 1] + d2 * z2 * dam[j]))
    c = np.arange(2, n - 2)               # celdas con ambas caras definidas
    qp[c] = face[c - 1]                   # face[k] es la cara k+1/2 de la celda k+1 (j = k+1)
    qm[c] = face[c - 2]
    if flat is not None:
        qp[c] = flat[c] * q[c] + (1 - flat[c]) * qp[c]
        qm[c] = flat[c] * q[c] + (1 - flat[c]) * qm[c]
    # monotonia (ec. 1.10)
    a, am, ap = q[c], qm[c], qp[c]
    ext = (ap - a) * (a - am) <= 0.0
    d = ap - am
    m6 = 6.0 * (a - 0.5 * (am + ap))
    am_new = np.where(ext, a, np.where(d * m6 > d * d, 3 * a - 2 * ap, am))
    ap_new = np.where(ext, a, np.where(-d * d > d * m6, 3 * a - 2 * am, ap))
    qm[c], qp[c] = am_new, ap_new
    return qm, qp


def reconstruct(grid, q, limiter, flat=None):
    """Estados a izquierda (qL) y derecha (qR) de cada interfaz j = i0 .. i1."""
    j = np.arange(grid.i0, grid.i1 + 1)
    if limiter == "ppm":
        qm, qp = _ppm(q, grid.dr, flat)
        return qp[j - 1], qm[j]
    s = _limited_slope(q, grid.r, limiter)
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
    return U, F, lm, lp, p, v


def _flux_states(eos, L, R, X):
    """_flux_state de las caras izquierda y derecha con una sola llamada a la EOS."""
    n = len(L[0])
    rho, v, eps, ye = (np.concatenate([a, b]) for a, b in zip(L, R))
    p, cs2 = eos.doubled().press_cs2(rho, eps, ye)
    X2 = np.concatenate([X, X])
    U = prim2con(rho, v, eps, ye, p, X2)
    D, S, tau, DY = U
    F = np.array([D * v, S * v + p, S - D * v, DY * v])
    cs = np.sqrt(cs2)
    lm = (v - cs) / (1.0 - v * cs)
    lp = (v + cs) / (1.0 + v * cs)
    a, b = slice(0, n), slice(n, 2 * n)
    return ((U[:, a], F[:, a], lm[a], lp[a], p[a], v[a]),
            (U[:, b], F[:, b], lm[b], lp[b], p[b], v[b]))


def hlle_flux(eos, L, R, Xf):
    (UL, FL, lmL, lpL, _, _), (UR, FR, lmR, lpR, _, _) = _flux_states(eos, L, R, Xf)
    sl = np.minimum(0.0, np.minimum(lmL, lmR))
    sr = np.maximum(0.0, np.maximum(lpL, lpR))
    return (sr * FL - sl * FR + sl * sr * (UR - UL)) / (sr - sl)


def hllc_flux(eos, L, R, Xf):
    """HLLC relativista de Mignone & Bodo (2005, MNRAS 364, 126).

    Restaura la discontinuidad de contacto que HLLE difumina. Trabaja con
    E = tau + D = rho h W^2 - p, cuyo flujo es S; D (que incluye el factor X)
    e Ye se comportan como cantidades advectadas.
    """
    (UL, FL, lmL, lpL, pL, vL), (UR, FR, lmR, lpR, pR, vR) = _flux_states(eos, L, R, Xf)
    sl = np.minimum(lmL, lmR)
    sr = np.maximum(lpL, lpR)
    # estado y flujo HLL (con las velocidades sin recortar a 0)
    ds = np.maximum(sr - sl, 1e-300)
    Uh = (sr * UR - sl * UL - FR + FL) / ds
    Fh = (sr * FL - sl * FR + sl * sr * (UR - UL)) / ds
    Eh, FEh = Uh[2] + Uh[0], Fh[2] + Fh[0]          # E y su flujo (= S)
    Sh, FSh = Uh[1], Fh[1]
    # velocidad del contacto: raiz de FE lam^2 - (E + FS) lam + S = 0
    b = Eh + FSh
    disc = np.sqrt(np.maximum(b * b - 4.0 * FEh * Sh, 0.0))
    small = np.abs(FEh) < 1e-14 * np.maximum(np.abs(b), 1e-300)
    lam = np.where(small, Sh / np.where(b == 0, 1.0, b),
                   (b - disc) / np.where(small, 1.0, 2.0 * FEh))
    lam = np.clip(lam, sl, sr)
    pstar = -FEh * lam + FSh

    def star(U, F, s, p, v):
        D, S, tau, DY = U
        E = tau + D
        den = s - lam
        ok = np.abs(den) > 1e-14
        fac = 1.0 / np.where(ok, den, 1.0)
        Ds = D * (s - v) * fac
        Ss = (S * (s - v) + pstar - p) * fac
        Es = (E * (s - v) + pstar * lam - p * v) * fac
        DYs = DY * (s - v) * fac
        Us = np.where(ok, np.array([Ds, Ss, Es - Ds, DYs]), U)   # s = lambda*: abanico degenerado
        return F + s * (Us - U)

    FsL = star(UL, FL, sl, pL, vL)
    FsR = star(UR, FR, sr, pR, vR)
    return np.where(sl >= 0.0, FL,
                    np.where(lam >= 0.0, FsL,
                             np.where(sr > 0.0, FsR, FR)))


RIEMANN = {"hlle": hlle_flux, "hllc": hllc_flux}


# ----------------------------------------------------------------------------
# condiciones de contorno sobre las primitivas
# ----------------------------------------------------------------------------

def apply_bc_scalar(grid, arrays, outer="reflect"):
    """Contornos de magnitudes escalares (pares en r = 0), igual que rho o eps en apply_bc."""
    i0, i1 = grid.i0, grid.i1
    for q in arrays:
        for g in range(i0):
            q[i0 - 1 - g] = q[i0 + g]
        for g in range(grid.ncell - i1):
            q[i1 + g] = q[i1 - 1 - g] if outer == "reflect" else q[i1 - 1]
    return arrays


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
