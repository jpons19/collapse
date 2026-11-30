"""Metrica en slicing polar y gauge radial (Romero et al. 1996):

    ds^2 = -alpha^2 dt^2 + X^2 dr^2 + r^2 dOmega^2,   X = (1 - 2m/r)^(-1/2)

    dm/dr          = 4 pi r^2 (tau + D)
    d ln(alpha)/dr = X^2 [ m/r^2 + 4 pi r (p + S v) ]

con alpha = 1/X en el borde exterior (empalme con Schwarzschild).
Sustituye a metric.f/avint: la masa se integra de forma conservativa celda a
celda (exacta para densidad constante por celda) y ln(alpha) con la regla del
punto medio.
"""
import numpy as np

FOURPI = 4.0 * np.pi


def compute_mass(grid, D, tau):
    """Devuelve (m_centros, m_interfaces, X_centros, X_interfaces)."""
    i0, i1 = grid.i0, grid.i1
    rf, r = grid.rf, grid.r
    e = tau + D
    mf = np.zeros(grid.ncell + 1)
    mf[i0 + 1:i1 + 1] = np.cumsum(FOURPI * e[i0:i1] * grid.vol[i0:i1])
    mf[i1 + 1:] = mf[i1]
    m = np.empty(grid.ncell)
    m[i0:i1] = mf[i0:i1] + FOURPI * e[i0:i1] * (r[i0:i1]**3 - rf[i0:i1]**3) / 3.0
    m[i1:] = mf[i1]
    m[:i0] = m[2 * i0 - 1:i0 - 1:-1]           # espejo (solo para tener valores finitos)
    mf[:i0] = mf[2 * i0:i0:-1]

    X = 1.0 / np.sqrt(1.0 - 2.0 * m / np.abs(r))
    Xf = np.ones_like(rf)
    nz = np.abs(rf) > 0
    Xf[nz] = 1.0 / np.sqrt(1.0 - 2.0 * mf[nz] / np.abs(rf[nz]))
    return m, mf, X, Xf


def compute_lapse(grid, m, mf, X, p, S, v):
    """Lapso alpha en centros e interfaces."""
    i0, i1 = grid.i0, grid.i1
    rf, r = grid.rf, grid.r
    sl = slice(i0, i1)
    g = X[sl]**2 * (m[sl] / r[sl]**2 + FOURPI * r[sl] * (p[sl] + S[sl] * v[sl]))
    phif = np.zeros(grid.ncell + 1)
    phif[i0 + 1:i1 + 1] = np.cumsum(g * grid.dr[sl])
    phi = np.zeros(grid.ncell)
    phi[sl] = phif[i0:i1] + g * (r[sl] - rf[i0:i1])

    # normalizacion: alpha * X = 1 en la superficie exterior de la malla
    R, M = rf[i1], mf[i1]
    shift = 0.5 * np.log(1.0 - 2.0 * M / R) - phif[i1]
    alpha = np.exp(phi + shift)
    alphaf = np.exp(phif + shift)

    # fantasmas: espejo en el centro, Schwarzschild fuera
    alpha[:i0] = alpha[2 * i0 - 1:i0 - 1:-1]
    alphaf[:i0] = alphaf[2 * i0:i0:-1]
    alpha[i1:] = np.sqrt(1.0 - 2.0 * M / r[i1:])
    alphaf[i1 + 1:] = np.sqrt(1.0 - 2.0 * M / rf[i1 + 1:])
    return alpha, alphaf
