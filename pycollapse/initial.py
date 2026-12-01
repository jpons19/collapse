"""Modelos iniciales: estrella TOV politropica y perfiles en formato snNNNNN.

El formato snNNNNN (heredado del codigo Fortran original) es texto:
    n  iter  t
    y para cada celda i = 1..n dos lineas:
    r_i  r_{i+1/2}  m_i
    rho_i  eps_i  p_i  v_i  Ye_i
en unidades geometricas (km). data/rapid.dat contiene, en su quinta columna, la
temperatura inicial [MeV] de cada celda de data/sn00000.
"""
import numpy as np

from .grid import Grid


def solve_tov(K, gamma, rho_c, dr=1.0e-3, p_stop_frac=1.0e-12):
    """Integra TOV (RK4) para P = K rho^Gamma.

    Devuelve r, rho, p, eps, m hasta la superficie (p < p_stop_frac * p_c).
    """
    def rho_eps(p):
        p = max(p, 0.0)
        rho = (p / K)**(1.0 / gamma)
        eps = p / ((gamma - 1.0) * rho) if rho > 0 else 0.0
        return rho, eps

    def rhs(r, y):
        p, m = y
        if p <= 0.0:
            return np.zeros(2)
        rho, eps = rho_eps(p)
        e = rho * (1.0 + eps)
        dp = -(e + p) * (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m))
        dm = 4 * np.pi * r**2 * e
        return np.array([dp, dm])

    p_c = K * rho_c**gamma
    eps_c = p_c / ((gamma - 1.0) * rho_c)
    r = dr
    y = np.array([p_c, 4.0 / 3.0 * np.pi * r**3 * rho_c * (1 + eps_c)])
    rs, ys = [0.0, r], [np.array([p_c, 0.0]), y.copy()]
    h = dr
    while y[0] > p_stop_frac * p_c:
        # paso adaptativo: dr pequeno donde la presion cae deprisa
        dp = rhs(r, y)[0]
        if dp < 0:
            h = min(dr * 50, max(dr * 1e-3, 0.02 * y[0] / -dp))
        k1 = rhs(r, y)
        k2 = rhs(r + h / 2, y + h / 2 * k1)
        k3 = rhs(r + h / 2, y + h / 2 * k2)
        k4 = rhs(r + h, y + h * k3)
        ynew = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if ynew[0] <= 0.0:
            break
        y, r = ynew, r + h
        rs.append(r)
        ys.append(y.copy())
    rs = np.array(rs)
    ys = np.array(ys)
    p = ys[:, 0]
    rho = (p / K)**(1.0 / gamma)
    eps = p / ((gamma - 1.0) * rho)
    return dict(r=rs, rho=rho, p=p, eps=eps, m=ys[:, 1], R=rs[-1], M=ys[-1, 1])


def map_tov(grid, tov, rho_atm):
    """Valores de la solucion TOV en los centros de celda; fuera, atmosfera."""
    r = grid.r[grid.phys]
    inside = r < tov["R"]
    rho = np.where(inside, np.interp(r, tov["r"], tov["rho"]), rho_atm)
    return rho, inside


def read_fortran_model(path):
    """Lee un perfil en formato snNNNNN.

    Devuelve dict con grid (Grid), rho, eps, p, v, ye, m y t (en km).
    """
    with open(path) as f:
        txt = f.read().replace("D", "E").split()
    n, it, t = int(txt[0]), int(txt[1]), float(txt[2])
    vals = np.array(txt[3:3 + 8 * n], dtype=float).reshape(n, 8)
    rad, radm, m, rho, eps, p, vel, ye = vals.T
    grid = Grid(np.concatenate([[0.0], radm]))
    return dict(grid=grid, n=n, iter=it, t=t, rad=rad, m=m, rho=rho, eps=eps,
                p=p, v=vel, ye=ye)


def remap_model(mod, grid, T=None):
    """Interpola un perfil snNNNNN (y su temperatura) a otra malla.

    rho y T se interpolan en log, Ye y v linealmente, en funcion del radio de los centros de
    celda (por debajo del primer centro se toma el valor central; por encima del ultimo, el
    del borde). Devuelve dict con rho, v, ye, eps, p (los dos ultimos solo como referencia,
    interpolados igual) y T si se da.
    """
    r_old, r = mod["rad"], grid.r[grid.phys]
    li = lambda q: np.exp(np.interp(r, r_old, np.log(q)))
    out = dict(rho=li(mod["rho"]), v=np.interp(r, r_old, mod["v"]), ye=np.interp(r, r_old, mod["ye"]),
               eps=np.interp(r, r_old, mod["eps"]), p=li(mod["p"]))
    if T is not None:
        out["T"] = li(T)
    return out


def read_rapid_temperature(path, n):
    """Temperatura inicial [MeV] de las n primeras celdas (quinta columna de rapid.dat)."""
    with open(path) as f:
        rows = [f.readline().replace("D", "E").split() for _ in range(n)]
    return np.array([float(r[4]) for r in rows])
