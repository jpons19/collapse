"""EOS tabulada a temperatura finita en el formato HDF5 de stellarcollapse.org
(O'Connor & Ott 2010), p. ej. LS180_234r_136t_50y_analmu_20091212_SVNr26.h5.

La tabla esta en (log10 rho [g/cc], log10 T [MeV], Ye) con:
    logpress  = log10 p [dyn/cm^2]
    logenergy = log10(eps [erg/g] + energy_shift)
    dpdrhoe   = dp/drho|eps   [cm^2/s^2]
    dpderho   = dp/deps|rho   [g/cm^3]

Interpolacion trilineal (en log rho, log T, Ye). La inversion eps -> T no
itera: para cada celda se interpola la columna completa logenergy(T) en
(rho, Ye) y se busca el intervalo de T que contiene el valor pedido, lo que
invierte exactamente el interpolador lineal en T y se vectoriza entero.
Fuera de la tabla, los valores se recortan a sus bordes.
"""
import numpy as np

from .base import EOS
from .. import units

C2 = units.C_CGS**2


class TableEOS(EOS):
    uses_ye = True

    def __init__(self, path, extra=("entropy", "munu", "Xn", "Xp", "Xa", "Xh", "Abar", "Zbar")):
        import h5py
        with h5py.File(path, "r") as f:
            self.logrho = f["logrho"][:]
            self.logtemp = f["logtemp"][:]
            self.yes = f["ye"][:]
            self.shift = float(f["energy_shift"][0])
            # reordenamos a (rho, ye, T): la columna en T de cada (rho, ye) es contigua
            load = lambda k: np.ascontiguousarray(np.transpose(f[k][:], (2, 0, 1)))
            self.tab = {k: load(k) for k in ("logpress", "logenergy", "dpdrhoe", "dpderho")}
            self.extra = {k: load(k) for k in extra if k in f}
        # columnas de energia monotonas en T (la tabla tiene ~0.04% de puntos no monotonos)
        self.le_mono = np.maximum.accumulate(self.tab["logenergy"], axis=2)
        self.lp_mono = np.maximum.accumulate(self.tab["logpress"], axis=2)
        if "entropy" in self.extra:
            self.s_mono = np.maximum.accumulate(self.extra["entropy"], axis=2)
        self.nr, self.ny, self.nt = len(self.logrho), len(self.yes), len(self.logtemp)
        self.dlr = self.logrho[1] - self.logrho[0]
        self.dlt = self.logtemp[1] - self.logtemp[0]
        self.dye = self.yes[1] - self.yes[0]
        self.name = path.split("/")[-1]

    # ------------------------------------------------------------------
    # localizacion en la malla
    # ------------------------------------------------------------------
    def _locate(self, rho, ye):
        """Indices y pesos bilineales en (log rho, Ye). rho en unidades geometricas."""
        lr = np.log10(np.maximum(rho * units.RHO_UNIT, 1e-300))
        xr = np.clip((lr - self.logrho[0]) / self.dlr, 0.0, self.nr - 1 - 1e-9)
        ir = xr.astype(int)
        wr = xr - ir
        ye = np.broadcast_to(0.5 if ye is None else ye, np.shape(rho))
        xy = np.clip((ye - self.yes[0]) / self.dye, 0.0, self.ny - 1 - 1e-9)
        iy = xy.astype(int)
        wy = xy - iy
        return ir, iy, wr, wy

    @staticmethod
    def _bilinear(arr, ir, iy, wr, wy, it=None):
        """arr[(r, y, T)] interpolado en (r, y); devuelve columnas en T o el valor en it."""
        s = (slice(None),) if it is None else (it,)
        a = lambda dr, dy: arr[(ir + dr, iy + dy) + s] if it is not None else arr[ir + dr, iy + dy]
        if it is None:
            wr_, wy_ = wr[:, None], wy[:, None]
        else:
            wr_, wy_ = wr, wy
        return ((1 - wr_) * (1 - wy_) * a(0, 0) + wr_ * (1 - wy_) * a(1, 0)
                + (1 - wr_) * wy_ * a(0, 1) + wr_ * wy_ * a(1, 1))

    def _interp_T(self, arr, loc, jt, xt):
        ir, iy, wr, wy = loc
        q0 = self._bilinear(arr, ir, iy, wr, wy, jt)
        q1 = self._bilinear(arr, ir, iy, wr, wy, jt + 1)
        return (1 - xt) * q0 + xt * q1

    def _invert_eps(self, loc, eps):
        """Devuelve (jt, xt): intervalo y fraccion en log T para eps (geometrico)."""
        target = np.log10(np.maximum(eps * C2 + self.shift, 1.0))
        return self._invert_column(self.le_mono, loc, target)

    def _invert_column(self, mono, loc, target):
        """Busca T tal que la columna (monotona) interpolada en (rho, Ye) valga target."""
        ir, iy, wr, wy = loc
        col = self._bilinear(mono, ir, iy, wr, wy)                     # (N, nt)
        jt = np.clip(np.sum(col < target[:, None], axis=1) - 1, 0, self.nt - 2)
        n = np.arange(len(jt))
        c0, c1 = col[n, jt], col[n, jt + 1]
        xt = np.clip((target - c0) / np.where(c1 > c0, c1 - c0, 1.0), 0.0, 1.0)
        return jt, xt

    def _locate_T(self, T_mev):
        xt = np.clip((np.log10(T_mev) - self.logtemp[0]) / self.dlt, 0.0, self.nt - 1 - 1e-9)
        jt = xt.astype(int)
        return jt, xt - jt

    # ------------------------------------------------------------------
    # interfaz EOS
    # ------------------------------------------------------------------
    def _state(self, rho, loc, jt, xt):
        p = 10.0**self._interp_T(self.tab["logpress"], loc, jt, xt)
        dpdrhoe = self._interp_T(self.tab["dpdrhoe"], loc, jt, xt)
        dpderho = self._interp_T(self.tab["dpderho"], loc, jt, xt)
        eps = (10.0**self._interp_T(self.tab["logenergy"], loc, jt, xt) - self.shift) / C2
        rho_cgs = rho * units.RHO_UNIT
        p_geo = p / units.PRESS_UNIT
        h = 1.0 + eps + p_geo / rho
        cs2 = (dpdrhoe + p / rho_cgs**2 * dpderho) / C2 / h
        return p_geo, np.clip(cs2, 1e-10, 1.0 - 1e-6), eps

    def press_cs2(self, rho, eps, ye=None):
        rho = np.atleast_1d(rho)
        shape = rho.shape
        rho = rho.ravel()
        eps = np.broadcast_to(eps, shape).ravel()
        ye = None if ye is None else np.broadcast_to(ye, shape).ravel()
        loc = self._locate(rho, ye)
        jt, xt = self._invert_eps(loc, eps)
        p, cs2, _ = self._state(rho, loc, jt, xt)
        return p.reshape(shape), cs2.reshape(shape)

    def eps_from_press(self, rho, p, ye=None):
        """eps(rho, p, Ye) invirtiendo log p(T). En materia degenerada p apenas depende de T:
        si p esta por debajo de p(T_min) se devuelve eps(T_min)."""
        rho = np.atleast_1d(rho)
        shape = rho.shape
        rho = rho.ravel()
        ye = None if ye is None else np.broadcast_to(ye, shape).ravel()
        loc = self._locate(rho, ye)
        target = np.log10(np.maximum(np.ravel(p) * units.PRESS_UNIT, 1e-300))
        jt, xt = self._invert_column(self.lp_mono, loc, target)
        eps = (10.0**self._interp_T(self.tab["logenergy"], loc, jt, xt) - self.shift) / C2
        return eps.reshape(shape)

    def eps_cold(self, rho, ye=None):
        """Energia a la temperatura minima de la tabla (suelo para eps)."""
        rho = np.atleast_1d(rho)
        shape = rho.shape
        loc = self._locate(rho.ravel(), None if ye is None else np.broadcast_to(ye, shape).ravel())
        le = self._bilinear(self.tab["logenergy"], *loc, np.zeros(rho.size, dtype=int))
        return ((10.0**le - self.shift) / C2).reshape(shape)

    def temperature(self, rho, eps, ye=None):
        loc = self._locate(np.ravel(rho), None if ye is None else np.ravel(ye))
        jt, xt = self._invert_eps(loc, np.ravel(eps))
        return 10.0**(self.logtemp[jt] + xt * self.dlt)

    def extra_vars(self, rho, eps, ye, names=None):
        """Variables adicionales de la tabla (entropia, fracciones de masa...)."""
        loc = self._locate(np.ravel(rho), np.ravel(ye))
        jt, xt = self._invert_eps(loc, np.ravel(eps))
        names = names or list(self.extra)
        return {k: self._interp_T(self.extra[k], loc, jt, xt) for k in names}

    def thermo(self, rho, eps, ye):
        """(T [MeV], s [kB/barion], mu_nu [MeV]) en (rho, eps, Ye)."""
        loc = self._locate(np.ravel(rho), np.ravel(ye))
        jt, xt = self._invert_eps(loc, np.ravel(eps))
        T = 10.0**(self.logtemp[jt] + xt * self.dlt)
        return (T, self._interp_T(self.extra["entropy"], loc, jt, xt),
                self._interp_T(self.extra["munu"], loc, jt, xt))

    def eps_from_entropy(self, rho, s, ye):
        """eps(rho, s, Ye) invirtiendo s(T) (monotona) a (rho, Ye) fijos."""
        rho = np.ravel(rho)
        loc = self._locate(rho, np.ravel(ye))
        jt, xt = self._invert_column(self.s_mono, loc, np.ravel(s))
        return (10.0**self._interp_T(self.tab["logenergy"], loc, jt, xt) - self.shift) / C2

    def from_temperature(self, rho, T_mev, ye):
        """(eps, p, cs2) a partir de (rho, T, Ye): para construir modelos iniciales."""
        rho = np.ravel(rho)
        loc = self._locate(rho, np.ravel(ye))
        jt, xt = self._locate_T(np.ravel(T_mev))
        p, cs2, eps = self._state(rho, loc, jt, xt)
        return eps, p, cs2
