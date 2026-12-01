"""EOS tabulada a temperatura finita en el formato HDF5 de stellarcollapse.org
(O'Connor & Ott 2010), p. ej. LS180_234r_136t_50y_analmu_20091212_SVNr26.h5.

La tabla esta en (log10 rho [g/cc], log10 T [MeV], Ye) con:
    logpress  = log10 p [dyn/cm^2]
    logenergy = log10(eps [erg/g] + energy_shift)
    dpdrhoe   = dp/drho|eps   [cm^2/s^2]
    dpderho   = dp/deps|rho   [g/cm^3]

Interpolacion trilineal (en log rho, log T, Ye). La inversion eps -> T es
exacta respecto al interpolador lineal en T: busqueda binaria vectorizada del
intervalo de T en la columna monotona logenergy(T) interpolada en (rho, Ye), e
interpolacion lineal dentro del intervalo.
Fuera de la tabla, los valores se recortan a sus bordes.
"""
import numpy as np

from . import _table_numba as _nb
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
        le_mono = np.maximum.accumulate(self.tab["logenergy"], axis=2)
        lp_mono = np.maximum.accumulate(self.tab["logpress"], axis=2)
        self.nr, self.ny, self.nt = len(self.logrho), len(self.yes), len(self.logtemp)
        self.dlr = self.logrho[1] - self.logrho[0]
        self.dlt = self.logtemp[1] - self.logtemp[0]
        self.dye = self.yes[1] - self.yes[0]
        self.name = path.split("/")[-1]
        # tablas aplanadas: el nodo (ir, iy, it) esta en (ir * ny + iy) * nt + it
        self._S = self.ny * self.nt
        self.flat = {k: v.ravel() for k, v in self.tab.items()}
        self.flat.update({k: v.ravel() for k, v in self.extra.items()})
        self.flat["le_mono"] = le_mono.ravel()
        self.flat["lp_mono"] = lp_mono.ravel()
        if "entropy" in self.extra:
            self.flat["s_mono"] = np.maximum.accumulate(self.extra["entropy"], axis=2).ravel()
        # las cuatro magnitudes del estado juntas, para leerlas de una vez
        self.state4 = np.stack([self.flat[k] for k in ("logpress", "logenergy", "dpdrhoe", "dpderho")],
                               axis=1)
        self.nbisect = int(np.ceil(np.log2(self.nt))) + 1
        self.use_numba = _nb.AVAILABLE
        self._grid = (float(self.logrho[0]), float(self.dlr), self.nr,
                      float(self.yes[0]), float(self.dye), self.ny, self.nt)

    # ------------------------------------------------------------------
    # localizacion en la malla e interpolacion
    # ------------------------------------------------------------------
    def _locate(self, rho, ye):
        """Indice plano del nodo (ir, iy, 0) y pesos bilineales en (log rho, Ye)."""
        lr = np.log10(np.maximum(rho * units.RHO_UNIT, 1e-300))
        xr = np.clip((lr - self.logrho[0]) / self.dlr, 0.0, self.nr - 1 - 1e-9)
        ir = xr.astype(np.int64)
        wr = xr - ir
        ye = np.broadcast_to(0.5 if ye is None else ye, np.shape(rho))
        xy = np.clip((ye - self.yes[0]) / self.dye, 0.0, self.ny - 1 - 1e-9)
        iy = xy.astype(np.int64)
        wy = xy - iy
        base = (ir * self.ny + iy) * self.nt
        w = ((1 - wr) * (1 - wy), wr * (1 - wy), (1 - wr) * wy, wr * wy)
        return base, w

    def _val(self, flat, loc, it):
        """Interpolacion bilineal en (rho, Ye) del nodo de temperatura it."""
        base, w = loc
        i = base + it
        S, nt = self._S, self.nt
        return (w[0] * flat.take(i) + w[1] * flat.take(i + S)
                + w[2] * flat.take(i + nt) + w[3] * flat.take(i + S + nt))

    def _val4(self, loc, it):
        """Como _val para las cuatro magnitudes del estado a la vez: (N, 4)."""
        base, w = loc
        i = base + it
        S, nt, t = self._S, self.nt, self.state4
        return (w[0][:, None] * t[i] + w[1][:, None] * t[i + S]
                + w[2][:, None] * t[i + nt] + w[3][:, None] * t[i + S + nt])

    def _interp_T(self, name, loc, jt, xt):
        f = self.flat[name]
        return (1 - xt) * self._val(f, loc, jt) + xt * self._val(f, loc, jt + 1)

    def _invert_eps(self, loc, eps):
        """Devuelve (jt, xt): intervalo y fraccion en log T para eps (geometrico)."""
        target = np.log10(np.maximum(eps * C2 + self.shift, 1.0))
        return self._invert_column("le_mono", loc, target)

    def _invert_column(self, name, loc, target):
        """Busca T tal que la columna monotona `name`, interpolada en (rho, Ye), valga target.

        Busqueda binaria del ultimo nodo con valor < target (equivale a contar los nodos por
        debajo en la columna completa), recortado a [0, nt-2], e interpolacion lineal en el
        intervalo."""
        f = self.flat[name]
        n = len(target)
        lo = np.zeros(n, dtype=np.int64)
        hi = np.full(n, self.nt - 1, dtype=np.int64)
        for _ in range(self.nbisect):
            act = hi - lo > 1
            if not act.any():
                break
            mid = (lo + hi) // 2
            less = self._val(f, loc, mid) < target
            lo = np.where(act & less, mid, lo)
            hi = np.where(act & ~less, mid, hi)
        jt = np.where(self._val(f, loc, hi) < target, hi,
                      np.where(self._val(f, loc, lo) < target, lo, 0))
        jt = np.clip(jt, 0, self.nt - 2)
        c0, c1 = self._val(f, loc, jt), self._val(f, loc, jt + 1)
        xt = np.clip((target - c0) / np.where(c1 > c0, c1 - c0, 1.0), 0.0, 1.0)
        return jt, xt

    def _locate_T(self, T_mev):
        xt = np.clip((np.log10(T_mev) - self.logtemp[0]) / self.dlt, 0.0, self.nt - 1 - 1e-9)
        jt = xt.astype(np.int64)
        return jt, xt - jt

    # ------------------------------------------------------------------
    # interfaz EOS
    # ------------------------------------------------------------------
    def _state(self, rho, loc, jt, xt):
        q = (1 - xt)[:, None] * self._val4(loc, jt) + xt[:, None] * self._val4(loc, jt + 1)
        p = 10.0**q[:, 0]
        eps = (10.0**q[:, 1] - self.shift) / C2
        dpdrhoe, dpderho = q[:, 2], q[:, 3]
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
        if self.use_numba:
            yy = np.full(rho.size, 0.5) if ye is None else np.ascontiguousarray(ye, dtype=float)
            p, cs2 = _nb.press_cs2(np.ascontiguousarray(rho, dtype=float),
                                   np.ascontiguousarray(eps, dtype=float), yy,
                                   self.flat["le_mono"], self.state4, self.shift, C2,
                                   units.RHO_UNIT, units.PRESS_UNIT, *self._grid)
            return p.reshape(shape), cs2.reshape(shape)
        loc = self._locate(rho, ye)
        jt, xt = self._invert_eps(loc, eps)
        p, cs2, _ = self._state(rho, loc, jt, xt)
        return p.reshape(shape), cs2.reshape(shape)

    def con2prim_fast(self, U, X, p_guess, tol, maxit, vmax, shift=0.0):
        """con2prim compilado (Numba) o None si no esta disponible. shift: desplazamiento de
        eps por el axion (escalar o por celda)."""
        if not self.use_numba:
            return None
        D, S, tau, DY = (np.ascontiguousarray(a, dtype=float) for a in U)
        sh = np.ascontiguousarray(np.broadcast_to(shift, D.shape), dtype=float)
        out = _nb.con2prim(D, S, tau, DY, np.ascontiguousarray(X, dtype=float),
                           np.ascontiguousarray(p_guess, dtype=float), sh, tol, maxit, vmax,
                           self.flat["le_mono"], self.flat["logenergy"], self.state4, self.shift,
                           C2, units.RHO_UNIT, units.PRESS_UNIT, *self._grid)
        return out

    def eps_from_press(self, rho, p, ye=None):
        """eps(rho, p, Ye) invirtiendo log p(T). En materia degenerada p apenas depende de T:
        si p esta por debajo de p(T_min) se devuelve eps(T_min)."""
        rho = np.atleast_1d(rho)
        shape = rho.shape
        rho = rho.ravel()
        ye = None if ye is None else np.broadcast_to(ye, shape).ravel()
        loc = self._locate(rho, ye)
        target = np.log10(np.maximum(np.ravel(p) * units.PRESS_UNIT, 1e-300))
        jt, xt = self._invert_column("lp_mono", loc, target)
        eps = (10.0**self._interp_T("logenergy", loc, jt, xt) - self.shift) / C2
        return eps.reshape(shape)

    def eps_cold(self, rho, ye=None):
        """Energia a la temperatura minima de la tabla (suelo para eps)."""
        rho = np.atleast_1d(rho)
        shape = rho.shape
        if self.use_numba:
            yy = (np.full(rho.size, 0.5) if ye is None
                  else np.ascontiguousarray(np.broadcast_to(ye, shape).ravel(), dtype=float))
            out = _nb.eps_cold(np.ascontiguousarray(rho.ravel(), dtype=float), yy,
                               self.flat["logenergy"], self.shift, C2, units.RHO_UNIT, *self._grid)
            return out.reshape(shape)
        loc = self._locate(rho.ravel(), None if ye is None else np.broadcast_to(ye, shape).ravel())
        le = self._val(self.flat["logenergy"], loc, 0)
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
        return {k: self._interp_T(k, loc, jt, xt) for k in names}

    def thermo(self, rho, eps, ye):
        """(T [MeV], s [kB/barion], mu_nu [MeV]) en (rho, eps, Ye)."""
        loc = self._locate(np.ravel(rho), np.ravel(ye))
        jt, xt = self._invert_eps(loc, np.ravel(eps))
        T = 10.0**(self.logtemp[jt] + xt * self.dlt)
        return (T, self._interp_T("entropy", loc, jt, xt), self._interp_T("munu", loc, jt, xt))

    def eps_from_entropy(self, rho, s, ye):
        """eps(rho, s, Ye) invirtiendo s(T) (monotona) a (rho, Ye) fijos."""
        rho = np.ravel(rho)
        loc = self._locate(rho, np.ravel(ye))
        jt, xt = self._invert_column("s_mono", loc, np.ravel(s))
        return (10.0**self._interp_T("logenergy", loc, jt, xt) - self.shift) / C2

    def from_temperature(self, rho, T_mev, ye):
        """(eps, p, cs2) a partir de (rho, T, Ye): para construir modelos iniciales."""
        rho = np.ravel(rho)
        loc = self._locate(rho, np.ravel(ye))
        jt, xt = self._locate_T(np.ravel(T_mev))
        p, cs2, eps = self._state(rho, loc, jt, xt)
        return eps, p, cs2
