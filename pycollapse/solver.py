"""Evolucion temporal (clase Simulation).

Cada evaluacion del lado derecho hace:
    U -> m, X (ligadura de masa) -> primitivas (con2prim) -> contornos
      -> alpha (ligadura del lapso) -> reconstruccion -> HLLC/HLLE -> dU/dt
y la integracion temporal es Runge-Kutta SSP de orden 1, 2 (por defecto) o 3.
Tras cada paso completo se aplica, si se pide, la desleptonizacion (operator
splitting).
"""
import numpy as np

from . import hydro, metric, units
from .axion import ShiftedEOS

FOURPI = 4.0 * np.pi


class Simulation:
    """Estado y evolucion de una simulacion.

    grid, eos           : malla (Grid) y ecuacion de estado (EOS)
    rho, v, eps, ye     : primitivas iniciales en las celdas fisicas (unidades geometricas)
    limiter             : 'minmod', 'vanleer', 'mc', 'ppm' o 'none' (primer orden)
    riemann             : 'hllc' o 'hlle'
    rk_order, cfl       : Runge-Kutta SSP (1, 2 o 3) y numero de Courant
    recon               : 'eps' reconstruye (rho, v, eps, Ye); 'press' reconstruye p y
                          obtiene eps con la EOS (solo recomendable con EOS analiticas)
    ppm_flatten         : aplanamiento de PPM en choques
    outer_bc            : 'reflect' (pared) u 'outflow' (gradiente nulo)
    rho_atm, atm_factor : atmosfera (celdas con rho < atm_factor * rho_atm)
    deleptonization     : p. ej. YeOfRho(); None = Ye solo se advecta
    axion               : AxionField (Klein-Gordon no lineal acoplado); None = sin axion
    """

    def __init__(self, grid, eos, rho, v, eps, ye, *, limiter="mc", riemann="hllc",
                 rk_order=2, cfl=0.8, recon="eps", ppm_flatten=True, outer_bc="reflect",
                 rho_atm=None, atm_factor=1.01, deleptonization=None, axion=None, t0=0.0):
        self.g, self.eos = grid, eos
        self.limiter, self.cfl, self.outer_bc = limiter, cfl, outer_bc
        self.rk_order = rk_order
        self.riemann = hydro.RIEMANN[riemann]
        assert recon in ("eps", "press")
        self.recon = recon
        self.ppm_flatten = ppm_flatten
        self.deleptonization = deleptonization
        self.axion = axion
        if axion is not None and recon != "eps":
            raise ValueError("con axion solo se admite recon='eps'")
        self.pnu_ratio_c = 0.0      # P_nu / P en el centro (diagnostico)
        # diagnosticos de recon='press': max |p(rho, eps(p))/p - 1| e interfaces con error > 1e-3
        self.recon_err = 0.0
        self.recon_bad = 0
        self.recon_total = 0
        self.t = t0
        self.step_count = 0
        n = grid.ncell
        self.rho_atm = rho_atm
        self.atm_factor = atm_factor   # celdas con rho < atm_factor*rho_atm -> atmosfera
        # primitivas iniciales en celdas fisicas -> conservadas consistentes
        self.rho, self.v, self.eps, self.ye = (np.zeros(n) for _ in range(4))
        sl = grid.phys
        self.rho[sl], self.v[sl], self.eps[sl], self.ye[sl] = rho, v, eps, ye
        hydro.apply_bc(grid, [self.rho, self.v, self.eps, self.ye], outer_bc)
        if axion is not None:
            self.theta, self.pi = axion.theta, axion.pi
        shift = self._shift(getattr(self, "theta", None))
        self.p, self.cs2 = self._eos_at(shift).press_cs2(self.rho, self.eps, self.ye)
        # X depende de m, que depende de tau+D (+ e_a), que depende de X: iteramos
        X = np.ones(n)
        for _ in range(50):
            U = hydro.prim2con(self.rho, self.v, self.eps, self.ye, self.p, X)
            tau_eff = U[2].copy()
            if axion is not None:
                tau_eff[sl] += axion.energy_pressure(self.theta, self.pi, X)[0]
            m, mf, Xn, Xf = metric.compute_mass(grid, U[0], tau_eff)
            if np.max(np.abs(Xn - X)) < 1e-14:
                break
            X = Xn
        self.X = Xn
        self.U = hydro.prim2con(self.rho, self.v, self.eps, self.ye, self.p, Xn)
        self._update_aux(self.U, getattr(self, "theta", None), getattr(self, "pi", None))

    # ------------------------------------------------------------------
    def attach_axion(self, field, rk_order=3, cfl=0.6):
        """Activa el campo axionico en mitad de la evolucion (p. ej. cuando el centro supera n_c).

        La energia de interaccion de la semilla se descuenta de eps a U fijo, de modo que la
        presion del fluido no cambia (el desplazamiento es ~beta theta^2 / 8, despreciable)."""
        self.axion = field
        self.theta, self.pi = field.theta, field.pi
        self.rk_order, self.cfl = rk_order, cfl
        self._update_aux(self.U, self.theta, self.pi)

    def _shift(self, theta):
        """Desplazamiento de eps por la energia de interaccion con el axion (0 sin axion)."""
        return self.axion.model.eps_shift(theta) if self.axion is not None else 0.0

    def _eos_at(self, shift):
        return ShiftedEOS(self.eos, shift) if self.axion is not None else self.eos

    # ------------------------------------------------------------------
    def _update_aux(self, U, theta=None, pi=None):
        """Masa, X, primitivas, contornos y lapso a partir de U (y del campo axionico)."""
        g, eos = self.g, self.eos
        sl = g.phys
        ax = self.axion
        if ax is not None:
            ax.apply_bc(theta, pi)
            shift = self._shift(theta)
            Xg = self.X
            for _ in range(2):                    # e_a depende de X
                ea, pa = ax.energy_pressure(theta, pi, Xg)
                tau_eff = U[2].copy()
                tau_eff[sl] += ea
                m, mf, X, Xf = metric.compute_mass(g, U[0], tau_eff)
                Xg = X
            ea, pa = ax.energy_pressure(theta, pi, X)
            self.theta, self.pi, self.shift, self.ea, self.pa = theta, pi, shift, ea, pa
            eos_c = ShiftedEOS(eos, shift[sl])
        else:
            m, mf, X, Xf = metric.compute_mass(g, U[0], U[2])
            shift, eos_c = 0.0, eos
        rho, v, eps, ye, p, cs2, nbad = hydro.con2prim(
            eos_c, U[:, sl], X[sl], self.p[sl])
        if self.rho_atm is not None:
            # atmosfera: densidad baja o conversion fallida (NaN) en celdas casi vacias
            atm = ~(rho >= self.atm_factor * self.rho_atm) | ~np.isfinite(v) | ~np.isfinite(eps)
            if atm.any():
                eos_a = ShiftedEOS(eos, shift[sl][atm]) if ax is not None else eos
                rho[atm] = self.rho_atm
                v[atm] = 0.0
                eps[atm] = eos_a.eps_cold(rho[atm], ye[atm])
                p[atm], cs2[atm] = eos_a.press_cs2(rho[atm], eps[atm], ye[atm])
                Ua = hydro.prim2con(rho[atm], v[atm], eps[atm], ye[atm], p[atm], X[sl][atm])
                U[:, sl][:, atm] = Ua
        self.rho[sl], self.v[sl], self.eps[sl], self.ye[sl] = rho, v, eps, ye
        hydro.apply_bc(g, [self.rho, self.v, self.eps, self.ye], self.outer_bc)
        # p y c_s^2 ya vienen de con2prim; en los fantasmas son copias (mismas primitivas)
        self.p, self.cs2 = np.empty(g.ncell), np.empty(g.ncell)
        self.p[sl], self.cs2[sl] = p, cs2
        hydro.apply_bc_scalar(g, [self.p, self.cs2], self.outer_bc)
        S = np.zeros(g.ncell)
        S[sl] = U[1, sl]
        S[:g.i0] = -S[2 * g.i0 - 1:g.i0 - 1:-1]
        p_eff = self.p
        if ax is not None:
            p_eff = self.p.copy()
            p_eff[sl] += pa
        alpha, alphaf = metric.compute_lapse(g, m, mf, X, p_eff, S, self.v)
        self.m, self.mf, self.X, self.Xf = m, mf, X, Xf
        self.alpha, self.alphaf = alpha, alphaf
        self.c2p_failures = nbad

    def _rhs(self, U, theta=None, pi=None):
        self._update_aux(U, theta, pi)
        g, eos = self.g, self.eos
        i0, i1 = g.i0, g.i1
        sl = g.phys
        ax = self.axion
        # con axion se reconstruye eps_int = eps - shift(theta); en las caras se vuelve a sumar
        third = self.p if self.recon == "press" else (
            self.eps - self.shift if ax is not None else self.eps)
        prims = [self.rho, self.v, third, self.ye]
        flat = None
        if self.limiter == "ppm" and self.ppm_flatten:
            flat = hydro.ppm_flattening(self.p, self.v)
        L, R = zip(*(hydro.reconstruct(g, q, self.limiter, flat) for q in prims))
        L, R = list(L), list(R)
        if ax is not None:
            shift_f = self._shift(ax.theta_faces(theta))
            eos = ShiftedEOS(self.eos, shift_f)
            for st in (L, R):
                st[2] = st[2] + shift_f
        # cotas fisicas tras la reconstruccion
        for st in (L, R):
            st[1] = np.clip(st[1], -hydro.VMAX, hydro.VMAX)
            if self.recon == "press":
                pf = np.maximum(st[2], 1e-30)
                st[2] = eos.eps_from_press(st[0], pf, st[3])
                pchk = eos.press(st[0], st[2], st[3])
                err = np.abs(pchk / pf - 1.0)
                self.recon_err = max(self.recon_err, float(err.max()))
                self.recon_bad += int(np.sum(err > 1e-3))
                self.recon_total += err.size
            st[2] = np.maximum(st[2], eos.eps_cold(st[0], st[3]))
        faces = slice(i0, i1 + 1)
        Xf = self.Xf[faces]
        F = self.riemann(eos, L, R, Xf)
        area = self.alphaf[faces] * g.rf[faces]**2 / Xf
        AF = area * F                       # flujo integrado sobre la superficie / 4pi
        if self.outer_bc == "reflect":
            AF[0, -1] = AF[2, -1] = AF[3, -1] = 0.0   # sin flujo de masa/energia

        dU = np.zeros_like(U)
        dU[:, sl] = -(AF[:, 1:] - AF[:, :-1]) / g.vol[sl]

        r, a, X, m = g.r[sl], self.alpha[sl], self.X[sl], self.m[sl]
        rho, eps, p = self.rho[sl], self.eps[sl], self.p[sl]
        dl = self.deleptonization
        if dl is not None and dl.nu_pressure:
            # fuerza de la presion de neutrinos atrapados: -(alpha/X) dP_nu/dr (y su trabajo)
            pnu = dl.neutrino_pressure(self)
            pf = np.empty(len(pnu) + 1)
            pf[1:-1] = 0.5 * (pnu[1:] + pnu[:-1])
            pf[0] = pnu[0]                  # simetria en r = 0
            pf[-1] = pnu[-1]
            grad = (pf[1:] - pf[:-1]) / g.dr[sl]
            dU[1, sl] -= a / X * grad
            dU[2, sl] -= a / X * self.v[sl] * grad
            self.pnu_ratio_c = pnu[0] / p[0]
        # fuentes gravitatorias y termino geometrico 2 alpha p/(X r), este ultimo como
        # (alpha p / X)(r+^2 - r-^2)/vol para que una presion uniforme no genere fuerza
        dU[1, sl] += (-rho * (1.0 + eps) * a * X * (8.0 * np.pi * r * p + m / r**2)
                      + a * X * m * p / r**2
                      + a * p / X * g.darea[sl] / g.vol[sl])
        if ax is not None:
            # intercambio fluido-campo y ecuaciones de Klein-Gordon
            sS, sT = ax.fluid_sources(theta, pi, self.alpha, self.X, self.rho)
            dU[1, sl] += sS
            dU[2, sl] += sT
            dth, dpi = np.zeros(g.ncell), np.zeros(g.ncell)
            dth[sl], dpi[sl] = ax.rhs(theta, pi, self.alpha, self.X, self.alphaf, self.Xf, self.rho)
            return dU, dth, dpi
        return dU

    def compute_dt(self):
        g = self.g
        sl = g.phys
        v, cs = self.v[sl], np.sqrt(self.cs2[sl])
        lmax = np.maximum(np.abs((v - cs) / (1 - v * cs)), np.abs((v + cs) / (1 + v * cs)))
        if self.axion is not None:
            lmax = np.maximum(lmax, 1.0)                     # el campo se propaga a c
        speed = lmax * self.alpha[sl] / self.X[sl]          # dr/dt coordenada
        return self.cfl * np.min(g.dr[sl] / speed)

    def step(self, dt=None):
        if dt is None:
            dt = self.compute_dt()
        if self.axion is None:
            f = lambda Y: [self._rhs(Y[0])]
            Y0 = [self.U]
        else:
            f = lambda Y: list(self._rhs(*Y))
            Y0 = [self.U, self.theta.copy(), self.pi.copy()]
        lin = lambda a, A, b, B: [a * x + b * y for x, y in zip(A, B)]
        if self.rk_order == 1:
            Y = lin(1.0, Y0, dt, f(Y0))
        elif self.rk_order == 2:
            Y1 = lin(1.0, Y0, dt, f(Y0))
            Y = lin(0.5, Y0, 0.5, lin(1.0, Y1, dt, f(Y1)))
        else:
            Y1 = lin(1.0, Y0, dt, f(Y0))
            Y2 = lin(0.75, Y0, 0.25, lin(1.0, Y1, dt, f(Y1)))
            Y = lin(1.0 / 3.0, Y0, 2.0 / 3.0, lin(1.0, Y2, dt, f(Y2)))
        self.U = Y[0]
        self._update_aux(*Y)
        if self.deleptonization is not None:
            self.deleptonization.apply(self)
        self.t += dt
        self.step_count += 1
        return dt

    # ------------------------------------------------------------------
    def diagnostics(self):
        g = self.g
        sl = g.phys
        return dict(
            t_ms=units.time_to_ms(self.t),
            rho_c=units.rho_to_cgs(self.rho[g.i0]),
            vmin=self.v[sl].min(), vmax=self.v[sl].max(),
            M_grav=units.mass_to_msun(self.mf[g.i1]),
            M_bar=units.mass_to_msun(FOURPI * np.sum(self.U[0, sl] * g.vol[sl])),
            alpha_c=self.alpha[g.i0],
            theta_c=self.theta[g.i0] if self.axion is not None else 0.0,
            E_axion=(units.mass_to_msun(FOURPI * np.sum(self.ea * g.vol[sl]))
                     if self.axion is not None else 0.0),
        )

    def snapshot(self):
        g = self.g
        sl = g.phys
        return dict(t=self.t, r=g.r[sl].copy(), rf=g.rf[g.i0:g.i1 + 1].copy(),
                    rho=self.rho[sl].copy(), v=self.v[sl].copy(), eps=self.eps[sl].copy(),
                    ye=self.ye[sl].copy(), p=self.p[sl].copy(), m=self.m[sl].copy(),
                    alpha=self.alpha[sl].copy(), X=self.X[sl].copy(),
                    T=self._temperature(sl),
                    theta=self.theta[sl].copy() if self.axion is not None else np.zeros(g.n),
                    pi=self.pi[sl].copy() if self.axion is not None else np.zeros(g.n))

    def eps_internal(self):
        """eps sin la energia de interaccion con el axion (la que entiende la EOS base)."""
        return self.eps - self.shift if self.axion is not None else self.eps

    def _temperature(self, sl):
        T = self.eos.temperature(self.rho[sl], self.eps_internal()[sl], self.ye[sl])
        return np.zeros(self.g.n) if T is None else np.asarray(T).copy()
